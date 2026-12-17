import itertools
import os

import numpy as np
import pytest

import sire as sr

try:
    import openmm
    import torch

    has_cuda = torch.cuda.is_available()

    # torch bundles its own CUDA runtime, so also check OpenMM can load CUDA.
    openmm.Platform.getPlatformByName("CUDA")
except Exception:
    has_cuda = False

try:
    import torchani

    has_torchani = True
except Exception:
    has_torchani = False

_library = os.path.join(
    os.path.dirname(sr.__file__), "legacy", "Convert", "libSireOpenMMCUDA.so"
)

pytestmark = pytest.mark.skipif(
    not (has_cuda and os.path.exists(_library)),
    reason="Requires a CUDA GPU and Sire built with the device QM library",
)

CUTOFF = 7.5
COULOMB = 1389.35458  # kJ/mol Angstrom / e^2


def _min_image(delta, cell):
    frac = delta @ torch.linalg.inv_ex(cell)[0]
    return delta - torch.round(frac) @ cell


def _pair_energy(xyz_qm):
    """A translation-invariant QM pair potential, in kJ/mol."""
    n = xyz_qm.shape[0]
    i, j = torch.triu_indices(n, n, 1, device=xyz_qm.device)
    return 0.01 * ((xyz_qm[i] - xyz_qm[j]) ** 2).sum()


def _coulomb_energy(xyz_qm, xyz_mm, charges_mm, cell):
    """
    Unit QM charges interacting with MM charges within the cutoff of the nearest
    QM atom, including link atoms, with the MM atoms re-imaged about the QM
    centre, as on the host.
    """
    xyz_qm = xyz_qm[0] + _min_image(xyz_qm - xyz_qm[0], cell)
    centre = xyz_qm.mean(dim=0)
    xyz_mm = centre + _min_image(xyz_mm - centre, cell)
    r_min = (
        torch.linalg.norm(
            _min_image(xyz_mm.unsqueeze(0) - xyz_qm.unsqueeze(1), cell), dim=2
        )
        .min(dim=0)
        .values
    )
    mask = (r_min < CUTOFF).to(xyz_mm.dtype)
    r = torch.linalg.norm(xyz_mm.unsqueeze(0) - xyz_qm.unsqueeze(1), dim=2)
    return COULOMB * (mask * charges_mm / r).sum()


def _forces(energy, tensors):
    grads = torch.autograd.grad(energy, tensors)
    return [-10.0 * g for g in grads]


def _gpu_callback(electrostatic):
    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        xyz_qm = xyz_qm.detach().requires_grad_(True)
        xyz_mm = xyz_mm.detach().requires_grad_(True)
        energy = _pair_energy(xyz_qm)
        if electrostatic:
            energy = energy + _coulomb_energy(xyz_qm, xyz_mm, charges_mm, cell)
        f_qm, f_mm = (
            _forces(energy, [xyz_qm, xyz_mm])
            if electrostatic
            else (_forces(energy, [xyz_qm])[0], torch.zeros_like(xyz_mm))
        )
        return energy, f_qm, f_mm

    return callback


def _host_callback(electrostatic):
    device = torch.device("cuda")

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        xyz_qm = torch.tensor(
            xyz_qm, dtype=torch.float64, device=device
        ).requires_grad_(True)
        xyz_mm = (
            torch.tensor(xyz_mm, dtype=torch.float64, device=device)
            .reshape(-1, 3)
            .requires_grad_(True)
        )
        q = torch.tensor(charges_mm, dtype=torch.float64, device=device)
        energy = _pair_energy(xyz_qm)
        if electrostatic and xyz_mm.shape[0] > 0:
            # Sire has already selected and re-imaged the MM atoms.
            r = torch.linalg.norm(xyz_mm.unsqueeze(0) - xyz_qm.unsqueeze(1), dim=2)
            energy = energy + COULOMB * (q / r).sum()
        f_qm, f_mm = (
            _forces(energy, [xyz_qm, xyz_mm])
            if electrostatic
            else (_forces(energy, [xyz_qm])[0], torch.zeros_like(xyz_mm))
        )
        return energy.item(), f_qm.cpu().tolist(), f_mm.cpu().tolist()

    return callback


def _energy_and_forces(
    mols,
    qm_atoms,
    electrostatic,
    gpu_resident,
    cuda_graph=False,
    cutoff_type="pme",
    callback=None,
    max_mm_atoms=None,
    cutoff=CUTOFF,
    neighbour_list_frequency=0,
):
    if callback is None:
        callback = (
            _gpu_callback(electrostatic)
            if gpu_resident
            else _host_callback(electrostatic)
        )

    qm_mols, engine = sr.qm.create_engine(
        mols,
        qm_atoms,
        callback,
        cutoff=f"{cutoff} A",
        mechanical_embedding=not electrostatic,
        switch_width=0.0,
        gpu_resident=gpu_resident,
        cuda_graph=cuda_graph,
        max_mm_atoms=max_mm_atoms,
        neighbour_list_frequency=neighbour_list_frequency,
    )

    d = qm_mols.dynamics(
        timestep="1 fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type=cutoff_type,
        cutoff="9 A",
        platform="cuda",
        precision="mixed",
    )

    # Evaluate several times so that a CUDA graph is captured and replayed.
    for _ in range(5):
        state = d.context().getState(getEnergy=True, getForces=True)

    from openmm import unit

    return (
        state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
        np.asarray(
            state.getForces(asNumpy=True).value_in_unit(
                unit.kilojoule_per_mole / unit.nanometer
            )
        ),
    )


def _compare(mols, qm_atoms, electrostatic, cuda_graph=False, cutoff_type="pme"):
    e_host, f_host = _energy_and_forces(
        mols, qm_atoms, electrostatic, gpu_resident=False, cutoff_type=cutoff_type
    )
    e_dev, f_dev = _energy_and_forces(
        mols,
        qm_atoms,
        electrostatic,
        gpu_resident=True,
        cuda_graph=cuda_graph,
        cutoff_type=cutoff_type,
    )

    assert e_dev == pytest.approx(e_host, abs=1e-3)
    assert np.abs(f_dev - f_host).max() < 1e-2


def test_gpu_resident_max_mm_atoms_left_to_mm(ala_mols, monkeypatch):
    """
    MM atoms within the cutoff that don't fit in 'max_mm_atoms' are left to the
    MM force, rather than having their Coulomb energy subtracted.
    """
    from sire.qm._gpu_resident import GpuResidentCallback

    monkeypatch.setattr(GpuResidentCallback, "_resize", lambda self, state: None)

    mols = ala_mols.clone()
    charges_qm = torch.tensor(
        [atom.charge().value() for atom in mols[0].atoms()],
        dtype=torch.float64,
        device="cuda",
    )

    # The Coulomb energy that the embedding replaces, so only the MM energy and
    # the pair energy remain.
    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        xyz_qm = xyz_qm.detach().requires_grad_(True)
        xyz_mm = xyz_mm.detach().requires_grad_(True)
        r = torch.linalg.norm(xyz_mm.unsqueeze(1) - xyz_qm.unsqueeze(0), dim=2)
        energy = (
            _pair_energy(xyz_qm)
            + COULOMB * (charges_mm.unsqueeze(1) * charges_qm / r).sum()
        )
        f_qm, f_mm = _forces(energy, [xyz_qm, xyz_mm])
        return energy, f_qm, f_mm

    results = [
        _energy_and_forces(
            mols,
            mols[0],
            True,
            gpu_resident=True,
            callback=callback,
            max_mm_atoms=max_mm_atoms,
        )
        for max_mm_atoms in (None, 10)
    ]

    assert results[1][0] == pytest.approx(results[0][0], abs=1e-3)
    assert np.abs(results[1][1] - results[0][1]).max() < 1e-2


@pytest.mark.parametrize("electrostatic", [False, True])
@pytest.mark.parametrize("cuda_graph", [False, True])
def test_gpu_resident_matches_host(ala_mols, electrostatic, cuda_graph):
    """The GPU-resident callback matches the host callback, with and without a CUDA graph."""
    mols = ala_mols.clone()
    _compare(mols, mols[0], electrostatic, cuda_graph)


@pytest.mark.parametrize("cuda_graph", [False, True])
def test_gpu_resident_compile_fallback(ala_mols, monkeypatch, cuda_graph):
    """The embedding runs eagerly, with a warning, if it can't be compiled."""

    def compile(func):
        def fail(*args, **kwargs):
            raise RuntimeError("no compiler")

        return fail

    monkeypatch.setattr(torch, "compile", compile)

    mols = ala_mols.clone()
    with pytest.warns(UserWarning, match="Unable to compile the QM/MM embedding"):
        _compare(mols, mols[0], True, cuda_graph)


@pytest.mark.parametrize(
    "electrostatic, cutoff_type", [(False, "pme"), (True, "pme"), (True, "rf")]
)
def test_gpu_resident_link_atoms(electrostatic, cutoff_type):
    """
    Link atoms and the charge-shift scheme match the host callback, including
    the excluded and scaled pairs and the reaction field of the subtracted
    Coulomb energy.
    """
    system, qm_atoms = _link_atom_system()
    _compare(system, qm_atoms, electrostatic, cutoff_type=cutoff_type)


def _link_atom_system():
    """A protein fragment and nearby waters, with a QM region that needs link atoms."""
    mols = sr.load_test_files("sulfur_link_atom.prm7", "sulfur_link_atom.rst7")

    # The residues around the QM region, which contain all of the link atoms,
    # and the nearby waters.
    system = sr.system.System()
    system.add(mols[0]["residx 38:41 or residx 134:137"].extract())
    system.add(
        mols[
            "water and (molecules within 10 A of (molidx 0 and (residx 39 or residx 135)))"
        ]
    )
    system.set_space(mols.space())

    qm_atoms = system[0]["atomnum 3933:3936,2075:2081,589:617,621:625"].atoms()
    return system, qm_atoms


def test_gpu_resident_max_mm_atoms_unselected_exceptions(monkeypatch):
    """
    Excluded and scaled QM-MM pairs whose MM atoms aren't among the selected
    ones contribute nothing to the subtracted Coulomb energy, as when all MM
    atoms are passed and those atoms are beyond the cutoff.
    """
    from sire.qm._gpu_resident import GpuResidentCallback, _distances

    cutoff = 2.5
    system, qm_atoms = _link_atom_system()

    # Record whether any excluded or scaled pairs have MM atoms that weren't
    # selected, i.e. beyond the cutoff and switched, with only some selected.
    unselected = []
    embed = GpuResidentCallback._embed

    def record(self, xyz_qm, xyz_mm):
        real = (self._numbers_tensor > 0).to(xyz_qm.dtype).unsqueeze(0)
        with torch.no_grad():
            r_min = _distances(xyz_qm, xyz_mm.unsqueeze(0), real, self._cell)[2][0]
        mm = self._coulomb_tensors[0][1]
        unselected.append(
            self._max_mm_atoms < xyz_mm.shape[0]
            and bool(((r_min[mm] >= cutoff) & ~self._unswitched[mm]).any())
        )
        return embed(self, xyz_qm, xyz_mm)

    monkeypatch.setattr(GpuResidentCallback, "_embed", record)

    # Select exactly the MM atoms within the cutoff and the unswitched ones.
    def exact(self, state):
        if not state["sized"]:
            state["sized"] = True
            self._max_mm_atoms = int(self._max_mm_seen.item())
            state["tensors"]["_max_mm_atoms"] = self._max_mm_atoms

    results = []
    for resize in (lambda self, state: None, exact):
        monkeypatch.setattr(GpuResidentCallback, "_resize", resize)
        results.append(
            _energy_and_forces(system, qm_atoms, True, gpu_resident=True, cutoff=cutoff)
        )

    assert unselected[-1]

    assert results[1][0] == pytest.approx(results[0][0], abs=1e-3)
    assert np.abs(results[1][1] - results[0][1]).max() < 1e-2


def test_gpu_resident_requires_flag_types(ala_mols):
    """The device options are validated."""
    mols = ala_mols.clone()

    with pytest.raises(TypeError):
        sr.qm.create_engine(mols, mols[0], _gpu_callback(False), gpu_resident="yes")

    with pytest.raises(ValueError):
        sr.qm.create_engine(mols, mols[0], _host_callback(False), cuda_graph=True)

    with pytest.raises(ValueError):
        sr.qm.create_engine(mols, mols[0], _host_callback(False), max_mm_atoms=10)

    with pytest.raises(ValueError):
        sr.qm.create_engine(
            mols, mols[0], _gpu_callback(False), gpu_resident=True, max_mm_atoms=0
        )

    with pytest.raises(ValueError):
        sr.qm.create_engine(
            mols,
            mols[0],
            _gpu_callback(False),
            gpu_resident=True,
            mechanical_embedding=True,
            max_mm_atoms=10,
        )


@pytest.mark.parametrize("max_mm_atoms", [None, 10])
@pytest.mark.parametrize("cuda_graph", [False, True])
@pytest.mark.parametrize("neighbour_list_frequency", [0, 2])
def test_gpu_resident_max_mm_atoms(
    ala_mols, max_mm_atoms, cuda_graph, neighbour_list_frequency
):
    """
    After the first call, only the MM atoms nearest the QM region are passed,
    with or without a neighbour list, and a 'max_mm_atoms' that is too small is
    increased, with a warning.
    """
    mols = ala_mols.clone()
    num_mm = mols.num_atoms() - mols[0].num_atoms()

    sizes = []
    gpu_callback = _gpu_callback(True)

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        sizes.append(xyz_mm.shape[0])
        return gpu_callback(numbers, charges_mm, xyz_qm, xyz_mm, cell)

    e_host, f_host = _energy_and_forces(mols, mols[0], True, gpu_resident=False)

    import warnings

    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e_dev, f_dev = _energy_and_forces(
            mols,
            mols[0],
            True,
            gpu_resident=True,
            cuda_graph=cuda_graph,
            callback=callback,
            max_mm_atoms=max_mm_atoms,
            neighbour_list_frequency=neighbour_list_frequency,
        )

    warned = any("max_mm_atoms" in str(x.message) for x in w)
    assert warned == (max_mm_atoms is not None)

    assert sizes[0] == (num_mm if max_mm_atoms is None else max_mm_atoms)
    assert 10 < sizes[-1] < num_mm

    assert e_dev == pytest.approx(e_host, abs=1e-3)
    assert np.abs(f_dev - f_host).max() < 1e-2


def test_gpu_resident_graph_per_context(ala_mols):
    """Each OpenMM context keeps its own CUDA graph, including when another is destroyed."""
    mols = ala_mols.clone()
    num_calls = [0]
    gpu_callback = _gpu_callback(False)

    def callback(*args):
        num_calls[0] += 1
        return gpu_callback(*args)

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0],
        callback,
        mechanical_embedding=True,
        gpu_resident=True,
        cuda_graph=True,
    )

    dynamics = [
        qm_mols.dynamics(
            timestep="1 fs",
            constraint="none",
            qm_engine=engine,
            cutoff_type="pme",
            cutoff="9 A",
            platform="cuda",
        )
        for _ in range(2)
    ]

    num_evals = 10
    for _ in range(num_evals):
        for d in dynamics:
            d.context().getState(getEnergy=True)

    # Once captured, the graph is replayed without calling the Python callback.
    assert num_calls[0] < len(dynamics) * num_evals

    # Destroying one context mustn't discard the other's graph.
    import gc

    del dynamics[0]
    gc.collect()

    num_before = num_calls[0]
    for _ in range(num_evals):
        dynamics[0].context().getState(getEnergy=True)
    assert num_calls[0] == num_before


def test_gpu_resident_non_periodic(ala_mols):
    """A non-periodic system passes no cell to the callback."""
    cells = []
    gpu_callback = _gpu_callback(False)

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        cells.append(cell)
        return gpu_callback(numbers, charges_mm, xyz_qm, xyz_mm, cell)

    mols = ala_mols.clone()
    mols.set_property("space", sr.vol.Cartesian())

    qm_mols, engine = sr.qm.create_engine(
        mols, mols[0], callback, mechanical_embedding=True, gpu_resident=True
    )

    d = qm_mols.dynamics(
        timestep="1 fs", constraint="none", qm_engine=engine, platform="cuda"
    )
    d.context().getState(getEnergy=True)

    assert len(cells) > 0
    assert all(cell is None for cell in cells)


@pytest.mark.parametrize("is_end_states, scale", [(False, 0.5), (True, 1.0)])
def test_gpu_resident_end_states_scale(ala_mols, is_end_states, scale):
    """The callback energy isn't scaled by lambda for an end-states engine."""
    offset = [0.0]
    gpu_callback = _gpu_callback(False)

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        energy, f_qm, f_mm = gpu_callback(numbers, charges_mm, xyz_qm, xyz_mm, cell)
        return energy + offset[0], f_qm, f_mm

    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols, mols[0], callback, mechanical_embedding=True, gpu_resident=True
    )
    engine.set_is_end_states(is_end_states)

    d = qm_mols.dynamics(
        timestep="1 fs",
        constraint="none",
        qm_engine=engine,
        platform="cuda",
        lambda_value=0.5,
    )

    from openmm import unit

    def energy():
        state = d.context().getState(getEnergy=True)
        return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    nrg0 = energy()
    offset[0] = 100.0
    nrg1 = energy()

    assert nrg1 - nrg0 == pytest.approx(100.0 * scale, abs=1e-2)


def _end_state_energy(numbers, xyz):
    """A pair energy for each end state, in which ghost atoms (Z = 0) don't contribute."""
    z = numbers.to(xyz.dtype)
    d2 = ((xyz.unsqueeze(-2) - xyz.unsqueeze(-3)) ** 2).sum(dim=-1)
    return 1e-3 * (z.unsqueeze(-1) * z.unsqueeze(-2) * d2).sum(dim=(-2, -1))


def _end_states_dynamics(
    mols,
    callback,
    lam,
    cuda_graph=False,
    electrostatic=False,
    schedule=None,
    qm_atoms=None,
    switch_width=0.2,
):
    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0] if qm_atoms is None else mols[0][qm_atoms],
        callback,
        cutoff=f"{CUTOFF} A",
        switch_width=switch_width,
        mechanical_embedding=not electrostatic,
        redistribute_charge=qm_atoms is not None,
        gpu_resident=True,
        cuda_graph=cuda_graph,
        interpolate="end_states",
    )

    d = qm_mols.dynamics(
        timestep="1 fs",
        constraint="none",
        qm_engine=engine,
        platform="cuda",
        precision="mixed",
        temperature="298 K",
        lambda_value=lam,
        schedule=schedule,
    )

    return qm_mols, d


def _state(d):
    from openmm import unit

    state = d.context().getState(getEnergy=True, getForces=True, getPositions=True)

    return (
        state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
        np.asarray(
            state.getForces(asNumpy=True).value_in_unit(
                unit.kilojoule_per_mole / unit.nanometer
            )
        ),
        np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)),
    )


@pytest.mark.parametrize("lam", [0.0, 0.3, 1.0])
def test_gpu_resident_end_states(merged_ethane_methanol, lam):
    """The energy and forces interpolate between the ML energies of the end states."""
    k = [0.0]

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return k[0] * _end_state_energy(numbers, xyz_qm)

    qm_mols, d = _end_states_dynamics(merged_ethane_methanol.clone(), callback, lam)

    nrg0, forces0, xyz = _state(d)
    k[0] = 1.0
    nrg1, forces1, _ = _state(d)

    mol = qm_mols[0]
    n = mol.num_atoms()

    numbers = torch.tensor(
        [
            [atom.property(f"element{state}").num_protons() for atom in mol.atoms()]
            for state in ("0", "1")
        ]
    )
    xyz_qm = torch.tensor(xyz[:n], dtype=torch.float64).requires_grad_(True)
    energies = _end_state_energy(numbers, torch.stack((xyz_qm, xyz_qm)))
    expected = (1.0 - lam) * energies[0] + lam * energies[1]
    (grad,) = torch.autograd.grad(expected, [xyz_qm])

    assert nrg1 - nrg0 == pytest.approx(expected.item(), abs=1e-3)
    assert np.abs((forces1 - forces0)[:n] + 10.0 * grad.numpy()).max() < 1e-2
    assert np.abs((forces1 - forces0)[n:]).max() < 1e-2


def _end_state_embedding(numbers, charges_mm, xyz_qm, xyz_mm, cell):
    """
    A Coulomb energy for each end state between QM charges of Z / 10 and the
    MM charges within the cutoff, so ghost atoms don't contribute.
    """
    energies = []

    for z, q_mm, qm, mm in zip(numbers, charges_mm, xyz_qm, xyz_mm):
        r = torch.linalg.norm(
            _min_image(mm.unsqueeze(0) - qm.unsqueeze(1), cell), dim=2
        )
        q_qm = 0.1 * z.to(r.dtype)
        mask = (r < CUTOFF).to(r.dtype)
        energies.append(
            COULOMB * (mask * q_qm.unsqueeze(1) * q_mm.unsqueeze(0) / r).sum()
        )

    return torch.stack(energies)


def _end_state_electrostatic(numbers, charges_mm, xyz_qm, xyz_mm, cell):
    return torch.stack(
        (
            _end_state_energy(numbers, xyz_qm),
            _end_state_embedding(numbers, charges_mm, xyz_qm, xyz_mm, cell),
        )
    )


def _embed_schedule(embed):
    """A morph schedule with a constant 'embed' lever for the 'qmff' force."""
    schedule = sr.cas.LambdaSchedule.standard_morph()
    schedule.set_equation(stage="morph", force="qmff", lever="embed", equation=embed)
    return schedule


@pytest.mark.parametrize("embed", [None, 0.25, 1.0])
@pytest.mark.parametrize("lam", [0.0, 0.3, 1.0])
def test_gpu_resident_end_states_electrostatic(merged_ethane_methanol, lam, embed):
    """
    The energy and forces interpolate between the in vacuo and embedding
    energies of the end states, with the embedding scaled by the embed lever,
    which is off by default.
    """
    from openmm import unit

    schedule = None if embed is None else _embed_schedule(embed)

    def no_qm(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return 0.0 * xyz_qm.sum(dim=(-2, -1))

    _, d0 = _end_states_dynamics(
        merged_ethane_methanol.clone(),
        no_qm,
        lam,
        electrostatic=True,
        schedule=schedule,
        switch_width=0.0,
    )
    qm_mols, d1 = _end_states_dynamics(
        merged_ethane_methanol.clone(),
        _end_state_electrostatic,
        lam,
        electrostatic=True,
        schedule=schedule,
        switch_width=0.0,
    )

    nrg0, forces0, xyz = _state(d0)
    nrg1, forces1, _ = _state(d1)

    mol = qm_mols[0]
    n = mol.num_atoms()

    numbers = torch.tensor(
        [
            [atom.property(f"element{state}").num_protons() for atom in mol.atoms()]
            for state in ("0", "1")
        ]
    )
    charges_mm = torch.tensor(
        [atom.charge().value() for atom in qm_mols.atoms()][n:], dtype=torch.float64
    )
    cell = torch.tensor(
        np.asarray(
            d1.context()
            .getState()
            .getPeriodicBoxVectors(asNumpy=True)
            .value_in_unit(unit.angstrom)
        ),
        dtype=torch.float64,
    )

    xyz_qm = torch.tensor(xyz[:n], dtype=torch.float64).requires_grad_(True)
    xyz_mm = torch.tensor(xyz[n:], dtype=torch.float64).requires_grad_(True)

    energies = _end_state_electrostatic(
        numbers,
        charges_mm.expand(2, -1),
        torch.stack((xyz_qm, xyz_qm)),
        xyz_mm.expand(2, -1, -1),
        cell,
    )
    weight = 0.0 if embed is None else embed
    expected = (1.0 - lam) * (energies[0, 0] + weight * energies[1, 0]) + lam * (
        energies[0, 1] + weight * energies[1, 1]
    )
    grad_qm, grad_mm = torch.autograd.grad(expected, [xyz_qm, xyz_mm])

    assert nrg1 - nrg0 == pytest.approx(expected.item(), abs=1e-3)
    assert np.abs((forces1 - forces0)[:n] + 10.0 * grad_qm.numpy()).max() < 1e-2
    assert np.abs((forces1 - forces0)[n:] + 10.0 * grad_mm.numpy()).max() < 1e-2


def test_gpu_resident_end_states_electrostatic_reuse(merged_ethane_methanol):
    """Electrostatic end-state energies are reused for energy-only evaluations."""
    calls = [0]

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        calls[0] += 1
        return _end_state_electrostatic(numbers, charges_mm, xyz_qm, xyz_mm, cell)

    _, d = _end_states_dynamics(
        merged_ethane_methanol.clone(),
        callback,
        0.5,
        electrostatic=True,
        schedule=_embed_schedule(1.0),
    )

    _check_reuse(d, calls)


def _check_embedding_stage_charges(qm_mols, d):
    """
    The MM charges of the real atoms of the perturbed molecule, and of the
    other atoms, aren't changed by the embedding stages.
    """
    import openmm

    cljff = [
        f
        for f in d.context().getSystem().getForces()
        if isinstance(f, openmm.NonbondedForce)
    ][0]

    mol = qm_mols[0]
    n = mol.num_atoms()

    # Ghost atoms' charges are in the ghost forces.
    real = [
        i
        for i, atom in enumerate(mol.atoms())
        if all(atom.property(f"element{s}").num_protons() > 0 for s in "01")
    ]
    q0 = [mol.atoms()[i].property("charge0").value() for i in real]
    q1 = [mol.atoms()[i].property("charge1").value() for i in real]
    q_mm = [atom.charge().value() for atom in qm_mols.atoms()][n:]

    def charges(idxs):
        return [
            cljff.getParticleParameters(i)[0].value_in_unit(
                openmm.unit.elementary_charge
            )
            for i in idxs
        ]

    for lam, expected in ((0.0, q0), (1 / 6, q0), (1 / 3, q0), (2 / 3, q1), (1.0, q1)):
        d.set_lambda(lam)
        assert charges(real) == pytest.approx(expected, abs=1e-6)
        assert charges(range(n, qm_mols.num_atoms())) == pytest.approx(q_mm, abs=1e-6)


def test_gpu_resident_end_states_embedding_charges(merged_ethane_methanol):
    """The embedding stages don't change the MM charges."""
    schedule = sr.cas.LambdaSchedule.standard_morph()
    sr.qm.add_embedding_stages(schedule)

    qm_mols, d = _end_states_dynamics(
        merged_ethane_methanol.clone(),
        _end_state_electrostatic,
        0.0,
        electrostatic=True,
        schedule=schedule,
    )

    _check_embedding_stage_charges(qm_mols, d)


def _qm_coulomb_callback(qm_charges):
    """
    End-state embedding energies equal to the Coulomb energy between the MM
    charges of the real QM atoms of each state and the MM charges passed.
    """

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        # The isolated atoms have no embedding.
        if xyz_mm.shape[-2] == 0:
            return torch.zeros((2, 2), dtype=xyz_qm.dtype, device=xyz_qm.device)
        q_qm = torch.where(numbers > 0, qm_charges.to(xyz_qm), 0.0)
        r = torch.linalg.norm(xyz_mm.unsqueeze(-3) - xyz_qm.unsqueeze(-2), dim=-1)
        coulomb = COULOMB * (q_qm.unsqueeze(-1) * charges_mm.unsqueeze(-2) / r).sum(
            dim=(-2, -1)
        )
        return torch.stack((0.0 * xyz_qm.sum(dim=(-2, -1)), coulomb))

    return callback


@pytest.mark.parametrize("lam", [0.0, 0.5, 1.0])
def test_gpu_resident_end_states_subtracts_coulomb(merged_ethane_methanol, lam):
    """
    An embedding equal to the Coulomb energy of the MM charges of the QM atoms
    with the switched MM charges replaces exactly the interactions that are
    subtracted, so the energy and forces match mechanical embedding.
    """
    mol = merged_ethane_methanol[0]
    qm_charges = torch.tensor(
        [
            [atom.property(f"charge{state}").value() for atom in mol.atoms()]
            for state in ("0", "1")
        ],
        device="cuda",
    )

    def no_qm(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return 0.0 * xyz_qm.sum(dim=(-2, -1))

    _, d0 = _end_states_dynamics(merged_ethane_methanol.clone(), no_qm, lam)
    _, d1 = _end_states_dynamics(
        merged_ethane_methanol.clone(),
        _qm_coulomb_callback(qm_charges),
        lam,
        electrostatic=True,
        schedule=_embed_schedule(1.0),
    )

    nrg0, forces0, _ = _state(d0)
    nrg1, forces1, _ = _state(d1)

    assert nrg1 == pytest.approx(nrg0, abs=1e-2)
    assert np.abs(forces1 - forces0).max() < 1e-2


def _reaction_field(d):
    """The reaction field (k, c, cutoff) of the MM force, in Angstrom, or None."""
    import openmm

    cljff = next(
        f
        for f in d.context().getSystem().getForces()
        if isinstance(f, openmm.NonbondedForce)
    )
    if cljff.getNonbondedMethod() not in (
        openmm.NonbondedForce.CutoffPeriodic,
        openmm.NonbondedForce.CutoffNonPeriodic,
    ):
        return None

    rc = 10.0 * cljff.getCutoffDistance().value_in_unit(openmm.unit.nanometer)
    eps = cljff.getReactionFieldDielectric()
    return (
        (eps - 1.0) / ((2.0 * eps + 1.0) * rc**3),
        3.0 * eps / ((2.0 * eps + 1.0) * rc),
        rc,
    )


@pytest.mark.parametrize("cutoff_type", ["pme", "rf"])
def test_gpu_resident_subtracts_coulomb(ala_mols, cutoff_type):
    """
    An embedding equal to the electrostatic energy of the MM charges of the QM
    atoms with the switched MM charges, as calculated by the MM force, and
    returning dE/dq, replaces exactly the interactions that are subtracted, so
    the energy and forces match mechanical embedding.
    """
    mols = ala_mols.clone()
    qm_charges = torch.tensor(
        [atom.charge().value() for atom in mols[0].atoms()], device="cuda"
    )
    reaction_field = [None]

    def embedding(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        xyz_qm = xyz_qm.detach().requires_grad_(True)
        xyz_mm = xyz_mm.detach().requires_grad_(True)
        q_qm = qm_charges.to(xyz_qm)
        r = torch.linalg.norm(xyz_mm.unsqueeze(0) - xyz_qm.unsqueeze(1), dim=2)
        g = 1.0 / r
        if reaction_field[0] is not None:
            k, c, rc = reaction_field[0]
            g = torch.where(r < rc, g + k * r**2 - c, 0.0)
        phi = COULOMB * (q_qm.unsqueeze(1) * g).sum(dim=0)
        energy = (phi * charges_mm).sum()
        f_qm, f_mm = _forces(energy, [xyz_qm, xyz_mm])
        return energy.detach(), f_qm, f_mm, phi.detach()

    def zero(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return (
            0.0 * xyz_qm.sum(),
            torch.zeros_like(xyz_qm),
            torch.zeros_like(xyz_mm),
        )

    results = []
    for callback, mechanical in ((embedding, False), (zero, True)):
        qm_mols, engine = sr.qm.create_engine(
            mols,
            mols[0],
            callback,
            cutoff=f"{CUTOFF} A",
            switch_width=0.2,
            mechanical_embedding=mechanical,
            gpu_resident=True,
        )
        d = qm_mols.dynamics(
            timestep="1 fs",
            constraint="none",
            qm_engine=engine,
            cutoff_type=cutoff_type,
            cutoff="9 A",
            platform="cuda",
            precision="mixed",
        )
        reaction_field[0] = _reaction_field(d)
        assert (reaction_field[0] is None) == (cutoff_type == "pme")
        results.append(_state(d))

    (nrg, forces, _), (nrg_mech, forces_mech, _) = results

    assert nrg == pytest.approx(nrg_mech, abs=1e-2)
    assert np.abs(forces - forces_mech).max() < 1e-2


# The guanidine group of the merged zan/ose ligand, which is bonded to the rest
# of the molecule through N2 (QM1) and C4 (MM1).
_GUANIDINE = "atomidx 11:20 or atomidx 43"
_QM1, _MM1 = 11, 10


def _guanidine_link_scales(qm_mols):
    """The QM-MM1 bond scale factor of the link atom in each end state."""
    from sire.base import create_map
    from sire.qm._utils import _create_qm_mol_to_atoms, _get_link_atoms

    scales = []
    for link in (sr.morph.link_to_reference, sr.morph.link_to_perturbed):
        mols = qm_mols.clone()
        mols.update(link(mols[0]))
        qm_mol_to_atoms = _create_qm_mol_to_atoms(mols[0][_GUANIDINE].atoms())
        scales.append(_get_link_atoms(mols, qm_mol_to_atoms, create_map({}))[2][_MM1])

    return scales


@pytest.mark.parametrize("lam", [0.0, 0.3, 1.0])
def test_gpu_resident_end_states_link_atoms(merged_zan_ose, lam):
    """
    The energy and forces interpolate between the ML energies of the end
    states of part of a molecule, with the link atom of each end state.
    """
    k = [0.0]

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return k[0] * _end_state_energy(numbers, xyz_qm)

    qm_mols, d = _end_states_dynamics(
        merged_zan_ose.clone(), callback, lam, qm_atoms=_GUANIDINE
    )

    nrg0, forces0, xyz = _state(d)
    k[0] = 1.0
    nrg1, forces1, _ = _state(d)

    mol = qm_mols[0]
    qm = [atom.index().value() for atom in mol[_GUANIDINE].atoms()]

    numbers = torch.tensor(
        [
            [mol.atoms()[i].property(f"element{state}").num_protons() for i in qm] + [1]
            for state in ("0", "1")
        ]
    )

    xyz = torch.tensor(xyz, dtype=torch.float64).requires_grad_(True)
    qm1, mm1 = xyz[_QM1], xyz[_MM1]
    xyz_qm = torch.stack(
        [
            torch.cat([xyz[qm], (qm1 + scale * (mm1 - qm1)).unsqueeze(0)])
            for scale in _guanidine_link_scales(qm_mols)
        ]
    )
    energies = _end_state_energy(numbers, xyz_qm)
    expected = (1.0 - lam) * energies[0] + lam * energies[1]
    (grad,) = torch.autograd.grad(expected, [xyz])

    assert nrg1 - nrg0 == pytest.approx(expected.item(), abs=1e-3)
    assert np.abs((forces1 - forces0) + 10.0 * grad.numpy()).max() < 1e-2


def test_gpu_resident_end_states_link_atoms_charge_shift(merged_zan_ose):
    """
    With electrostatic embedding, the charge of the MM atom bonded to the QM
    region is moved to the MM atoms bonded to it in each end state, with a
    pair of virtual point charges either side of each of them. The charges of
    the other MM atoms beyond the cutoff are zero.
    """
    from openmm import unit

    recorded = []

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        if charges_mm.shape[-1] > 0:
            recorded.append(charges_mm.detach().cpu().numpy())
        return _end_state_electrostatic(numbers, charges_mm, xyz_qm, xyz_mm, cell)

    qm_mols, d = _end_states_dynamics(
        merged_zan_ose.clone(),
        callback,
        0.5,
        electrostatic=True,
        schedule=_embed_schedule(1.0),
        qm_atoms=_GUANIDINE,
        switch_width=0.0,
    )
    omm_state = d.context().getState(getEnergy=True, getPositions=True)
    xyz = torch.tensor(
        np.asarray(omm_state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)),
        dtype=torch.float64,
    )
    cell = torch.tensor(
        np.asarray(
            omm_state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom)
        ),
        dtype=torch.float64,
    )

    mol = qm_mols[0]
    qm = [atom.index().value() for atom in mol[_GUANIDINE].atoms()]
    mm = [i for i in range(len(xyz)) if i not in qm]
    mm2 = [8, 20, 21]

    expected = []
    for state, scale in zip(("0", "1"), _guanidine_link_scales(qm_mols)):
        real = [
            i for i in qm if mol.atoms()[i].property(f"element{state}").num_protons()
        ]
        qm1 = xyz[_QM1]
        link = qm1 + scale * _min_image(xyz[_MM1] - qm1, cell)
        xyz_qm = torch.cat([qm1 + _min_image(xyz[real] - qm1, cell), link[None]])
        r_min = (
            torch.linalg.norm(
                _min_image(xyz[mm].unsqueeze(0) - xyz_qm.unsqueeze(1), cell), dim=2
            )
            .min(dim=0)
            .values
        )
        assert (r_min > CUTOFF).any()

        charges = [atom.property(f"charge{state}").value() for atom in mol.atoms()] + [
            atom.charge().value() for atom in qm_mols.atoms()
        ][mol.num_atoms() :]
        frac = charges[_MM1] / len(mm2)
        for i in mm2:
            charges[i] += frac
        charges[_MM1] = 0.0
        expected.append(
            [
                charges[i] if (i in mm2 or i == _MM1 or r < CUTOFF) else 0.0
                for i, r in zip(mm, r_min.tolist())
            ]
            + [-frac] * len(mm2)
            + [frac] * len(mm2)
        )

    charges_mm = recorded[-1]
    assert charges_mm.shape == (2, len(expected[0]))
    assert np.allclose(charges_mm, expected, atol=1e-6)

    # The MM1 charge differs between the end states, so each is shifted separately.
    assert not np.isclose(expected[0][-1], expected[1][-1])


def test_gpu_resident_end_states_link_atoms_embedding_charges(merged_zan_ose):
    """The embedding stages don't change the MM charges with link atoms."""
    schedule = sr.cas.LambdaSchedule.standard_morph()
    sr.qm.add_embedding_stages(schedule)

    qm_mols, d = _end_states_dynamics(
        merged_zan_ose.clone(),
        _end_state_electrostatic,
        0.0,
        electrostatic=True,
        schedule=schedule,
        qm_atoms=_GUANIDINE,
    )

    _check_embedding_stage_charges(qm_mols, d)


@pytest.mark.parametrize("lam", [0.0, 1.0])
def test_gpu_resident_end_states_charges1(merged_ethane_methanol, lam):
    """
    The embedding of each end state uses the MM charges of that end state, e.g.
    of an alchemical ion, rather than those at lambda = 0.
    """
    from openmm import unit

    def no_qm(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return 0.0 * xyz_qm.sum(dim=(-2, -1))

    # A water near the ligand that is decoupled in the perturbed state.
    mols = sr.morph.link_to_reference(merged_ethane_methanol.clone())
    water = mols["closest 1 waters to molidx 0"].molecules()[0]
    mols.update(sr.morph.decouple(water, as_new_molecule=False))

    schedule = _embed_schedule(1.0)

    _, d0 = _end_states_dynamics(
        mols.clone(),
        no_qm,
        lam,
        electrostatic=True,
        schedule=schedule,
        switch_width=0.0,
    )
    qm_mols, d1 = _end_states_dynamics(
        mols.clone(),
        _end_state_electrostatic,
        lam,
        electrostatic=True,
        schedule=schedule,
        switch_width=0.0,
    )

    nrg0, forces0, xyz = _state(d0)
    nrg1, forces1, _ = _state(d1)

    mol = qm_mols[0]
    n = mol.num_atoms()

    numbers = torch.tensor(
        [
            [atom.property(f"element{state}").num_protons() for atom in mol.atoms()]
            for state in ("0", "1")
        ]
    )

    def mm_charges(state):
        charges = []
        for m in qm_mols.molecules()[1:]:
            name = f"charge{state}" if m.has_property("is_perturbable") else "charge"
            charges.extend(atom.property(name).value() for atom in m.atoms())
        return charges

    charges_mm = torch.tensor([mm_charges("0"), mm_charges("1")], dtype=torch.float64)
    cell = torch.tensor(
        np.asarray(
            d1.context()
            .getState()
            .getPeriodicBoxVectors(asNumpy=True)
            .value_in_unit(unit.angstrom)
        ),
        dtype=torch.float64,
    )

    xyz_qm = torch.tensor(xyz[:n], dtype=torch.float64).requires_grad_(True)
    xyz_mm = torch.tensor(xyz[n:], dtype=torch.float64).requires_grad_(True)

    def expected_energy(charges):
        energies = _end_state_electrostatic(
            numbers,
            charges,
            torch.stack((xyz_qm, xyz_qm)),
            xyz_mm.expand(2, -1, -1),
            cell,
        )
        return (1.0 - lam) * energies[:, 0].sum() + lam * energies[:, 1].sum()

    expected = expected_energy(charges_mm)
    grad_qm, grad_mm = torch.autograd.grad(expected, [xyz_qm, xyz_mm])

    # The water's charges change the embedding of the perturbed state.
    if lam == 1.0:
        reference = expected_energy(charges_mm[0].expand(2, -1))
        assert abs(expected.item() - reference.item()) > 1e-2

    assert nrg1 - nrg0 == pytest.approx(expected.item(), abs=1e-3)
    assert np.abs((forces1 - forces0)[:n] + 10.0 * grad_qm.numpy()).max() < 1e-2
    assert np.abs((forces1 - forces0)[n:] + 10.0 * grad_mm.numpy()).max() < 1e-2


def _check_reuse(d, calls):
    """
    Energy-only evaluations with unchanged positions reuse the last energies at
    other lambda values, and match evaluations that run the callback. This needs
    an integrator whose kinetic energy doesn't need the forces, e.g. Langevin
    middle, otherwise OpenMM computes the forces for every energy.
    """
    from openmm import unit

    ctx = d._d._omm_mols

    def energy(forces):
        state = ctx.getState(getEnergy=True, getForces=forces)
        return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    energy(True)

    for lam in (0.0, 0.3, 1.0):
        ctx.set_lambda(lam)
        num_calls = calls[0]
        nrg = energy(False)
        assert calls[0] == num_calls
        assert nrg == pytest.approx(energy(True), abs=1e-3)

    xyz = ctx.getState(getPositions=True).getPositions(asNumpy=True)
    xyz = xyz.value_in_unit(unit.nanometer)
    xyz[0, 0] += 0.01
    ctx.setPositions(xyz * unit.nanometer)

    num_calls = calls[0]
    energy(False)
    assert calls[0] == num_calls + 1


def test_gpu_resident_end_states_reuse(merged_ethane_methanol):
    """End-state energies are reused for energy-only evaluations."""
    calls = [0]

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        calls[0] += 1
        return _end_state_energy(numbers, xyz_qm)

    _, d = _end_states_dynamics(merged_ethane_methanol.clone(), callback, 0.5)

    _check_reuse(d, calls)


def test_gpu_resident_reuse(ala_mols):
    """The callback energy is reused for energy-only evaluations."""
    calls = [0]
    gpu_callback = _gpu_callback(False)

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        calls[0] += 1
        return gpu_callback(numbers, charges_mm, xyz_qm, xyz_mm, cell)

    qm_mols, engine = sr.qm.create_engine(
        ala_mols.clone(),
        ala_mols[0],
        callback,
        mechanical_embedding=True,
        gpu_resident=True,
    )

    d = qm_mols.dynamics(
        timestep="1 fs",
        constraint="none",
        qm_engine=engine,
        platform="cuda",
        precision="mixed",
        temperature="298 K",
    )

    _check_reuse(d, calls)


def test_gpu_resident_end_states_graph(merged_ethane_methanol):
    """A captured CUDA graph uses the current lambda."""

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return _end_state_energy(numbers, xyz_qm)

    nrgs = {}

    for cuda_graph in (False, True):
        _, d = _end_states_dynamics(
            merged_ethane_methanol.clone(), callback, 0.0, cuda_graph=cuda_graph
        )

        for lam in (0.0, 0.5, 1.0):
            d.set_lambda(lam)

            # Evaluate several times so that a CUDA graph is captured and replayed.
            for _ in range(5):
                nrg, _, _ = _state(d)

            nrgs[(cuda_graph, lam)] = nrg

    for lam in (0.0, 0.5, 1.0):
        assert nrgs[(True, lam)] == pytest.approx(nrgs[(False, lam)], abs=1e-3)


HARTREE_TO_KJ_PER_MOL = 2625.499639479


def _ani2x():
    return torchani.models.ANI2x(
        periodic_table_index=True, device="cuda", dtype=torch.float64
    )


def _ani2x_callback(model):
    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        species = torch.where(numbers > 0, numbers, -1)
        return HARTREE_TO_KJ_PER_MOL * model((species, xyz_qm)).energies

    return callback


@pytest.mark.skipif(not has_torchani, reason="Requires torchani")
@pytest.mark.parametrize("lam", [0.0, 0.5, 1.0])
def test_gpu_resident_end_states_ani2x(merged_ethane_methanol, lam):
    """
    The ANI-2x energy and forces match the model evaluated on the real atoms of
    each end state, relative to its isolated atoms.
    """
    model = _ani2x()

    def no_qm(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return 0.0 * xyz_qm.sum(dim=(-2, -1))

    _, d0 = _end_states_dynamics(merged_ethane_methanol.clone(), no_qm, lam)
    qm_mols, d1 = _end_states_dynamics(
        merged_ethane_methanol.clone(), _ani2x_callback(model), lam
    )

    nrg0, forces0, xyz = _state(d0)
    nrg1, forces1, _ = _state(d1)

    mol = qm_mols[0]
    n = mol.num_atoms()

    def ani2x(numbers, xyz_qm):
        species = torch.tensor([numbers], device="cuda")
        energies = model((species, xyz_qm.unsqueeze(0))).energies
        return HARTREE_TO_KJ_PER_MOL * energies.sum()

    expected_nrg = 0.0
    expected_forces = np.zeros((n, 3))

    for state, weight in (("0", 1.0 - lam), ("1", lam)):
        numbers = [
            atom.property(f"element{state}").num_protons() for atom in mol.atoms()
        ]
        real = [i for i, number in enumerate(numbers) if number > 0]

        xyz_qm = torch.tensor(xyz[real], dtype=torch.float64, device="cuda")
        xyz_qm.requires_grad_(True)

        nrg = ani2x([numbers[i] for i in real], xyz_qm)
        (grad,) = torch.autograd.grad(nrg, [xyz_qm])

        origin = torch.zeros((1, 3), dtype=torch.float64, device="cuda")
        reference = sum(ani2x([numbers[i]], origin).item() for i in real)

        expected_nrg += weight * (nrg.item() - reference)
        expected_forces[real] -= weight * 10.0 * grad.cpu().numpy()

    assert nrg1 - nrg0 == pytest.approx(expected_nrg, abs=1e-2)
    assert np.abs((forces1 - forces0)[:n] - expected_forces).max() < 1e-2


@pytest.mark.skipif(not has_torchani, reason="Requires torchani")
def _end_states_system(name, request):
    """An RBFE merged molecule, or a decoupled molecule for ABFE, in water."""
    if name == "decoupled_benzene":
        mols = sr.load_test_files("benzene.prm7", "benzene.rst")
        mols.update(sr.morph.decouple(mols[0], as_new_molecule=False))
        return mols

    return request.getfixturevalue(name).clone()


def _no_qm(numbers, charges_mm, xyz_qm, xyz_mm, cell):
    return 0.0 * xyz_qm.sum(dim=(-2, -1))


def test_gpu_resident_end_states_no_mm_energy(merged_ethane_methanol):
    """
    No MM intramolecular energy is left in an end state without ghost atoms.
    """
    mols = merged_ethane_methanol.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0],
        _no_qm,
        mechanical_embedding=True,
        gpu_resident=True,
        interpolate="end_states",
    )

    omm = sr.convert.to(
        qm_mols[0],
        "openmm",
        map={
            "platform": "cuda",
            "precision": "mixed",
            "constraint": "none",
            "cutoff_type": "none",
            "space": sr.vol.Cartesian(),
            "qm_engine": engine,
        },
    )
    omm.set_lambda(0.0)

    assert omm.get_energy().value() == pytest.approx(0.0, abs=1e-6)


@pytest.mark.parametrize("name", ["merged_ethane_methanol", "decoupled_benzene"])
@pytest.mark.parametrize(
    "constraint, perturbable_constraint",
    [("h_bonds", "h_bonds_not_heavy_perturbed"), ("none", "none")],
)
def test_gpu_resident_end_states_constraints(
    name, constraint, perturbable_constraint, request
):
    """
    Only the requested bonds to hydrogen of an end-state molecule are
    constrained, so that it isn't held rigid, and constraining them doesn't
    raise the QM/MM constraint warning.
    """
    import warnings

    mols = _end_states_system(name, request)

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0],
        _no_qm,
        mechanical_embedding=True,
        gpu_resident=True,
        interpolate="end_states",
    )

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        d = qm_mols.dynamics(
            timestep="1 fs",
            constraint=constraint,
            perturbable_constraint=perturbable_constraint,
            qm_engine=engine,
            platform="cuda",
        )

    assert not [w for w in caught if "constraints on the QM" in str(w.message)]

    mol = qm_mols[0]
    n = mol.num_atoms()

    system = d.context().getSystem()
    constrained = {
        tuple(sorted(system.getConstraintParameters(i)[:2]))
        for i in range(system.getNumConstraints())
    }
    constrained = {pair for pair in constrained if pair[1] < n}

    expected = set()

    if constraint != "none":
        for bond in mol.bonds():
            pair = tuple(
                sorted((bond.atom0().index().value(), bond.atom1().index().value()))
            )
            if any(
                mol.atoms()[i].property(f"element{state}").num_protons() == 1
                for i in pair
                for state in ("0", "1")
            ):
                expected.add(pair)

        assert len(expected) > 0

    assert constrained == expected


@pytest.mark.skipif(not has_torchani, reason="Requires torchani")
@pytest.mark.parametrize("name", ["merged_ethane_methanol", "decoupled_benzene"])
def test_gpu_resident_end_states_ani2x_dynamics(name, request):
    """
    Dynamics with ANI-2x end states, using SOMD2's default constraints and
    timestep with hydrogen mass repartitioning, stays finite and the molecule
    isn't held rigid.
    """
    mols = sr.morph.repartition_hydrogen_masses(
        sr.morph.link_to_reference(_end_states_system(name, request)),
        mass_factor=1.5,
    )

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0],
        _ani2x_callback(_ani2x()),
        mechanical_embedding=True,
        gpu_resident=True,
        interpolate="end_states",
    )

    d = qm_mols.dynamics(
        timestep="4 fs",
        temperature="298 K",
        constraint="h_bonds",
        perturbable_constraint="h_bonds_not_heavy_perturbed",
        qm_engine=engine,
        platform="cuda",
        precision="mixed",
        lambda_value=0.5,
    )
    d.minimise()

    _, _, xyz0 = _state(d)
    d.run("1 ps", energy_frequency="0.1 ps", frame_frequency=0)
    nrg, forces, xyz1 = _state(d)

    assert np.isfinite(nrg)
    assert np.isfinite(forces).all()

    # The distances between the molecule's atoms, other than the constrained
    # bonds to hydrogen, change.
    n = qm_mols[0].num_atoms()
    system = d.context().getSystem()
    constrained = {
        tuple(sorted(system.getConstraintParameters(i)[:2]))
        for i in range(system.getNumConstraints())
    }
    pairs = [
        (i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in constrained
    ]
    r0 = np.array([np.linalg.norm(xyz0[i] - xyz0[j]) for i, j in pairs])
    r1 = np.array([np.linalg.norm(xyz1[i] - xyz1[j]) for i, j in pairs])
    assert np.abs(r1 - r0).max() > 1e-3


def test_gpu_resident_make_whole(ala_mols):
    """A QM region split across the box by OpenMM is passed to the callback whole."""
    mols = ala_mols.clone()

    # Put the dipeptide by the low x face, with a nearby water centred outside the box,
    # so that OpenMM wraps the water to the far side.
    centre = sr.io.get_coords_array(mols[0]).mean(axis=0)
    shift = sr.maths.Vector(1.0 - centre[0], 0, 0)
    mols.update([mol.move().translate(shift).commit() for mol in mols.molecules()])

    centre = sr.io.get_coords_array(mols[0]).mean(axis=0)
    box = np.array([x.value() for x in mols.space().dimensions()])

    def distance(i):
        delta = sr.io.get_coords_array(mols[i]).mean(axis=0) - centre
        return np.linalg.norm(delta - box * np.round(delta / box))

    waters = [
        i
        for i in range(1, mols.num_molecules())
        if sr.io.get_coords_array(mols[i]).mean(axis=0)[0] < 0
    ]
    water = min(waters, key=distance)

    positions = []
    gpu_callback = _gpu_callback(False)

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        positions.append(xyz_qm.detach().cpu().numpy())
        return gpu_callback(numbers, charges_mm, xyz_qm, xyz_mm, cell)

    qm_mols, engine = sr.qm.create_engine(
        mols,
        f"molidx 0 or molidx {water}",
        callback,
        mechanical_embedding=True,
        gpu_resident=True,
    )

    d = qm_mols.dynamics(
        timestep="1 fs", constraint="none", qm_engine=engine, platform="cuda"
    )
    d.context().getState(getEnergy=True)

    assert len(positions) > 0
    xyz = positions[-1]
    assert np.linalg.norm(xyz - xyz[0], axis=1).max() < 12.0


def test_gpu_resident_make_whole_triclinic(triclinic_protein):
    """As above, for two waters that OpenMM wraps apart across a skewed face of the box."""
    import openmm

    mols = triclinic_protein.clone()

    # Find two nearby waters stored far apart, with the wrap along the skewed c vector.
    d = mols.dynamics(timestep="1 fs", constraint="none", platform="cuda")
    state = d.context().getState(getPositions=True, enforcePeriodicBox=True)
    positions = state.getPositions(asNumpy=True).value_in_unit(openmm.unit.angstrom)
    box = np.array(
        state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(openmm.unit.angstrom)
    )
    inv_box = np.linalg.inv(box)

    sizes = [mol.num_atoms() for mol in mols.molecules()]
    starts = np.cumsum([0] + sizes)[:-1]
    waters = [i for i, size in enumerate(sizes) if size == 3]
    oxygens = positions[starts[waters]]

    pair = None
    for i, water in enumerate(waters):
        delta = oxygens - oxygens[i]
        shift = np.round(delta @ inv_box)
        r = np.linalg.norm(delta - shift @ box, axis=1)
        found = np.where(
            (r < 4.0) & (np.linalg.norm(delta, axis=1) > 15.0) & (shift[:, 2] != 0)
        )[0]
        if len(found) > 0:
            pair = sorted([water, waters[found[0]]])
            break
    assert pair is not None

    atoms = np.concatenate([np.arange(starts[i], starts[i] + 3) for i in pair])
    delta = positions[atoms] - positions[atoms[0]]
    expected = delta - np.round(delta @ inv_box) @ box

    recorded = []
    gpu_callback = _gpu_callback(False)

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        recorded.append(xyz_qm.detach().cpu().numpy())
        return gpu_callback(numbers, charges_mm, xyz_qm, xyz_mm, cell)

    qm_mols, engine = sr.qm.create_engine(
        mols,
        f"molidx {pair[0]} or molidx {pair[1]}",
        callback,
        mechanical_embedding=True,
        gpu_resident=True,
    )

    d = qm_mols.dynamics(
        timestep="1 fs", constraint="none", qm_engine=engine, platform="cuda"
    )
    d.context().getState(getEnergy=True)

    assert len(recorded) > 0
    xyz = recorded[-1]
    assert np.allclose(xyz - xyz[0], expected, atol=1e-3)


def _reduced_image(delta, box):
    """OpenMM's reduced-box imaging, as the GPU-resident engine used before #565."""
    delta = delta - np.round(delta[:, 2] / box[2, 2])[:, None] * box[2]
    delta = delta - np.round(delta[:, 1] / box[1, 1])[:, None] * box[1]
    delta[:, 0] -= np.round(delta[:, 0] / box[0, 0]) * box[0, 0]
    return delta


def _nearest_image(delta, box):
    shifts = np.array(list(itertools.product(range(-2, 3), repeat=3))) @ box
    images = delta[:, None, :] - shifts[None]
    nearest = np.linalg.norm(images, axis=-1).argmin(axis=1)
    return images[np.arange(len(delta)), nearest]


def test_gpu_resident_make_whole_triclinic_far(triclinic_protein):
    """
    As above, for a QM region with atoms further from the first than half the
    box's perpendicular width, which reduced-box imaging alone gets wrong.
    """
    import openmm

    mols = triclinic_protein.clone()

    d = mols.dynamics(timestep="1 fs", constraint="none", platform="cuda")
    state = d.context().getState(getPositions=True, enforcePeriodicBox=True)
    positions = state.getPositions(asNumpy=True).value_in_unit(openmm.unit.angstrom)
    box = np.array(
        state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(openmm.unit.angstrom)
    )

    sizes = [mol.num_atoms() for mol in mols.molecules()]
    starts = np.cumsum([0] + sizes)[:-1]
    waters = [i for i, size in enumerate(sizes) if size == 3]

    # Waters within half the shortest box vector of the first, but beyond half
    # the perpendicular width along c.
    first = waters[0]
    delta = _nearest_image(positions[starts[waters]] - positions[starts[first]], box)
    far = [
        water
        for water, r in zip(waters, delta)
        if abs(r[2]) > 0.5 * box[2, 2] + 1.0 and np.linalg.norm(r) < 0.45 * box[0, 0]
    ]
    assert len(far) >= 3
    region = [first] + far[:3]

    atoms = np.concatenate([np.arange(starts[i], starts[i] + 3) for i in region])
    delta = positions[atoms] - positions[atoms[0]]
    expected = _nearest_image(delta, box)
    assert not np.allclose(_reduced_image(delta, box), expected, atol=1e-3)

    recorded = []
    gpu_callback = _gpu_callback(False)

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        recorded.append(xyz_qm.detach().cpu().numpy())
        return gpu_callback(numbers, charges_mm, xyz_qm, xyz_mm, cell)

    qm_mols, engine = sr.qm.create_engine(
        mols,
        " or ".join(f"molidx {i}" for i in region),
        callback,
        mechanical_embedding=True,
        gpu_resident=True,
    )

    d = qm_mols.dynamics(
        timestep="1 fs", constraint="none", qm_engine=engine, platform="cuda"
    )
    d.context().getState(getEnergy=True)

    assert len(recorded) > 0
    xyz = recorded[-1]
    assert np.allclose(xyz - xyz[0], expected, atol=1e-3)


def test_gpu_resident_emle_engine(ala_mols):
    """sr.qm.emle with gpu_resident returns an EMLEEngine whose force matches the host route."""
    emle_models = pytest.importorskip("emle.models")

    import openmm

    from sire.qm._emle import EMLEEngine

    def force_energy(force, mols):
        system = openmm.System()
        for _ in range(mols.num_atoms()):
            system.addParticle(1.0)
        a, b, c = [x.to("nanometer") for x in mols.space().dimensions()]
        system.setDefaultPeriodicBoxVectors(
            openmm.Vec3(a, 0, 0), openmm.Vec3(0, b, 0), openmm.Vec3(0, 0, c)
        )
        system.addForce(force)
        context = openmm.Context(
            system,
            openmm.VerletIntegrator(0.001),
            openmm.Platform.getPlatformByName("CUDA"),
            {"Precision": "mixed"},
        )
        context.setPositions(sr.io.get_coords_array(mols) / 10.0)
        energy = context.getState(getEnergy=True).getPotentialEnergy()
        return energy.value_in_unit(openmm.unit.kilojoule_per_mole)

    energies = []
    for gpu_resident in (False, True):
        mols = ala_mols.clone()
        model = emle_models.ANI2xEMLE(
            cutoff=7.5, device=torch.device("cuda"), dense_aev=True
        )
        _, engine = sr.qm.emle(mols, mols[0], model, gpu_resident=gpu_resident)

        if gpu_resident:
            assert isinstance(engine, EMLEEngine)

        emle_force, _ = engine.get_forces()
        energies.append(force_energy(emle_force, mols))

    assert np.isfinite(energies[1])
    assert energies[1] == pytest.approx(energies[0], abs=1e-2)


@pytest.mark.parametrize("mechanical", [False, True])
@pytest.mark.parametrize("lam", [0.0, 0.5, 1.0])
def test_gpu_resident_emle_end_states(merged_ethane_methanol, lam, mechanical):
    """
    The ANI2xEMLE end-state energy and forces match the model evaluated on the
    real atoms of each end state, with its total charge, relative to its
    isolated atoms. With mechanical embedding, only the in vacuo energy is used.
    """
    emle_models = pytest.importorskip("emle.models")
    if not hasattr(emle_models, "preprocess"):
        pytest.skip("emle-engine doesn't provide emle.models.preprocess")

    from openmm import unit

    model = emle_models.ANI2xEMLE(device=torch.device("cuda"), dtype=torch.float64)

    def no_qm(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        return 0.0 * xyz_qm.sum(dim=(-2, -1))

    # Switch the embedding on throughout.
    schedule = _embed_schedule(1.0)

    _, d0 = _end_states_dynamics(
        merged_ethane_methanol.clone(),
        no_qm,
        lam,
        electrostatic=not mechanical,
        schedule=schedule,
    )

    mols = merged_ethane_methanol.clone()
    qm_mols, engine = sr.qm.emle(
        mols,
        mols[0],
        model,
        gpu_resident=True,
        interpolate="end_states",
        mechanical_embedding=mechanical,
    )
    d1 = qm_mols.dynamics(
        timestep="1 fs",
        constraint="none",
        qm_engine=engine,
        platform="cuda",
        precision="mixed",
        temperature="298 K",
        lambda_value=lam,
        schedule=schedule,
    )

    nrg0, forces0, xyz = _state(d0)
    nrg1, forces1, _ = _state(d1)

    mol = qm_mols[0]
    n = mol.num_atoms()

    device = torch.device("cuda")
    charges_mm = torch.tensor(
        [atom.charge().value() for atom in qm_mols.atoms()][n:],
        dtype=torch.float64,
        device=device,
    ).unsqueeze(0)
    cell = torch.tensor(
        np.asarray(
            d1.context()
            .getState()
            .getPeriodicBoxVectors(asNumpy=True)
            .value_in_unit(unit.angstrom)
        ),
        dtype=torch.float64,
        device=device,
    )
    xyz_mm = torch.tensor(xyz[n:], dtype=torch.float64, device=device)
    xyz_mm.requires_grad_(True)

    expected_nrg = 0.0
    expected_forces = np.zeros_like(forces1)

    for state, weight in (("0", 1.0 - lam), ("1", lam)):
        numbers = [
            atom.property(f"element{state}").num_protons() for atom in mol.atoms()
        ]
        real = [i for i, number in enumerate(numbers) if number > 0]
        charge = round(
            sum(atom.property(f"charge{state}").value() for atom in mol.atoms())
        )

        z = torch.tensor([[numbers[i] for i in real]], device=device)
        xyz_qm = torch.tensor(xyz[real], dtype=torch.float64, device=device)
        xyz_qm.requires_grad_(True)

        qm, mm, q = emle_models.preprocess(
            z,
            charges_mm,
            xyz_qm.unsqueeze(0),
            xyz_mm.unsqueeze(0),
            cell,
            7.5,
            switch_width=0.2,
            use_switching_function=True,
        )
        energies = model(
            z,
            q,
            qm,
            mm,
            cell=cell,
            qm_charge=charge,
            preprocess=False,
            use_switching_function=False,
        )
        if mechanical:
            energies = energies[0]
        nrg = HARTREE_TO_KJ_PER_MOL * energies.sum()
        grad_qm, grad_mm = torch.autograd.grad(
            nrg, [xyz_qm, xyz_mm], allow_unused=True, materialize_grads=True
        )

        empty_q = torch.zeros((1, 0), dtype=torch.float64, device=device)
        empty_xyz = torch.zeros((1, 0, 3), dtype=torch.float64, device=device)
        origin = torch.zeros((1, 1, 3), dtype=torch.float64, device=device)
        reference = sum(
            HARTREE_TO_KJ_PER_MOL
            * model(
                torch.tensor([[numbers[i]]], device=device),
                empty_q,
                origin,
                empty_xyz,
                cell=cell,
            )[0].item()
            for i in real
        )

        expected_nrg += weight * (nrg.item() - reference)
        expected_forces[real] -= weight * 10.0 * grad_qm.cpu().numpy()
        expected_forces[n:] -= weight * 10.0 * grad_mm.cpu().numpy()

    # The embedding acts on the MM atoms.
    if not mechanical:
        assert np.abs(expected_forces[n:]).max() > 1.0

    assert nrg1 - nrg0 == pytest.approx(expected_nrg, abs=1e-2)
    assert np.abs((forces1 - forces0) - expected_forces).max() < 1e-2
