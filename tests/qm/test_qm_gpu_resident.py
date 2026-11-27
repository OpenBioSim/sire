import os

import numpy as np
import pytest

import sire as sr

try:
    import torch

    has_cuda = torch.cuda.is_available()
except Exception:
    has_cuda = False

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


def _energy_and_forces(mols, qm_atoms, electrostatic, gpu_resident, cuda_graph=False):
    callback = (
        _gpu_callback(electrostatic) if gpu_resident else _host_callback(electrostatic)
    )

    qm_mols, engine = sr.qm.create_engine(
        mols,
        qm_atoms,
        callback,
        cutoff=f"{CUTOFF} A",
        mechanical_embedding=not electrostatic,
        switch_width=0.0,
        gpu_resident=gpu_resident,
        cuda_graph=cuda_graph,
    )

    d = qm_mols.dynamics(
        timestep="1 fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type="pme",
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


def _compare(mols, qm_atoms, electrostatic, cuda_graph=False):
    e_host, f_host = _energy_and_forces(
        mols, qm_atoms, electrostatic, gpu_resident=False
    )
    e_dev, f_dev = _energy_and_forces(
        mols,
        qm_atoms,
        electrostatic,
        gpu_resident=True,
        cuda_graph=cuda_graph,
    )

    assert e_dev == pytest.approx(e_host, abs=1e-3)
    assert np.abs(f_dev - f_host).max() < 1e-2


@pytest.mark.parametrize("electrostatic", [False, True])
@pytest.mark.parametrize("cuda_graph", [False, True])
def test_gpu_resident_matches_host(ala_mols, electrostatic, cuda_graph):
    """The GPU-resident callback matches the host callback, with and without a CUDA graph."""
    mols = ala_mols.clone()
    _compare(mols, mols[0], electrostatic, cuda_graph)


@pytest.mark.parametrize("electrostatic", [False, True])
def test_gpu_resident_link_atoms(electrostatic):
    """Link atoms and the charge-shift scheme match the host callback."""
    mols = sr.load_test_files("sulfur_link_atom.prm7", "sulfur_link_atom.rst7")
    qm_atoms = mols[0]["atomnum 3933:3936,2075:2081,589:617,621:625"].atoms()
    _compare(mols, qm_atoms, electrostatic)


def test_gpu_resident_requires_flag_types(ala_mols):
    """The device options are validated."""
    mols = ala_mols.clone()

    with pytest.raises(TypeError):
        sr.qm.create_engine(mols, mols[0], _gpu_callback(False), gpu_resident="yes")

    with pytest.raises(ValueError):
        sr.qm.create_engine(mols, mols[0], _host_callback(False), cuda_graph=True)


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


def test_gpu_resident_make_whole():
    """The QM atoms are imaged about the first, with gradients passed through."""
    from sire.qm._gpu_resident import GpuResidentCallback

    callback = GpuResidentCallback(None)
    callback._cell = torch.eye(3, dtype=torch.float64) * 10.0

    xyz = torch.tensor(
        [[1.0, 1.0, 1.0], [9.5, 1.0, 1.0]], dtype=torch.float64
    ).requires_grad_(True)
    whole = callback._make_whole(xyz)

    assert torch.allclose(whole[1], torch.tensor([-0.5, 1.0, 1.0], dtype=torch.float64))

    (grad,) = torch.autograd.grad(whole.sum(), xyz)
    assert torch.allclose(grad, torch.ones_like(xyz))

    callback._cell = None
    assert callback._make_whole(xyz) is xyz


def test_gpu_resident_emle_engine(ala_mols):
    """sr.qm.emle with gpu_resident returns an EMLEEngine whose force matches the host route."""
    emle_models = pytest.importorskip("emle.models")
    if not hasattr(emle_models, "preprocess"):
        pytest.skip("emle-engine doesn't provide emle.models.preprocess")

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
