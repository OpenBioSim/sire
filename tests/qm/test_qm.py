import numpy as np
import pytest
import tempfile

from sire.legacy.Convert import PyQMCallback

import sire as sr

try:
    from emle.calculator import EMLECalculator

    has_emle = True
except:
    has_emle = False

try:
    from openmmml import MLPotential

    has_openmm_ml = True
except:
    has_openmm_ml = False


def test_callback_method():
    """Makes sure that a callback method works correctly"""

    class Test:
        def callback(self, a, b, c, d, e=None, f=None):
            return (42, d, c)

    # Instantiate the class.
    test = Test()

    # Create a callback object.
    cb = PyQMCallback(test, "callback")

    # Create some lists to hold test data.
    a = [1, 2]
    b = [3, 4]
    c = [a, b]
    d = [b, a]
    e = [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
    f = [4, 7]

    # Call the callback.
    result = cb.call(a, b, c, d, e, f)

    # Make sure the result is correct.
    assert result == (42, d, c) == test.callback(a, b, c, d, e, f)


def test_callback_function():
    """Makes sure that a callback function works correctly"""

    def callback(a, b, c, d, e=None, f=None):
        return (42, d, c)

    # Create a callback object.
    cb = PyQMCallback(callback, "")

    # Create some lists to hold test data.
    a = [1, 2]
    b = [3, 4]
    c = [a, b]
    d = [b, a]
    e = [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
    f = [4, 5]

    # Call the callback.
    result = cb.call(a, b, c, d, e, f)

    # Make sure the result is correct.
    assert result == (42, d, c) == callback(a, b, c, d, e, f)


@pytest.mark.parametrize(
    "selection, expected",
    [
        (
            "residx 0",
            (
                {6: 4},
                {6: [7, 8]},
                {6: 0.8164794007490638},
            ),
        ),
        (
            "residx 1",
            (
                {4: 6, 16: 14},
                {4: [1, 5], 16: [17, 18]},
                {4: 0.7565543071161049, 16: 0.8164794007490638},
            ),
        ),
        (
            "residx 2",
            (
                {14: 16},
                {14: [8, 15]},
                {14: 0.7565543071161049},
            ),
        ),
        (
            # QM atom 8 is bonded to MM1 atoms 6 and 10.
            "atomidx 8,9 or atomidx 14:22",
            (
                {6: 8, 10: 8},
                {6: [4, 7], 10: [11, 12, 13]},
                {6: 0.7522429261559697, 10: 0.7142857142857143},
                [[6, 10]],
            ),
        ),
    ],
)
def test_link_atoms(ala_mols, selection, expected):
    """
    Make sure that the link atoms are correctly identified.
    """

    from sire.base import create_map as _create_map
    from sire.qm._utils import _create_qm_mol_to_atoms, _get_link_atoms

    # Create a local copy of the test system.
    mols = ala_mols

    # Extract the QM atom selection.
    qm_atoms = mols[0][selection].atoms()

    # Create the mapping between molecule numbers and QM atoms.
    qm_mol_to_atoms = _create_qm_mol_to_atoms(qm_atoms)

    # Get link atom information.
    mm1_to_qm, mm1_to_mm2, bond_scale_factors, mm1_indices = _get_link_atoms(
        mols, qm_mol_to_atoms, _create_map({})
    )

    assert mm1_to_qm == expected[0]
    assert mm1_to_mm2 == expected[1]
    assert bond_scale_factors == expected[2]

    if len(expected) > 3:
        assert [
            sorted(idx.value() for idx in idxs) for idxs in mm1_indices
        ] == expected[3]


def test_link_atoms_non_carbon():
    """
    Make sure that the link atoms are correctly identified.
    """

    from sire.base import create_map as _create_map
    from sire.qm._utils import _create_qm_mol_to_atoms, _get_link_atoms

    # Load the test system with a non-carbon link atoms.
    mols = sr.load_test_files("sulfur_link_atom.prm7", "sulfur_link_atom.rst7")

    # The selection for the QM region.
    selection = "atomnum 3933:3936,2075:2081,589:617,621:625"

    # Extract the QM atom selection.
    qm_atoms = mols[0][selection].atoms()

    # Create the mapping between molecule numbers and QM atoms.
    qm_mol_to_atoms = _create_qm_mol_to_atoms(qm_atoms)

    # Get link atom information.
    mm1_to_qm, mm1_to_mm2, bond_scale_factors, mm1_indices = _get_link_atoms(
        mols, qm_mol_to_atoms, _create_map({})
    )

    expected_mm1_to_qm = {586: 588, 618: 620, 2071: 2074}
    expected_mm1_to_mm2 = {
        586: [578, 583, 587],
        618: [616, 619, 624],
        2071: [2069, 2072, 2073],
    }
    expected_bond_scale_factors = {
        586: 0.7403314917127072,
        618: 0.7142857142857143,
        2071: 0.7142857142857143,
    }

    assert mm1_to_qm == expected_mm1_to_qm
    assert mm1_to_mm2 == expected_mm1_to_mm2
    assert bond_scale_factors == expected_bond_scale_factors

    # There is no S-H bond in the force field, so the link uses a typical S-H length.
    c_s_bond_length = 1.81
    assert np.isclose(bond_scale_factors[586] * c_s_bond_length, 1.34, rtol=1e-6)


@pytest.mark.parametrize(
    "selection, match",
    [
        # MM1 atoms 4 and 6 are bonded to each other.
        ("atomidx 0:4 or atomidx 8:22", "to another MM atom"),
        # MM1 atoms 4 and 8 share MM2 atom 6.
        ("atomidx 0:4 or atomidx 14:22", "more than one MM atom"),
    ],
)
def test_link_atoms_unsupported(ala_mols, selection, match):
    """
    Make sure that link atom layouts the charge shift method can't handle
    are rejected.
    """

    from sire.base import create_map as _create_map
    from sire.qm._utils import _create_qm_mol_to_atoms, _get_link_atoms

    qm_atoms = ala_mols[0][selection].atoms()
    qm_mol_to_atoms = _create_qm_mol_to_atoms(qm_atoms)

    with pytest.raises(Exception, match=match):
        _get_link_atoms(ala_mols, qm_mol_to_atoms, _create_map({}))


def test_link_atoms_multiple_warning(ala_mols):
    """
    Make sure that a warning is raised when a QM atom has multiple link atoms.
    """

    from sire.base import create_map as _create_map
    from sire.qm._utils import _create_qm_mol_to_atoms, _get_link_atoms

    qm_atoms = ala_mols[0]["atomidx 8,9 or atomidx 14:22"].atoms()
    qm_mol_to_atoms = _create_qm_mol_to_atoms(qm_atoms)

    with pytest.warns(UserWarning, match="multiple link atoms"):
        _get_link_atoms(ala_mols, qm_mol_to_atoms, _create_map({}))


def test_charge_redistribution():
    """
    Make sure that charge redistribution works correctly.
    """

    import sire as sr

    from sire.base import create_map
    from sire.qm._utils import _check_charge
    from sire.mol import selection_to_atoms

    # A selection for the QM region. This is a subset of a TRP residue.
    selection = "residx 118 and not atomname C, CA, H, HA, N, O"

    # The inverse selection.
    not_selection = f"not ({selection})"

    # Load the AbyU test system.
    mols = sr.load_test_files("abyu.prm7", "abyu.rst7")

    # Selet the QM atoms.
    qm_atoms = selection_to_atoms(mols, selection)

    # Get the charges of both regions.
    charge0 = mols[selection].charge()
    charge1 = mols[not_selection].charge()

    # Check the charges, redistributing to the nearest integer.
    _check_charge(mols, qm_atoms, create_map({}), redistribute_charge=True)

    # Get the new charges.
    new_charge0 = mols[selection].charge()
    new_charge1 = mols[not_selection].charge()

    # Make sure the QM charge has been redistributed to the nearest integer.
    assert np.isclose(round(charge0.value()), new_charge0.value(), rtol=1e-4)

    # Make sure the remainder has beeen redistributed to the other atoms.
    assert np.isclose((charge0 + charge1).value(), new_charge1.value(), rtol=1e-4)

    # Make sure the check fails if we don't redistribute the charge.
    with pytest.raises(Exception):
        _check_charge(mols, qm_atoms, create_map({}), redistribute_charge=False)


def test_charge_redistribution_merged(ala_mols):
    """
    The merged molecule, whose charges are used by the MM force, has the same
    redistributed charges as the engine.
    """
    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0]["residx 1 and not atomname C,O"],
        lambda *args, **kwargs: (0.0, [], []),
        redistribute_charge=True,
    )

    mol = qm_mols[0]
    charges = engine.get_charges()
    merged = [atom.property("charge0").value() for atom in mol.atoms()]

    assert np.allclose(merged, charges[: mol.num_atoms()], atol=1e-6)
    qm = list(engine.get_atoms())
    assert sum(charges[i] for i in qm) == pytest.approx(
        round(sum(charges[i] for i in qm))
    )


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
@pytest.mark.parametrize("selection", ["molidx 0", "resname ALA"])
def test_emle_interpolate(ala_mols, selection):
    """
    Make sure that lambda interpolation between pure MM and EMLE potentials works.
    """

    # Create a local copy of the test system.
    mols = ala_mols.clone()

    # Create an EMLE calculator.
    calculator = EMLECalculator(device="cpu")

    # Create a dynamics object.
    d = mols.dynamics(timestep="1fs", constraint="none", platform="cpu")

    # Get the pure MM energy.
    nrg_mm = d.current_potential_energy()

    # Create an EMLE engine bound to the calculator.
    mols, engine = sr.qm.emle(mols, selection, calculator)

    # Create a QM/MM capable dynamics object.
    d = mols.dynamics(
        timestep="1fs", constraint="none", qm_engine=engine, platform="cpu"
    )

    # Get the pure EMLE energy.
    nrg_emle = d.current_potential_energy()

    # Get interpolated MM energy.
    d.set_lambda(0.0)
    nrg_mm_interp = d.current_potential_energy()

    # Make sure this agrees with the standard MM energy.
    assert np.isclose(nrg_mm_interp.value(), nrg_mm.value(), rtol=1e-4)

    # Now get the interpolated energy at lambda = 0.5.
    d.set_lambda(0.5)
    nrg_interp = d.current_potential_energy()

    # Make sure the interpolated energy is correct. Note that the interpolation
    # is actually non-linear so the energies are not exactly the average of the
    # two states.
    assert np.isclose(nrg_interp.value(), 0.5 * (nrg_mm + nrg_emle).value(), rtol=1e-4)


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
@pytest.mark.skipif(not has_openmm_ml, reason="openmm-ml is not installed")
def test_emle_openmm_ml(ala_mols):
    """
    Make sure that the EMLE engine can be used with OpenMM-ML.
    """

    import openmm
    import sire as sr

    # Create a local copy of the test system.
    mols = ala_mols.clone()

    # Create an EMLE calculator.
    calculator = EMLECalculator(backend="torchani", device="cpu")

    # Create an EMLE engine bound to the calculator.
    emle_mols, engine = sr.qm.emle(mols, mols[0], calculator)

    # Create a QM/MM capable dynamics object.
    d = emle_mols.dynamics(
        timestep="1fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type="pme",
        cutoff="7.5 A",
        platform="cpu",
    )

    # Get the energy.
    nrg_sire = d.current_potential_energy().to("kJ_per_mol")

    with tempfile.TemporaryDirectory() as tmpdir:
        # Create a new EMLECalculator without a backend.
        calculator = EMLECalculator(backend=None, device="cpu")

        # Create an EMLE engine bound to the calculator.
        emle_mols, engine = sr.qm.emle(mols, mols[0], calculator)

        # Write the sytem to an AMBER coordinate and topology file.
        files = sr.expand(tmpdir, ["ala.rst7", "ala.prm7"])
        for file in files:
            sr.save(mols, file)

        # Load back the files and create an OpenMM topology.
        inpcrd = openmm.app.AmberInpcrdFile(f"{tmpdir}/ala.rst7")
        prmtop = openmm.app.AmberPrmtopFile(f"{tmpdir}/ala.prm7")
        topology = prmtop.topology

        # Create the MM system.
        mm_system = prmtop.createSystem(
            nonbondedMethod=openmm.app.PME,
            nonbondedCutoff=7.5 * openmm.unit.angstrom,
            constraints=openmm.app.HBonds,
        )

        # Define the ML region.
        ml_atoms = list(range(mols[0].num_atoms()))

        # Create the mixed ML/MM system.
        potential = MLPotential("ani2x")
        ml_system = potential.createMixedSystem(
            topology, mm_system, ml_atoms, interpolate=False
        )

        # Get the OpenMM forces from the engine.
        emle_force, interpolation_force = engine.get_forces()

        # Add the EMLE force to the system.
        ml_system.addForce(emle_force)

        # Turn off the dispersion correction to match Sire's calculation
        # and set the QM atoms to have zero charge.
        for force in ml_system.getForces():
            if isinstance(force, openmm.NonbondedForce):
                for i in ml_atoms:
                    _, sigma, epsilon = force.getParticleParameters(i)
                    force.setParticleParameters(i, 0, sigma, epsilon)
                force.setUseDispersionCorrection(False)

        # Create the integrator.
        integrator = openmm.LangevinMiddleIntegrator(
            300 * openmm.unit.kelvin,
            1.0 / openmm.unit.picosecond,
            0.002 * openmm.unit.picosecond,
        )

        # Create the context.
        context = openmm.Context(ml_system, integrator)

        # Set the positions.
        context.setPositions(inpcrd.positions)

        # Get the energy.
        state = context.getState(getEnergy=True)
        nrg_openmm = state.getPotentialEnergy().value_in_unit(
            openmm.unit.kilojoules_per_mole
        )

        # Make sure the energies are close.
        assert np.isclose(nrg_openmm, nrg_sire, rtol=1e-6)


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
def test_emle_indirect(ala_mols):
    """
    Make sure that a QM/MM dynamics object can be created using the indirect
    setup for EMLE engines.
    """

    # Create a local copy of the test system.
    mols = ala_mols.clone()

    # Create an EMLE calculator.
    calculator = EMLECalculator(backend="torchani", device="cpu")

    # Create an EMLE engine bound to the calculator.
    emle_mols, engine = sr.qm.create_engine(
        mols, mols[0], calculator, callback="_sire_callback"
    )

    # Create a QM/MM capable dynamics object.
    d = emle_mols.dynamics(
        timestep="1fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type="pme",
        cutoff="7.5 A",
        platform="cpu",
    )

    # Get the potential energy. This will fail if the callback can't be found.
    d.current_potential_energy()


def test_create_engine(ala_mols):
    """
    Make sure that a QM/MM engine can be created and used via a simple callback
    function.
    """

    def energy(qm_energy):
        # A test callback function. Returns a known energy and dummy forces.
        def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
            return (qm_energy, xyz_qm, xyz_mm)

        # Create a local copy of the test system.
        mols = ala_mols.clone()

        # Create a QM engine bound to the callback.
        qm_mols, engine = sr.qm.create_engine(
            mols,
            mols[0],
            callback,
            callback=None,
        )

        # Create a QM/MM capable dynamics object for the QM molecule only.
        d = qm_mols[0].dynamics(
            timestep="1fs",
            constraint="none",
            qm_engine=engine,
            cutoff_type="pme",
            cutoff="7.5 A",
            platform="cpu",
        )

        return d.current_potential_energy().to("kJ_per_mol")

    # The QM atoms keep their MM charges, so PME adds the interactions of the
    # molecule with its periodic images.
    assert energy(42) - energy(0) == pytest.approx(42)


def test_interpolate_work(ala_mols):
    """
    Make sure that the non-equilibrium work sums the energy changes of the
    lambda updates at fixed positions.
    """

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        return (42, [[0.0] * 3] * len(xyz_qm), [[0.0] * 3] * len(xyz_mm))

    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.create_engine(mols, mols[0], callback, callback=None)

    kwargs = dict(
        timestep="1fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type="pme",
        cutoff="7.5 A",
        platform="cpu",
    )

    d = qm_mols.dynamics(lambda_interpolate=[0, 1], **kwargs)
    d.run("5fs", energy_frequency="1fs", frame_frequency="1fs")
    nrgs = d.energy_trajectory(to_pandas=True)
    qm_mols = d.commit()

    lambdas = list(nrgs["lambda"])
    work = list(nrgs["work"])
    first = qm_mols.num_frames() - len(lambdas)

    assert work[0] == 0.0

    # Each lambda update is made at the positions of the preceding frame.
    for i in range(len(lambdas) - 1):
        frame = qm_mols.trajectory()[first + i].current()
        f = frame.dynamics(**kwargs)
        f.set_lambda(lambdas[i])
        nrg0 = f.current_potential_energy().value()
        f.set_lambda(lambdas[i + 1])
        nrg1 = f.current_potential_energy().value()

        assert work[i + 1] - work[i] == pytest.approx(nrg1 - nrg0, abs=1e-3)


def test_create_engine_perturbable(merged_ethane_methanol):
    """
    Make sure that a QM/MM engine can't be created for a perturbable molecule.
    """

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        return (42, xyz_qm, xyz_mm)

    mols = merged_ethane_methanol.clone()

    with pytest.raises(ValueError, match="perturbable"):
        sr.qm.create_engine(mols, mols[0], callback, callback=None)


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
def test_emle_qm_charge_warning(ala_mols):
    """A warning is raised if the calculator's QM charge doesn't match the MM charges."""
    import warnings

    mols = ala_mols.clone()

    with pytest.warns(UserWarning, match="qm_charge"):
        sr.qm.emle(mols, mols[0], EMLECalculator(device="cpu", qm_charge=1))

    mols = ala_mols.clone()

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sr.qm.emle(mols, mols[0], EMLECalculator(device="cpu"))

    assert not any("qm_charge" in str(w.message) for w in caught)


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
def test_emle_calculator_interpolate(ala_mols):
    """The calculator's own interpolation is rejected in favour of Sire's lambda."""
    mols = ala_mols.clone()

    # Setting 'lambda_interpolate' also needs sander and a topology, so set the flag.
    calculator = EMLECalculator(device="cpu")
    calculator._is_interpolate = True

    with pytest.raises(ValueError, match="lambda_interpolate"):
        sr.qm.emle(mols, mols[0], calculator)


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
def test_emle_perturbable(merged_ethane_methanol):
    """
    Make sure that an EMLE engine can't be created for a perturbable molecule.
    """

    mols = merged_ethane_methanol.clone()

    with pytest.raises(ValueError, match="perturbable"):
        sr.qm.emle(mols, mols[0], EMLECalculator(device="cpu"))


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
def test_emle_mechanical_requires_end_states(ala_mols):
    """
    Make sure that mechanical embedding with an EMLE engine requires
    interpolation between end states.
    """

    mols = ala_mols.clone()

    with pytest.raises(ValueError, match="end_states"):
        sr.qm.emle(
            mols, mols[0], EMLECalculator(device="cpu"), mechanical_embedding=True
        )


def test_qm_force_cleared_outside_cutoff(ala_mols):
    """
    Make sure that an MM atom leaving the QM cutoff doesn't keep its previous
    QM/MM force.
    """

    import openmm

    # Zero energy, with a unit x-force on every MM atom within the cutoff.
    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        forces_mm = np.zeros((len(xyz_mm), 3))
        forces_mm[:, 0] = 1.0
        return (0.0, np.zeros((len(xyz_qm), 3)).tolist(), forces_mm.tolist())

    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0],
        callback,
        callback=None,
        cutoff="12 A",
        switch_width=0,
    )

    d = qm_mols.dynamics(
        timestep="1fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type="pme",
        cutoff="7.5 A",
        platform="reference",
    )

    context = d.context()

    group = next(
        f.getForceGroup()
        for f in context.getSystem().getForces()
        if f.getName() == "QMForce"
    )

    nm = openmm.unit.nanometer
    kj = openmm.unit.kilojoule_per_mole

    # The oxygen of the first water.
    idx = mols[0].num_atoms()
    water = [idx + i for i in range(mols[1].num_atoms())]

    inside = context.getState(getPositions=True).getPositions(asNumpy=True)
    inside = inside.value_in_unit(nm)
    outside = inside.copy()
    outside[water, 1] += 1.0

    def force_x(pos):
        context.setPositions(pos * nm)
        state = context.getState(getForces=True, groups={group})
        return state.getForces(asNumpy=True).value_in_unit(kj / nm)[idx, 0]

    assert force_x(outside) == 0.0
    assert force_x(inside) != 0.0
    assert force_x(outside) == 0.0


_COULOMB = 1389.3545764438198  # kJ/mol Angstrom / e^2


def _zero_callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
    return (
        0.0,
        np.zeros((len(xyz_qm), 3)).tolist(),
        np.zeros((len(xyz_mm), 3)).tolist(),
    )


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


def _coulomb_kernel(r, reaction_field):
    """The pair potential g(r) of the MM force, without q_i q_j K, and -g'(r) / r."""
    g, h = 1.0 / r, 1.0 / r**3
    if reaction_field is not None:
        k, c, rc = reaction_field
        inside = r < rc
        g = np.where(inside, g + k * r**2 - c, 0.0)
        h = np.where(inside, h - 2.0 * k, 0.0)
    return g, h


def _coulomb_callback(qm_charge, reaction_field=None):
    """
    A callback for QM charges, uniform or one per QM atom, interacting with the
    MM charges, which returns dE/dq so that Sire applies the switching function
    forces. 'reaction_field' is a list holding the reaction field of the MM
    force, or None, so that it can be set once the force exists.
    """

    coulomb = _COULOMB

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        xyz_qm = np.array(xyz_qm)
        forces_qm = np.zeros_like(xyz_qm)
        if len(xyz_mm) == 0:
            return 0.0, forces_qm.tolist(), [], []

        q_qm = np.broadcast_to(np.asarray(qm_charge, dtype=float), (len(xyz_qm),))
        xyz_mm = np.array(xyz_mm)
        q = np.array(charges_mm)
        delta = xyz_mm[:, None, :] - xyz_qm[None, :, :]
        r = np.linalg.norm(delta, axis=2)
        g, h = _coulomb_kernel(r, None if reaction_field is None else reaction_field[0])
        phi = (coulomb * q_qm * g).sum(axis=1)
        grad = -coulomb * q_qm[None, :, None] * delta * h[..., None]

        energy = (q * phi).sum()
        forces_mm = -q[:, None] * grad.sum(axis=1)
        forces_qm = (q[:, None, None] * grad).sum(axis=0)

        # Convert the forces from kJ/mol/A to kJ/mol/nm.
        return (
            energy,
            (10 * forces_qm).tolist(),
            (10 * forces_mm).tolist(),
            phi.tolist(),
        )

    return callback


def _shell_water(mols, qm_atoms, inner, outer):
    """Return the index of the water whose centroid is nearest the middle of a shell."""
    box = np.array([x.value() for x in mols.space().dimensions()])
    qm = sr.io.get_coords_array(qm_atoms)

    best, water = None, None
    for i in range(1, mols.num_molecules()):
        delta = qm - sr.io.get_coords_array(mols[i]).mean(axis=0)
        r = np.linalg.norm(delta - box * np.round(delta / box), axis=1).min()
        if inner < r < outer:
            score = abs(r - 0.5 * (inner + outer))
            if best is None or score < best:
                best, water = score, i

    assert water is not None
    return water


def test_qm_switching_forces(ala_mols):
    """
    Make sure that the switching function forces on a water in the switching
    region, and on the QM atoms, are the negative gradient of the QM energy.
    """

    import openmm

    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols, mols[0], _coulomb_callback(-0.1), cutoff="7.5 A", switch_width=0.2
    )

    d = qm_mols.dynamics(
        timestep="1fs", constraint="none", qm_engine=engine, platform="reference"
    )
    context = d.context()

    group = next(
        f.getForceGroup()
        for f in context.getSystem().getForces()
        if f.getName() == "QMForce"
    )

    nm = openmm.unit.nanometer
    kj = openmm.unit.kilojoule_per_mole

    state = context.getState(getPositions=True, getForces=True, groups={group})
    positions = state.getPositions(asNumpy=True).value_in_unit(nm)
    forces = state.getForces(asNumpy=True).value_in_unit(kj / nm)

    def energy(pos):
        context.setPositions(pos * nm)
        state = context.getState(getEnergy=True, groups={group})
        return state.getPotentialEnergy().value_in_unit(kj)

    # A water whose centroid is in the switching region, 6.0 to 7.5 A.
    water = _shell_water(mols, mols[0], 6.2, 7.3)
    start = sum(mols[i].num_atoms() for i in range(water))
    indices = list(range(start, start + mols[water].num_atoms()))
    indices += list(range(mols[0].num_atoms()))

    delta = 1e-5
    for idx in indices:
        fd_force = np.zeros(3)
        for k in range(3):
            pos = positions.copy()
            pos[idx, k] += delta
            e_plus = energy(pos)
            pos[idx, k] -= 2 * delta
            e_minus = energy(pos)
            fd_force[k] = -(e_plus - e_minus) / (2 * delta)

        assert np.allclose(forces[idx], fd_force, rtol=1e-4, atol=1e-2)


def _energy_and_forces(d):
    import openmm

    state = d.context().getState(getEnergy=True, getForces=True)
    return (
        state.getPotentialEnergy().value_in_unit(openmm.unit.kilojoule_per_mole),
        state.getForces(asNumpy=True).value_in_unit(
            openmm.unit.kilojoule_per_mole / openmm.unit.nanometer
        ),
    )


@pytest.mark.parametrize("cutoff_type", ["pme", "rf"])
@pytest.mark.parametrize("switch_width", [0.0, 0.2])
def test_qm_subtracts_coulomb(ala_mols, switch_width, cutoff_type):
    """
    An embedding equal to the electrostatic energy of the MM charges of the QM
    atoms with the switched MM charges, as calculated by the MM force, replaces
    exactly the interactions that are subtracted, so the energy and forces
    match mechanical embedding.
    """

    mols = ala_mols.clone()
    qm_charges = [atom.charge().value() for atom in mols[0].atoms()]
    reaction_field = [None]

    results = []
    for callback, mechanical in (
        (_coulomb_callback(qm_charges, reaction_field), False),
        (_zero_callback, True),
    ):
        qm_mols, engine = sr.qm.create_engine(
            mols,
            mols[0],
            callback,
            cutoff="7.5 A",
            switch_width=switch_width,
            mechanical_embedding=mechanical,
        )
        d = qm_mols.dynamics(
            timestep="1fs",
            constraint="none",
            qm_engine=engine,
            cutoff_type=cutoff_type,
            cutoff="9 A",
            platform="reference",
        )
        reaction_field[0] = _reaction_field(d)
        assert (reaction_field[0] is None) == (cutoff_type == "pme")
        results.append(_energy_and_forces(d))

    (nrg, forces), (nrg_mech, forces_mech) = results

    assert nrg == pytest.approx(nrg_mech, abs=1e-4)
    assert np.allclose(forces, forces_mech, atol=1e-4)


def test_qm_reaction_field_serialization(ala_mols):
    """The reaction field of the QM force is kept when the system is serialised."""
    import openmm

    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols, mols[0], _zero_callback, cutoff="7.5 A", switch_width=0.2
    )
    d = qm_mols.dynamics(
        timestep="1fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type="rf",
        cutoff="9 A",
        platform="reference",
    )
    context = d.context()
    state = context.getState(getEnergy=True, getPositions=True)

    system = openmm.XmlSerializer.deserialize(
        openmm.XmlSerializer.serialize(context.getSystem())
    )
    copy = openmm.Context(
        system,
        openmm.VerletIntegrator(0.001),
        openmm.Platform.getPlatformByName("Reference"),
    )
    copy.setPeriodicBoxVectors(*state.getPeriodicBoxVectors())
    copy.setPositions(state.getPositions())

    kj = openmm.unit.kilojoule_per_mole
    assert copy.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        kj
    ) == pytest.approx(state.getPotentialEnergy().value_in_unit(kj), abs=1e-4)


def test_qm_serialization_exit():
    """Python exits cleanly after a QM force has been serialised."""
    import subprocess
    import sys

    script = """
import numpy as np
import openmm
import sire as sr

def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
    return 0.0, np.zeros((len(xyz_qm), 3)).tolist(), np.zeros((len(xyz_mm), 3)).tolist()

mols = sr.load_test_files("ala.top", "ala.crd")
qm_mols, engine = sr.qm.create_engine(mols, mols[0], callback, cutoff="7.5 A")
d = qm_mols.dynamics(qm_engine=engine, constraint="none", platform="reference")
for _ in range(2):
    openmm.XmlSerializer.deserialize(openmm.XmlSerializer.serialize(d.context().getSystem()))
"""

    result = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=600
    )
    assert result.returncode == 0, result.stderr


def test_qm_h_bond_constraints(ala_mols):
    """Bonds between QM atoms keep their constraints, since they aren't broken."""
    mols = ala_mols.clone()

    def constrained(mols, **kwargs):
        d = mols.dynamics(
            timestep="1fs", constraint="h-bonds", platform="reference", **kwargs
        )
        return {
            tuple(sorted((c[0][0].index().value(), c[0][1].index().value())))
            for c in d.get_constraints()
            if c[0][0].molecule().number() == mols[0].number()
        }

    expected = constrained(mols)
    assert len(expected) > 0

    qm_mols, engine = sr.qm.create_engine(mols, mols[0], _zero_callback)

    assert constrained(qm_mols, qm_engine=engine) == expected


def _min_image(delta, cell):
    return delta - np.round(delta @ np.linalg.inv(cell)) @ cell


@pytest.mark.parametrize("cutoff_type", ["pme", "rf"])
def test_qm_coulomb_link_atoms(ala_mols, cutoff_type):
    """
    With link atoms, the subtracted Coulomb energy uses the unswitched MM
    charges of the MM atoms bonded to the QM region and to them, and the QM-MM
    pairs are excluded or scaled, and the reaction field is applied, as in the
    MM force.
    """

    import openmm

    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols, mols[0]["residx 1"], _zero_callback, cutoff="7.5 A", switch_width=0.2
    )

    d = qm_mols.dynamics(
        timestep="1fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type=cutoff_type,
        cutoff="9 A",
        platform="reference",
    )
    context = d.context()

    group = next(
        f.getForceGroup()
        for f in context.getSystem().getForces()
        if f.getName() == "QMForce"
    )
    state = context.getState(getEnergy=True, getPositions=True, groups={group})
    nrg = state.getPotentialEnergy().value_in_unit(openmm.unit.kilojoule_per_mole)
    xyz = state.getPositions(asNumpy=True).value_in_unit(openmm.unit.angstrom)
    cell = np.asarray(
        state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(openmm.unit.angstrom)
    )

    from sire.base import create_map
    from sire.qm._utils import _create_qm_mol_to_atoms, _get_link_atoms

    qm = list(engine.get_atoms())
    mm1_to_qm, mm1_to_mm2, scale_factors, _ = _get_link_atoms(
        ala_mols,
        _create_qm_mol_to_atoms(ala_mols[0]["residx 1"].atoms()),
        create_map({}),
    )
    charges = np.array(engine.get_charges())

    xyz_qm = xyz[qm[0]] + _min_image(xyz[qm] - xyz[qm[0]], cell)
    links = []
    for mm1 in sorted(mm1_to_qm):
        qm1 = xyz_qm[qm.index(mm1_to_qm[mm1])]
        links.append(qm1 + scale_factors[mm1] * _min_image(xyz[mm1] - qm1, cell))
    xyz_cutoff = np.vstack([xyz_qm, links])
    centre = xyz_cutoff.mean(axis=0)

    mm = [i for i in range(len(xyz)) if i not in qm]
    xyz_mm = centre + _min_image(xyz[mm] - centre, cell)

    r_min = np.linalg.norm(xyz_mm[:, None] - xyz_cutoff[None], axis=2).min(axis=1)
    x = np.clip((r_min - 6.0) / 1.5, 0.0, 1.0)
    switch = 1.0 - x**3 * (6.0 * x**2 - 15.0 * x + 10.0)
    unswitched = set(mm1_to_mm2) | {j for mm2 in mm1_to_mm2.values() for j in mm2}
    for k, i in enumerate(mm):
        if i in unswitched:
            switch[k] = 1.0

    intrascale = ala_mols[0].property("intrascale")
    num_mol = ala_mols[0].num_atoms()
    scales = np.ones((len(qm), len(mm)))
    for a, i in enumerate(qm):
        for b, j in enumerate(mm):
            if j < num_mol:
                scales[a, b] = intrascale.get(
                    sr.legacy.Mol.AtomIdx(i), sr.legacy.Mol.AtomIdx(j)
                ).coulomb()

    # Some pairs are excluded or scaled.
    assert (scales < 1.0).any()

    # Exceptions are plain Coulomb, and other pairs use the reaction field.
    r = np.linalg.norm(xyz_qm[:, None] - xyz_mm[None], axis=2)
    reaction_field = _reaction_field(d)
    assert (reaction_field is None) == (cutoff_type == "pme")
    g = np.where(scales != 1.0, scales / r, _coulomb_kernel(r, reaction_field)[0])
    coulomb = _COULOMB * (g * charges[qm][:, None] * (switch * charges[mm])[None]).sum()

    assert nrg == pytest.approx(-coulomb, abs=1e-3)


def test_engine_get_link_atoms(ala_mols):
    """The engine's link atom information can be returned to Python."""
    from sire.base import create_map
    from sire.qm._utils import _create_qm_mol_to_atoms, _get_link_atoms

    mols = ala_mols.clone()
    qm_atoms = mols[0]["residx 1"].atoms()

    mm1_to_qm, mm1_to_mm2, scale_factors, _ = _get_link_atoms(
        mols, _create_qm_mol_to_atoms(qm_atoms), create_map({})
    )
    _, engine = sr.qm.create_engine(mols, qm_atoms, _zero_callback)

    engine_mm1_to_qm, engine_mm1_to_mm2, engine_scale_factors = engine.get_link_atoms()

    assert len(mm1_to_qm) > 0
    assert dict(engine_mm1_to_qm) == dict(mm1_to_qm)
    assert {k: list(v) for k, v in engine_mm1_to_mm2.items()} == {
        k: list(v) for k, v in mm1_to_mm2.items()
    }
    assert dict(engine_scale_factors) == pytest.approx(dict(scale_factors))


def _check_link_atom_forces(qm_mols, engine, atol, indices=None):
    """
    Compare the forces on the atoms around the link atoms of the alanine
    dipeptide to central finite differences of the total energy.
    """

    import openmm

    d = qm_mols[0].dynamics(
        timestep="1fs",
        constraint="none",
        qm_engine=engine,
        cutoff_type="pme",
        cutoff="7.5 A",
        platform="reference",
    )

    context = d.context()

    nm = openmm.unit.nanometer
    kj = openmm.unit.kilojoule_per_mole

    state = context.getState(getPositions=True, getForces=True)
    positions = state.getPositions(asNumpy=True).value_in_unit(nm)
    forces = state.getForces(asNumpy=True).value_in_unit(kj / nm)

    def energy(pos):
        context.setPositions(pos * nm)
        return context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kj)

    # By default, check the residue 1 link atoms: MM1 atoms 4 and 16 are bonded
    # to QM1 atoms 6 and 14, with MM2 atoms 1, 5 and 17, 18. Atom 10 is a QM control.
    if indices is None:
        indices = [1, 4, 5, 6, 10, 14, 16, 17, 18]

    delta = 1e-4
    for idx in indices:
        fd_force = np.zeros(3)
        for k in range(3):
            pos = positions.copy()
            pos[idx, k] += delta
            e_plus = energy(pos)
            pos[idx, k] -= 2 * delta
            e_minus = energy(pos)
            fd_force[k] = -(e_plus - e_minus) / (2 * delta)

        assert np.allclose(forces[idx], fd_force, atol=atol)


@pytest.mark.parametrize(
    "selection, indices",
    [
        ("residx 1", None),
        # QM1 atom 8 is bonded to MM1 atoms 6 and 10, with MM2 atoms 4, 7 and
        # 11, 12, 13. Atom 14 is a QM control.
        ("atomidx 8,9 or atomidx 14:22", [4, 6, 7, 8, 10, 11, 12, 13, 14]),
    ],
)
@pytest.mark.parametrize("mechanical_embedding", [False, True])
def test_link_atom_forces(ala_mols, selection, indices, mechanical_embedding):
    """
    Make sure that the forces on the QM1, MM1 and MM2 atoms around each link
    atom are the negative gradient of the QM energy.
    """

    # Energy coefficients (kJ/mol/A) for the two link atoms, which are the
    # final rows of xyz_qm.
    link_coeffs = np.array([[50.0, -30.0, 20.0], [-40.0, 25.0, 60.0]])

    # Energy coefficients (kJ/mol/A) for each pair of virtual point charges,
    # which are the final rows of xyz_mm.
    virtual_coeffs = np.array([[10.0, -5.0, 8.0], [-7.0, 12.0, 3.0]])

    # The number of QM rows passed to the callback.
    num_rows = []

    # A callback returning an energy that is linear in the QM and virtual
    # point charge positions.
    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        num_rows.append(len(xyz_qm))
        num_qm = len(xyz_qm) - len(link_coeffs)
        coeffs_qm = np.vstack(
            [0.1 * np.outer(np.arange(1, num_qm + 1), [1.0, 2.0, 3.0]), link_coeffs]
        )
        num_pairs = (len(xyz_mm) - len(idx_mm)) // 2
        coeffs_mm = np.vstack(
            [np.zeros((len(idx_mm), 3)), np.tile(virtual_coeffs, (num_pairs, 1))]
        )
        energy = float(
            np.sum(coeffs_qm * np.array(xyz_qm))
            + np.sum(coeffs_mm * np.array(xyz_mm).reshape(-1, 3))
        )
        return (energy, (-10.0 * coeffs_qm).tolist(), (-10.0 * coeffs_mm).tolist())

    # Create a local copy of the test system.
    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0][selection],
        callback,
        mechanical_embedding=mechanical_embedding,
    )

    _check_link_atom_forces(qm_mols, engine, atol=0.1, indices=indices)

    # Make sure that both link atoms were added to the QM region.
    assert num_rows[-1] == mols[0][selection].num_atoms() + 2


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
def test_link_atom_forces_torch(ala_mols, tmp_path, monkeypatch):
    """
    Make sure that the forces on the QM1, MM1 and MM2 atoms around each link
    atom are the negative gradient of the energy of a TorchScript QM model.
    """

    import torch

    # The engine saves the TorchScript module to the working directory.
    monkeypatch.chdir(tmp_path)

    # A model returning an energy (Hartree) that is linear in the QM and MM
    # positions, with distinct coefficients for the two link atoms, which
    # are the final rows of xyz_qm.
    class LinearModel(torch.nn.Module):
        _is_emle = True

        def forward(
            self,
            atomic_numbers: torch.Tensor,
            charges_mm: torch.Tensor,
            xyz_qm: torch.Tensor,
            xyz_mm: torch.Tensor,
            cell: torch.Tensor,
        ) -> torch.Tensor:
            assert xyz_qm.shape[0] == 12
            coeffs = 1e-4 * torch.outer(
                torch.arange(1, 13, dtype=torch.float64),
                torch.tensor([1.0, 2.0, 3.0], dtype=torch.float64),
            )
            coeffs[10] = torch.tensor([5e-3, -3e-3, 2e-3], dtype=torch.float64)
            coeffs[11] = torch.tensor([-4e-3, 2.5e-3, 6e-3], dtype=torch.float64)
            mm_coeffs = torch.tensor([1e-3, -5e-4, 8e-4], dtype=torch.float64)
            return (coeffs * xyz_qm.double()).sum() + (
                mm_coeffs * xyz_mm.double()
            ).sum()

    # Create a local copy of the test system.
    mols = ala_mols.clone()

    qm_mols, engine = sr.qm.emle(
        mols, mols[0]["residx 1"], LinearModel(), switch_width=0.0
    )

    # The model uses single precision positions, so allow for rounding.
    _check_link_atom_forces(qm_mols, engine, atol=1.0)


@pytest.mark.skipif(not has_emle, reason="emle-engine is not installed")
def test_torch_qm_cell(ala_mols, tmp_path, monkeypatch):
    """
    Make sure that the Torch QM engine passes the cell vectors to the model.
    """

    import torch

    monkeypatch.chdir(tmp_path)

    mols = ala_mols.clone()
    dims = [x.to("angstrom") for x in mols.space().dimensions()]

    class CellModel(torch.nn.Module):
        _is_emle = True

        def __init__(self, cell: torch.Tensor):
            super().__init__()
            self.cell = cell

        def forward(
            self,
            atomic_numbers: torch.Tensor,
            charges_mm: torch.Tensor,
            xyz_qm: torch.Tensor,
            xyz_mm: torch.Tensor,
            cell: torch.Tensor,
        ) -> torch.Tensor:
            if not torch.allclose(cell, self.cell, atol=1e-3):
                raise ValueError("The cell doesn't match the box.")
            return 0.0 * (xyz_qm.sum() + xyz_mm.sum())

    model = CellModel(torch.diag(torch.tensor(dims, dtype=torch.float32)))

    qm_mols, engine = sr.qm.emle(mols, mols[0], model)

    d = qm_mols.dynamics(
        timestep="1fs", constraint="none", qm_engine=engine, platform="cpu"
    )

    d.current_potential_energy()


def test_qmff_was_force_changed(ala_mols):
    """
    Verify that wasForceChanged("qmff") correctly tracks whether the qmff
    lambda value changed between set_lambda calls.
    """

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        return (0.0, xyz_qm, xyz_mm)

    mols = ala_mols.clone()
    qm_mols, engine = sr.qm.create_engine(mols, mols[0], callback, callback=None)

    d = qm_mols.dynamics(
        timestep="1fs", constraint="none", qm_engine=engine, platform="cpu"
    )

    ctx = d._d._omm_mols
    lever = ctx.get_lambda_lever()

    # The context is initialised at lambda=1.0 (QM/MM default). Move to a
    # different lambda so the qmff lambda changes.
    ctx.set_lambda(0.5)
    assert lever.was_force_changed("qmff"), "qmff should be changed when lambda changes"

    # Same lambda again: qmff lambda is unchanged, so not changed.
    ctx.set_lambda(0.5)
    assert not lever.was_force_changed("qmff"), (
        "qmff should not be changed when lambda is repeated"
    )

    # Different lambda: qmff lambda changes again.
    ctx.set_lambda(1.0)
    assert lever.was_force_changed("qmff"), "qmff should be changed when lambda changes"


def test_qmff_embed_lever(ala_mols):
    """
    Verify that the qmff force is changed when only its embedding lever
    changes, and that an equation for all qmff levers applies to both.
    """

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        return (0.0, xyz_qm, xyz_mm)

    mols = ala_mols.clone()
    qm_mols, engine = sr.qm.create_engine(mols, mols[0], callback, callback=None)

    schedule = sr.cas.LambdaSchedule.standard_morph()
    schedule.set_equation(stage="morph", force="qmff", lever="ml", equation=1.0)

    d = qm_mols.dynamics(
        timestep="1fs",
        constraint="none",
        qm_engine=engine,
        platform="cpu",
        schedule=schedule,
    )

    ctx = d._d._omm_mols
    lever = ctx.get_lambda_lever()

    ctx.set_lambda(0.5)
    ctx.set_lambda(0.7)
    assert lever.was_force_changed("qmff")

    schedule = sr.cas.LambdaSchedule.standard_morph()
    schedule.set_equation(stage="morph", force="qmff", equation=1.0)
    d.set_schedule(schedule)

    ctx.set_lambda(0.5)
    ctx.set_lambda(0.7)
    assert not lever.was_force_changed("qmff")


def test_qm_cross_molecule_exceptions(ala_mols):
    """
    Make sure that the MM non-bonded interactions between QM atoms in
    different molecules are scaled from fully on at lambda = 0 to fully
    off at lambda = 1.
    """

    import math
    import openmm

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        return (0.0, xyz_qm, xyz_mm)

    mols = ala_mols.clone()
    qm_mols, engine = sr.qm.create_engine(
        mols, mols["molidx 0 or molidx 1"].atoms(), callback, callback=None
    )

    d = qm_mols.dynamics(
        timestep="1fs", constraint="none", qm_engine=engine, platform="cpu"
    )

    ctx = d._d._omm_mols
    system = ctx.getSystem()

    cljff = [f for f in system.getForces() if isinstance(f, openmm.NonbondedForce)][0]

    num_atoms0 = qm_mols[0].num_atoms()
    num_atoms1 = qm_mols[1].num_atoms()

    cross_pairs = {
        (i, j)
        for i in range(num_atoms0)
        for j in range(num_atoms0, num_atoms0 + num_atoms1)
    }

    def get_exceptions():
        exceptions = {}
        for k in range(cljff.getNumExceptions()):
            i, j, q, sigma, epsilon = cljff.getExceptionParameters(k)
            pair = (min(i, j), max(i, j))
            if pair in cross_pairs:
                exceptions[pair] = (
                    q.value_in_unit(openmm.unit.elementary_charge**2),
                    sigma.value_in_unit(openmm.unit.nanometer),
                    epsilon.value_in_unit(openmm.unit.kilojoule_per_mole),
                )
        return exceptions

    # The context is initialised at lambda = 1, so the pairs are switched off.
    exceptions = get_exceptions()
    assert set(exceptions.keys()) == cross_pairs
    for q, sigma, epsilon in exceptions.values():
        assert q == pytest.approx(0.0)
        assert epsilon == pytest.approx(0.0, abs=1e-8)

    # At lambda = 0 the pairs should have the full MM interaction.
    ctx.set_lambda(0.0)
    exceptions = get_exceptions()
    for (i, j), (q, sigma, epsilon) in exceptions.items():
        q0, sig0, eps0 = cljff.getParticleParameters(i)
        q1, sig1, eps1 = cljff.getParticleParameters(j)
        q0 = q0.value_in_unit(openmm.unit.elementary_charge)
        q1 = q1.value_in_unit(openmm.unit.elementary_charge)
        eps0 = eps0.value_in_unit(openmm.unit.kilojoule_per_mole)
        eps1 = eps1.value_in_unit(openmm.unit.kilojoule_per_mole)
        assert q == pytest.approx(q0 * q1)
        assert epsilon == pytest.approx(math.sqrt(eps0 * eps1), abs=1e-8)


def test_property_bases(ala_mols):
    """
    Make sure that the SireOpenMM property classes are exposed as
    SireBase::Property, so that they can be stored and retrieved as properties.
    """

    from sire.legacy.Base import Properties, Property
    from sire.legacy.Convert._SireOpenMM import NullQMEngine, PyQMEngine, QMEngine

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        return (0.0, xyz_qm, xyz_mm)

    mols = ala_mols.clone()
    qm_mols, engine = sr.qm.create_engine(mols, mols[0], callback, callback=None)

    props = Properties()

    for name, obj, cls in [
        ("null", NullQMEngine(), NullQMEngine),
        ("py", engine, PyQMEngine),
    ]:
        assert isinstance(obj, QMEngine)
        assert isinstance(obj, Property)
        props.set_property(name, obj)
        assert isinstance(props.property(name), cls)

    d = qm_mols.dynamics(
        timestep="1fs", constraint="none", qm_engine=engine, platform="cpu"
    )

    lever = d._d._omm_mols.get_lambda_lever()
    assert isinstance(lever, Property)


def test_qm_ignores_restraint_anchors(ala_mols):
    """
    Make sure that position restraint anchor particles, which follow the atoms
    in the OpenMM system, aren't treated as MM atoms in the QM/MM embedding.
    """

    num_mm = {}

    def make_callback(key):
        def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
            num_mm[key] = len(charges_mm)
            return (
                0.0,
                [[0.0, 0.0, 0.0] for _ in xyz_qm],
                [[0.0, 0.0, 0.0] for _ in xyz_mm],
            )

        return callback

    for key in ("free", "restrained"):
        mols = ala_mols.clone()

        qm_mols, engine = sr.qm.create_engine(
            mols, mols[0], make_callback(key), callback=None, cutoff="7.5 A"
        )

        # The anchors sit on the QM atoms, so would be within the cutoff.
        restraints = (
            sr.restraints.positional(qm_mols, atoms=qm_mols[0]["element C"])
            if key == "restrained"
            else None
        )

        d = qm_mols.dynamics(
            timestep="1fs",
            constraint="none",
            qm_engine=engine,
            cutoff_type="pme",
            cutoff="7.5 A",
            platform="cpu",
            restraints=restraints,
        )

        d.current_potential_energy()

    assert num_mm["restrained"] == num_mm["free"]


@pytest.mark.parametrize("periodic", [True, False])
def test_qm_callback_cell(ala_mols, periodic):
    """
    Make sure that the callback gets the box vectors for periodic systems, and
    no cell for non-periodic systems, which aren't re-imaged.
    """

    cells = []

    def callback(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell=None, idx_mm=None):
        cells.append(cell)
        return (
            0.0,
            [[0.0, 0.0, 0.0] for _ in xyz_qm],
            [[0.0, 0.0, 0.0] for _ in xyz_mm],
        )

    mols = ala_mols.clone()

    if not periodic:
        mols.set_property("space", sr.vol.Cartesian())

    qm_mols, engine = sr.qm.create_engine(mols, mols[0], callback, callback=None)

    d = qm_mols.dynamics(
        timestep="1fs", constraint="none", qm_engine=engine, platform="cpu"
    )
    d.current_potential_energy()

    assert len(cells) > 0

    if periodic:
        dims = [x.to("angstrom") for x in mols.space().dimensions()]
        assert np.allclose(np.diag(cells[-1]), dims, atol=1e-3)
    else:
        assert cells[-1] is None
