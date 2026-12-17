from math import isclose

import pytest

import sire as sr


@pytest.fixture(scope="module")
def toluene_methane():
    """
    Load the toluene methane perturbable system.
    """
    return sr.load_test_files("toluene_methane.s3")


def test_rest2_selection_multiple_molecules(ala_mols):
    """
    Test that a REST2 selection spanning multiple molecules is applied to the
    atoms in each of the selected molecules.
    """

    mols = ala_mols

    # The REST2 region is the union of the first two molecules.
    num_rest2_atoms = mols[0].num_atoms() + mols[1].num_atoms()

    # Create a dynamics object, selecting the first two molecules.
    d = mols.dynamics(platform="Reference", rest2_selection="molidx 0 or molidx 1")

    # Find the NonbondedForce.
    for force in d.context().getSystem().getForces():
        if force.getName() == "NonbondedForce":
            break

    # Store the initial parameters.
    nonbonded_params_initial = [
        force.getParticleParameters(i) for i in range(force.getNumParticles())
    ]

    # Update the REST2 scaling factor.
    d.set_lambda(0.0, rest2_scale=2.0)

    # Find the NonbondedForce.
    for force in d.context().getSystem().getForces():
        if force.getName() == "NonbondedForce":
            break

    # Store the scaling factor.
    scale = 0.5

    # Only the atoms in the two selected molecules should be scaled.
    for i in range(force.getNumParticles()):
        charge, _, epsilon = nonbonded_params_initial[i]
        charge_modified, _, epsilon_modified = force.getParticleParameters(i)
        if i < num_rest2_atoms:
            assert isclose(charge_modified._value, charge._value * scale**0.5)
            assert isclose(epsilon_modified._value, epsilon._value * scale)
        else:
            assert isclose(charge_modified._value, charge._value)
            assert isclose(epsilon_modified._value, epsilon._value)


def test_rest2_initial_scale(ala_mols):
    """
    Test that a REST2 scale passed at construction is applied to
    non-perturbable atoms, matching a scale set after construction.
    """

    mols = ala_mols

    d_initial = mols.dynamics(
        platform="Reference", rest2_selection="molidx 0", rest2_scale=2.0
    )

    d_updated = mols.dynamics(platform="Reference", rest2_selection="molidx 0")
    d_updated.set_lambda(0.0, rest2_scale=2.0)

    def get_params(d):
        nonbonded = []
        torsions = []
        for force in d.context().getSystem().getForces():
            if force.getName() == "NonbondedForce":
                for i in range(force.getNumParticles()):
                    q, _, eps = force.getParticleParameters(i)
                    nonbonded.extend([q._value, eps._value])
                for i in range(force.getNumExceptions()):
                    _, _, q, _, eps = force.getExceptionParameters(i)
                    nonbonded.extend([q._value, eps._value])
            elif force.getName() == "PeriodicTorsionForce":
                for i in range(force.getNumTorsions()):
                    torsions.append(force.getTorsionParameters(i)[-1]._value)
        return nonbonded, torsions

    nonbonded_initial, torsions_initial = get_params(d_initial)
    nonbonded_updated, torsions_updated = get_params(d_updated)

    assert nonbonded_initial == pytest.approx(nonbonded_updated)
    assert torsions_initial == pytest.approx(torsions_updated)

    assert d_initial.current_potential_energy().value() == pytest.approx(
        d_updated.current_potential_energy().value()
    )


@pytest.mark.parametrize(
    ["rest2_selection", "pert_atoms", "extra_mols"],
    [
        # No selection, so the region is the entire perturbable molecule.
        (None, None, []),
        # A whole non-perturbable molecule, which is added to the entire
        # perturbable molecule.
        ("molidx 1", None, [1]),
        # Part of the perturbable molecule, which narrows the region to those
        # atoms alone.
        ("molidx 0 and atomidx 0,1", [0, 1], []),
        # Part of the perturbable molecule plus a whole non-perturbable
        # molecule, which are combined.
        ("(molidx 0 and atomidx 0,1) or molidx 1", [0, 1], [1]),
    ],
)
def test_rest2_selection_semantics(
    merged_ethane_methanol, rest2_selection, pert_atoms, extra_mols
):
    """
    Test that a REST2 selection adds to the default region of the whole
    perturbable molecule, and that selecting atoms within the perturbable
    molecule narrows the region to those atoms.
    """

    mols = sr.morph.link_to_reference(merged_ethane_methanol)

    # Work out the system index of the first atom of each molecule.
    offsets = []
    offset = 0
    for mol in mols:
        offsets.append(offset)
        offset += mol.num_atoms()

    # Work out the system indices of the atoms in the REST2 region. The
    # perturbable molecule is molecule zero.
    if pert_atoms is None:
        pert_atoms = range(mols[0].num_atoms())
    rest2_atoms = {offsets[0] + i for i in pert_atoms}
    for i in extra_mols:
        rest2_atoms.update(range(offsets[i], offsets[i] + mols[i].num_atoms()))

    # Create a dynamics object.
    d = mols.dynamics(platform="Reference", rest2_selection=rest2_selection)

    # Find the NonbondedForce.
    for force in d.context().getSystem().getForces():
        if force.getName() == "NonbondedForce":
            break

    # Store the unscaled parameters at the same lambda value, so that the
    # comparison isolates the REST2 scaling from the lambda lever.
    d.set_lambda(0.0, rest2_scale=1.0)
    nonbonded_params_initial = [
        force.getParticleParameters(i) for i in range(force.getNumParticles())
    ]

    # Update the REST2 scaling factor.
    d.set_lambda(0.0, rest2_scale=2.0)

    # Store the scaling factor.
    scale = 0.5

    # Only the atoms in the REST2 region should be scaled.
    for i in range(force.getNumParticles()):
        charge, _, epsilon = nonbonded_params_initial[i]
        charge_modified, _, epsilon_modified = force.getParticleParameters(i)
        if i in rest2_atoms:
            assert isclose(charge_modified._value, charge._value * scale**0.5)
            if epsilon._value > 1e-6:
                assert isclose(epsilon_modified._value, epsilon._value * scale)
        else:
            assert isclose(charge_modified._value, charge._value)
            assert isclose(epsilon_modified._value, epsilon._value)


@pytest.mark.parametrize(
    ["mols", "rest2_selection", "excluded_atoms"],
    [
        ("toluene_methane", None, []),
        ("toluene_methane", "not atomidx 0,1,2,3", [0, 1, 2, 3]),
        ("ala_mols", "molidx 0", []),
    ],
)
def test_rest2(mols, rest2_selection, excluded_atoms, request):
    """
    Test that REST2 modifications are correctly applied to the system.
    """

    # Load the test perturbation.
    mol = request.getfixturevalue(mols)[0]

    # Link to the reference state.
    try:
        mol = sr.morph.link_to_reference(mol)
        is_perturbable = True
    except:
        is_perturbable = False
        pass

    # Work out the number of dihedrals in the system.
    num_dihedrals = len(mol.dihedrals())

    # Create a dynamics object.
    d = mol.dynamics(platform="Reference", rest2_selection=rest2_selection)

    # Extract the OpenMM system.
    omm_system = d.context().getSystem()

    # Find the PeriodicTorsionForce.
    for force in omm_system.getForces():
        if force.getName() == "PeriodicTorsionForce":
            break

    # Store the initial parameters.
    torsion_params_initial = []
    excluded_torsion_indices = []
    for x in range(num_dihedrals):
        i, j, k, l, periodicity, phase, force_constant = force.getTorsionParameters(x)
        torsion_params_initial.append(force_constant)
        # This torsion is not in the REST2 region and should be excluded.
        if (
            i in excluded_atoms
            or j in excluded_atoms
            or k in excluded_atoms
            or l in excluded_atoms
        ):
            excluded_torsion_indices.append(x)

    # Find the NonbondedForce.
    for force in omm_system.getForces():
        if force.getName() == "NonbondedForce":
            break

    # Store the initial parameters.
    nonbonded_params_initial = []
    excluded_nonbonded_indices = []
    for i in range(force.getNumParticles()):
        charge, sigma, epsilon = force.getParticleParameters(i)
        nonbonded_params_initial.append((charge, epsilon))
        if i in excluded_atoms:
            excluded_nonbonded_indices.append(i)
    exception_params_initial = []
    excluded_exceptions = []
    exception_atoms = []
    for i in range(force.getNumExceptions()):
        x, y, chargeProd, sigma, epsilon = force.getExceptionParameters(i)
        exception_params_initial.append((chargeProd, epsilon))
        exception_atoms.append((x, y))
        if x in excluded_atoms or y in excluded_atoms:
            excluded_exceptions.append(i)

    # Intramolecular ghost/ghost pairs keep the per-particle REST2 scaling.
    ghost_pairs = set()
    for f in omm_system.getForces():
        if f.getName() == "GhostGhostBondForce":
            for i in range(f.getNumBonds()):
                x, y, _ = f.getBondParameters(i)
                ghost_pairs.add((x, y))

    # Handle custom forces for pertubable molecules.
    if is_perturbable:
        # Find the ghost/ghost nonbonded interaction.
        for force in omm_system.getForces():
            if force.getName() == "GhostGhostNonbondedForce":
                break

        # Store the initial parameters.
        ghost_ghost_params_initial = []
        excluded_ghost_ghost_indices = []
        for i in range(force.getNumParticles()):
            charge, half_sigma, two_sqrt_epsilon, alpha, kappa = (
                force.getParticleParameters(i)
            )
            ghost_ghost_params_initial.append((charge, two_sqrt_epsilon))
            if i in excluded_atoms:
                excluded_ghost_ghost_indices.append(i)

        # Find the ghost/non-ghost nonbonded interaction.
        for force in omm_system.getForces():
            if force.getName() == "GhostNonGhostNonbondedForce":
                break

        # Store the initial parameters.
        ghost_non_ghost_params_initial = []
        excluded_ghost_non_ghost_indices = []
        for i in range(force.getNumParticles()):
            charge, half_sigma, two_sqrt_epsilon, alpha, kappa = (
                force.getParticleParameters(i)
            )
            ghost_non_ghost_params_initial.append((charge, two_sqrt_epsilon))
            if i in excluded_atoms:
                excluded_ghost_non_ghost_indices.append(i)

    # Update the REST2 scaling factor.
    d.set_lambda(0.0, rest2_scale=2.0)

    # Extract the OpenMM system.
    omm_system = d.context().getSystem()

    # Find the PeriodicTorsionForce.
    for force in omm_system.getForces():
        if force.getName() == "PeriodicTorsionForce":
            break

    # Store the modified parameters.
    torsion_params_modified = []
    for i in range(force.getNumTorsions()):
        torsion_params_modified.append(force.getTorsionParameters(i)[-1])

    # Find the NonbondedForce.
    for force in omm_system.getForces():
        if force.getName() == "NonbondedForce":
            break

    # Store the modified parameters.
    nonbonded_params_modified = []
    for i in range(force.getNumParticles()):
        charge, sigma, epsilon = force.getParticleParameters(i)
        nonbonded_params_modified.append((charge, epsilon))
    exception_params_modified = []
    for i in range(force.getNumExceptions()):
        exception_params_modified.append(force.getExceptionParameters(i)[-3::2])

    # Find the ghost/ghost nonbonded interaction.
    for force in omm_system.getForces():
        if force.getName() == "GhostGhostNonbondedForce":
            break

    # Handle custom forces for pertubable molecules.
    if is_perturbable:
        # Store the modified parameters.
        ghost_ghost_params_modified = []
        for i in range(force.getNumParticles()):
            charge, half_sigma, two_sqrt_epsilon, alpha, kappa = (
                force.getParticleParameters(i)
            )
            ghost_ghost_params_modified.append((charge, two_sqrt_epsilon))

        # Find the ghost/non-ghost nonbonded interaction.
        for force in omm_system.getForces():
            if force.getName() == "GhostNonGhostNonbondedForce":
                break

        # Store the modified parameters.
        ghost_non_ghost_params_modified = []
        for i in range(force.getNumParticles()):
            charge, half_sigma, two_sqrt_epsilon, alpha, kappa = (
                force.getParticleParameters(i)
            )
            ghost_non_ghost_params_modified.append((charge, two_sqrt_epsilon))

    # Store the scaling factor.
    scale = 0.5

    # All dihedral force constants should be halved.
    for i in range(num_dihedrals):
        if i in excluded_torsion_indices:
            # This torsion is not in the REST2 region so is unchanged.
            assert isclose(
                torsion_params_modified[i]._value, torsion_params_initial[i]._value
            )
        else:
            assert isclose(
                torsion_params_modified[i]._value,
                torsion_params_initial[i]._value * scale,
            )

    # All impropers should be unchanged.
    for i in range(num_dihedrals, len(torsion_params_initial)):
        assert isclose(
            torsion_params_modified[i]._value, torsion_params_initial[i]._value
        )

    # Nonbonded charges should be scaled by the square root of the scaling
    # factor and epsilon should be scaled by the scaling factor.
    for i in range(len(nonbonded_params_initial)):
        charge, epsilon = nonbonded_params_initial[i]
        charge_modified, epsilon_modified = nonbonded_params_modified[i]
        if i in excluded_nonbonded_indices:
            # This atom is not in the REST2 region so is unchanged.
            assert isclose(charge_modified._value, charge._value)
            assert isclose(epsilon_modified._value, epsilon._value)
        else:
            assert isclose(charge_modified._value, charge._value * scale**0.5)
            assert isclose(epsilon_modified._value, epsilon._value * scale)

    # For exceptions, both the charge and epsilon should be scaled by the
    # scaling factor.
    for i in range(len(exception_params_initial)):
        charge, epsilon = exception_params_initial[i]
        charge_modified, epsilon_modified = exception_params_modified[i]
        if exception_atoms[i] in ghost_pairs:
            x, y = exception_atoms[i]
            factor = (1.0 if x in excluded_atoms else scale**0.5) * (
                1.0 if y in excluded_atoms else scale**0.5
            )
            assert isclose(charge_modified._value, charge._value * factor)
        elif i in excluded_exceptions:
            # This exception is not in the REST2 region so is unchanged.
            assert isclose(charge_modified._value, charge._value)
            assert isclose(epsilon_modified._value, epsilon._value)
        else:
            assert isclose(charge_modified._value, charge._value * scale)
            if epsilon._value > 1e-6:
                assert isclose(epsilon_modified._value, epsilon._value * scale)

    if is_perturbable:
        # Ghost/ghost nonbonded charges should be scaled by the square root of the
        # scaling factor and epsilon should be scaled by the scaling factor.
        # (Note that epsilon is stored as sqrt(epsilon) so the scaling factor is
        # also square rooted.)
        for i in range(len(ghost_ghost_params_initial)):
            charge, two_sqrt_epsilon = ghost_ghost_params_initial[i]
            charge_modified, two_sqrt_epsilon_modified = ghost_ghost_params_modified[i]
            if i in excluded_ghost_ghost_indices:
                # This atom is not in the REST2 region so is unchanged.
                assert isclose(charge_modified, charge)
                assert isclose(two_sqrt_epsilon_modified, two_sqrt_epsilon)
            else:
                assert isclose(charge_modified, charge * scale**0.5)
                if two_sqrt_epsilon > 1e-6:
                    assert isclose(
                        two_sqrt_epsilon_modified, two_sqrt_epsilon * scale**0.5
                    )

        # Ghost/non-ghost nonbonded charges should be scaled by the square root of
        # the scaling factor and epsilon should be scaled by the scaling factor.
        # (Note that epsilon is stored as sqrt(epsilon) so the scaling factor is
        # also square rooted.)
        for i in range(len(ghost_non_ghost_params_initial)):
            charge, two_sqrt_epsilon = ghost_non_ghost_params_initial[i]
            charge_modified, two_sqrt_epsilon_modified = (
                ghost_non_ghost_params_modified[i]
            )
            if i in excluded_ghost_non_ghost_indices:
                # This atom is not in the REST2 region so is unchanged.
                assert isclose(charge_modified, charge)
                assert isclose(two_sqrt_epsilon_modified, two_sqrt_epsilon)
            else:
                assert isclose(charge_modified, charge * scale**0.5)
                if two_sqrt_epsilon > 1e-6:
                    assert isclose(
                        two_sqrt_epsilon_modified, two_sqrt_epsilon * scale**0.5
                    )
