import pytest

import sire as sr

from sire.base import create_map
from sire.legacy.Mol import AtomIdx
from sire.qm._utils import _create_end_state_mol

_TERMS = (("angle", 3), ("dihedral", 4), ("improper", 4))


def _is_real(mol, state):
    return [atom.property(f"element{state}").num_protons() > 0 for atom in mol.atoms()]


def _has_ghost(potential, num_atoms, info, is_real):
    return not all(
        is_real[info.atom_idx(getattr(potential, f"atom{i}")()).value()]
        for i in range(num_atoms)
    )


def _end_state(mol, state):
    other = "1" if state == "0" else "0"
    c = mol.cursor()
    for key in c.keys():
        if key.endswith(state):
            c[key.removesuffix(state)] = c[key]
            del c[key]
        elif key.endswith(other):
            del c[key]
    c["is_perturbable"] = False
    return c.commit()


@pytest.mark.parametrize("fixture", ["merged_ethane_methanol", "merged_zan_ose"])
def test_end_state_terms(fixture, request):
    """
    Make sure that only the MM angle, torsion and non-bonded terms between
    real atoms are removed from each end state, and that the bonds are kept.
    """

    mol = request.getfixturevalue(fixture)[0]
    new_mol = _create_end_state_mol(mol, range(mol.num_atoms()), create_map({}))
    info = mol.info()

    for state in ("0", "1"):
        is_real = _is_real(mol, state)

        assert (
            new_mol.property(f"bond{state}").num_functions()
            == mol.property(f"bond{state}").num_functions()
        )

        for prop, num_atoms in _TERMS:
            old = [
                p
                for p in mol.property(f"{prop}{state}").potentials()
                if _has_ghost(p, num_atoms, info, is_real)
            ]
            new = new_mol.property(f"{prop}{state}").potentials()

            assert len(new) == len(old)
            assert all(_has_ghost(p, num_atoms, info, is_real) for p in new)

        intrascale = new_mol.property(f"intrascale{state}")
        real_idxs = [i for i, real in enumerate(is_real) if real]

        for i in real_idxs:
            for j in real_idxs:
                if i != j:
                    scale = intrascale.get(AtomIdx(i), AtomIdx(j))
                    assert scale.coulomb() == 0 and scale.lj() == 0


@pytest.mark.parametrize("fixture", ["merged_ethane_methanol", "merged_zan_ose"])
def test_end_state_energy(fixture, request, openmm_platform):
    """
    Make sure that the end states of the updated perturbable molecule match
    the updated end state molecules.
    """

    mol = request.getfixturevalue(fixture)[0]

    c = mol.cursor()
    c["coordinates"] = c["coordinates0"]
    c["coordinates1"] = c["coordinates0"]
    mol = c.commit()
    mol = _create_end_state_mol(mol, range(mol.num_atoms()), create_map({}))

    m = {
        "platform": openmm_platform,
        "constraint": "none",
        "cutoff_type": "none",
        "space": sr.vol.Cartesian(),
    }

    omm = sr.convert.to(mol, "openmm", map=m)

    for lam, state in ((0.0, "0"), (1.0, "1")):
        nrg = sr.convert.to(_end_state(mol, state), "openmm", map=m).get_energy()

        omm.set_lambda(lam)
        assert omm.get_energy().value() == pytest.approx(nrg.value(), abs=1e-3)


def _callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
    return 0.0 * xyz_qm.sum(dim=(1, 2))


@pytest.mark.parametrize(
    "kwargs, match",
    [
        ({"interpolate": "ml"}, "'interpolate' must be"),
        ({"interpolate": "end_states", "mechanical_embedding": True}, "gpu_resident"),
    ],
)
def test_end_states_options(merged_ethane_methanol, kwargs, match):
    """Make sure that the end-states options are validated."""

    mols = merged_ethane_methanol.clone()

    with pytest.raises(ValueError, match=match):
        sr.qm.create_engine(mols, mols[0], _callback, **kwargs)


def test_end_states_single_perturbable_molecule(ala_mols):
    """
    Make sure that the end-states QM region must be in a single perturbable
    molecule.
    """

    mols = ala_mols.clone()

    with pytest.raises(ValueError, match="single perturbable molecule"):
        sr.qm.create_engine(
            mols,
            mols[0],
            _callback,
            interpolate="end_states",
            mechanical_embedding=True,
            gpu_resident=True,
        )


def test_end_states_engine(merged_ethane_methanol):
    """
    Make sure that an end-states engine is created with the MM intramolecular
    terms between real atoms removed.
    """

    mols = merged_ethane_methanol.clone()

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0],
        _callback,
        interpolate="end_states",
        mechanical_embedding=True,
        gpu_resident=True,
    )

    assert engine.get_is_end_states()
    assert list(engine.get_atoms()) == list(range(mols[0].num_atoms()))

    mol = qm_mols[0]

    # Ethane has no ghost atoms in the reference state.
    assert mol.property("angle0").num_functions() == 0
    assert mol.property("angle1").num_functions() > 0
    assert mol.has_property("coordinates")


# The guanidine group of the merged zan/ose ligand, which is bonded to the rest
# of the molecule through N2 (QM1) and C4 (MM1).
_GUANIDINE = "atomidx 11:20 or atomidx 43"


def _guanidine_engine(mols, qm_atoms=_GUANIDINE):
    return sr.qm.create_engine(
        mols,
        mols[0][qm_atoms],
        _callback,
        interpolate="end_states",
        mechanical_embedding=True,
        redistribute_charge=True,
        gpu_resident=True,
    )


def test_end_states_link_atoms(merged_zan_ose):
    """
    Make sure that an end-states engine for part of a perturbable molecule has
    link atoms, removes only the MM terms between real QM atoms, and has QM
    regions with integer charges in both end states.
    """

    old_mol = merged_zan_ose[0]
    qm_mols, engine = _guanidine_engine(merged_zan_ose.clone())

    # C4 (MM1) is bonded to C5, H1 and C3 (MM2).
    assert sorted(engine.get_mm2_atoms()) == [8, 20, 21]

    mol = qm_mols[0]
    info = mol.info()
    qm = {atom.index().value() for atom in mol[_GUANIDINE].atoms()}

    for state in ("0", "1"):
        is_real = _is_real(mol, state)
        is_real_qm = [real and i in qm for i, real in enumerate(is_real)]

        for prop, num_atoms in _TERMS:
            old = [
                p
                for p in old_mol.property(f"{prop}{state}").potentials()
                if _has_ghost(p, num_atoms, info, is_real_qm)
            ]
            new = mol.property(f"{prop}{state}").potentials()
            assert len(new) == len(old)
            assert all(_has_ghost(p, num_atoms, info, is_real_qm) for p in new)

        charge = sum(mol.atoms()[i].property(f"charge{state}").value() for i in qm)
        assert charge == pytest.approx(round(charge), abs=1e-6)

        # The excess charge stays within the molecule.
        total = sum(q.value() for q in mol.property(f"charge{state}").to_list())
        old_total = sum(q.value() for q in old_mol.property(f"charge{state}").to_list())
        assert total == pytest.approx(old_total, abs=1e-6)


def test_end_states_link_atoms_boundary(merged_zan_ose):
    """
    Make sure that the atoms bonded across the boundary of the QM region must
    be real, with the same element, in both end states.
    """

    # C12 becomes a hydrogen in the perturbed state.
    with pytest.raises(ValueError, match="Atom 12 .* same element, in both end"):
        _guanidine_engine(merged_zan_ose.clone(), "atomidx 12:19")


@pytest.mark.parametrize("linked_to", ["reference", "perturbed"])
def test_end_states_charges1(merged_ethane_methanol, linked_to):
    """
    Make sure that an end-states engine has the MM charges of each end state,
    including those of other perturbable molecules whose charges change,
    whichever end state they are linked to.
    """

    mols = sr.morph.link_to_reference(merged_ethane_methanol.clone())

    # A water decoupled in the perturbed state, like an alchemical ion.
    water = mols["closest 1 waters to molidx 0"].molecules()[0]
    water = sr.morph.decouple(water, as_new_molecule=False)
    if linked_to == "perturbed":
        water = sr.morph.link_to_perturbed(water)
    mols.update(water)

    qm_mols, engine = sr.qm.create_engine(
        mols,
        mols[0],
        _callback,
        interpolate="end_states",
        mechanical_embedding=False,
        gpu_resident=True,
    )

    charges0 = list(engine.get_charges())
    charges1 = list(engine.get_charges1())
    assert len(charges0) == len(charges1) == qm_mols.num_atoms()

    water = qm_mols[water.number()]
    water_idxs = qm_mols.atoms().find(water.atoms())

    for i, atom in zip(water_idxs, water.atoms()):
        assert charges0[i] == pytest.approx(atom.property("charge0").value())
        assert charges1[i] == pytest.approx(0.0)

    # The other MM atoms have the same charges in both end states.
    ligand_idxs = set(range(qm_mols[0].num_atoms()))
    for i, (q0, q1) in enumerate(zip(charges0, charges1)):
        if i not in ligand_idxs and i not in water_idxs:
            assert q0 == q1


def test_add_embedding_stages():
    """
    Make sure that the embedding stages switch the embedding on either side of
    the existing stages, holding the other levers at their end-state values.
    """

    schedule = sr.cas.LambdaSchedule.standard_morph()
    sr.qm.add_embedding_stages(schedule)

    assert schedule.get_stages() == ["embedding_off", "morph", "embedding_on"]

    q0, q1 = 0.4, -0.2

    # lambda, embed, ml, charge, sigma
    expected = (
        (0.0, 1.0, 0.0, q0, 0.0),
        (1 / 6, 0.5, 0.0, q0, 0.0),
        (1 / 3, 0.0, 0.0, q0, 0.0),
        (1 / 2, 0.0, 0.5, 0.5 * (q0 + q1), 0.5),
        (2 / 3, 0.0, 1.0, q1, 1.0),
        (5 / 6, 0.5, 1.0, q1, 1.0),
        (1.0, 1.0, 1.0, q1, 1.0),
    )

    for lam, embed, ml, charge, sigma in expected:
        assert schedule.morph("qmff", "embed", 1.0, 1.0, lam) == pytest.approx(embed)
        assert schedule.morph("qmff", "ml", 0.0, 1.0, lam) == pytest.approx(ml)
        assert schedule.morph("clj", "charge", q0, q1, lam) == pytest.approx(charge)
        assert schedule.morph("clj", "sigma", 0.0, 1.0, lam) == pytest.approx(sigma)


def test_add_embedding_stages_weights():
    """
    Make sure that each embedding stage takes a third of the lambda range for
    a schedule with several stages.
    """

    schedule = sr.cas.LambdaSchedule.standard_morph()
    schedule.add_charge_scale_stages()
    sr.qm.add_embedding_stages(schedule)

    assert schedule.get_stages() == [
        "embedding_off",
        "decharge",
        "morph",
        "recharge",
        "embedding_on",
    ]

    q0, q1 = 0.4, -0.2

    # lambda, embed, charge
    expected = (
        (0.0, 1.0, q0),
        (1 / 6, 0.5, q0),
        (1 / 3, 0.0, q0),
        (2 / 3, 0.0, q1),
        (5 / 6, 0.5, q1),
        (1.0, 1.0, q1),
    )

    for lam, embed, charge in expected:
        assert schedule.morph("qmff", "embed", 1.0, 1.0, lam) == pytest.approx(embed)
        assert schedule.morph("clj", "charge", q0, q1, lam) == pytest.approx(charge)


def test_ring_breaking_coulomb_scales(ring_break_constraints):
    """
    The excluded and scaled QM-MM pairs of each end state of a molecule with a
    broken bond, which has a connectivity for each end state, match its
    intrascale.
    """
    from sire.qm._utils import _get_coulomb_scales

    mols = ring_break_constraints.clone()
    mol = mols[0]
    map = create_map({})

    # Atoms next to the bond between atoms 27 and 28, which is broken in the
    # perturbed state.
    qm = [22, 23, 26, 46]
    qm_atoms = mol.atoms(qm)

    pairs = []
    for state in ("0", "1"):
        intrascale = mol.property(f"intrascale{state}")
        expected = set()
        for i in qm:
            for j in range(mol.num_atoms()):
                if j not in qm:
                    scale = intrascale.get(AtomIdx(i), AtomIdx(j)).coulomb()
                    if scale != 1.0:
                        expected.add((i, j, scale))

        qm_idxs, mm_idxs, scales = _get_coulomb_scales(mols, qm_atoms, map, state)
        assert set(zip(qm_idxs, mm_idxs, scales)) == expected
        pairs.append(expected)

    assert pairs[0] != pairs[1]


def test_ring_breaking_boundary(ring_break_constraints):
    """
    The atoms bonded across the boundary of the QM region in either end state
    of a molecule with a broken bond must be real, with the same element.
    """
    from sire.qm._utils import _check_end_state_boundary

    mol = ring_break_constraints[0]
    map = create_map({})

    # The benzene ring and the ring that is broken, bonded to the rest of the
    # molecule through atoms 20 and 17, which are carbon in both end states.
    ring = list(range(20, 29)) + list(range(45, 53))
    _check_end_state_boundary(mol, ring, map)

    # Atom 28, which is bonded to atom 24 and is carbon only in the reference
    # state, is outside the QM region.
    with pytest.raises(ValueError, match="Atom 28"):
        _check_end_state_boundary(mol, [i for i in ring if i != 28], map)

    # Atom 27, which is bonded to the QM atom 26, is bonded to atom 52, which is
    # a ghost in the reference state.
    with pytest.raises(ValueError, match="Atom 52"):
        _check_end_state_boundary(mol, [26], map)
