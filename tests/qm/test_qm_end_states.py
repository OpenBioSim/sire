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
    new_mol = _create_end_state_mol(mol, create_map({}))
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
    mol = _create_end_state_mol(c.commit(), create_map({}))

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


def test_end_states_whole_perturbable_molecule(merged_ethane_methanol, ala_mols):
    """
    Make sure that the end-states QM region must be a whole perturbable
    molecule.
    """

    kwargs = {
        "interpolate": "end_states",
        "mechanical_embedding": True,
        "gpu_resident": True,
    }

    mols = merged_ethane_methanol.clone()

    with pytest.raises(ValueError, match="whole perturbable molecule"):
        sr.qm.create_engine(mols, mols[0]["atomidx < 4"], _callback, **kwargs)

    mols = ala_mols.clone()

    with pytest.raises(ValueError, match="whole perturbable molecule"):
        sr.qm.create_engine(mols, mols[0], _callback, **kwargs)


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
    Make sure that the embedding stages switch the embedding and the charges
    on either side of the existing stages.
    """

    schedule = sr.cas.LambdaSchedule.standard_morph()
    sr.qm.add_embedding_stages(schedule)

    assert schedule.get_stages() == ["embedding_off", "morph", "embedding_on"]

    q0, q1 = 0.4, -0.2

    # lambda, embed, ml, charge, sigma
    expected = (
        (0.0, 1.0, 0.0, 0.0, 0.0),
        (1 / 6, 0.5, 0.0, 0.5 * q0, 0.0),
        (1 / 3, 0.0, 0.0, q0, 0.0),
        (1 / 2, 0.0, 0.5, 0.5 * (q0 + q1), 0.5),
        (2 / 3, 0.0, 1.0, q1, 1.0),
        (5 / 6, 0.5, 1.0, 0.5 * q1, 1.0),
        (1.0, 1.0, 1.0, 0.0, 1.0),
    )

    for lam, embed, ml, charge, sigma in expected:
        assert schedule.morph("qmff", "embed", 1.0, 1.0, lam) == pytest.approx(embed)
        assert schedule.morph("qmff", "ml", 0.0, 1.0, lam) == pytest.approx(ml)
        assert schedule.morph("clj", "charge", q0, q1, lam) == pytest.approx(charge)
        assert schedule.morph("clj", "sigma", 0.0, 1.0, lam) == pytest.approx(sigma)


@pytest.mark.parametrize("scale_charges", [True, False])
def test_add_embedding_stages_weights(scale_charges):
    """
    Make sure that each embedding stage takes a third of the lambda range for
    a schedule with several stages, and that the charges are only scaled when
    requested.
    """

    schedule = sr.cas.LambdaSchedule.standard_morph()
    schedule.add_charge_scale_stages()
    sr.qm.add_embedding_stages(schedule, scale_charges=scale_charges)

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
        (0.0, 1.0, 0.0 if scale_charges else q0),
        (1 / 6, 0.5, 0.5 * q0 if scale_charges else q0),
        (1 / 3, 0.0, q0),
        (2 / 3, 0.0, q1),
        (5 / 6, 0.5, 0.5 * q1 if scale_charges else q1),
        (1.0, 1.0, 0.0 if scale_charges else q1),
    )

    for lam, embed, charge in expected:
        assert schedule.morph("qmff", "embed", 1.0, 1.0, lam) == pytest.approx(embed)
        assert schedule.morph("clj", "charge", q0, q1, lam) == pytest.approx(charge)


def test_embedding_stages_charges(merged_ethane_methanol, openmm_platform):
    """
    Make sure that the MM charges of the perturbable molecule are zero at
    either end of a schedule with embedding stages, and at their end-state
    values between the embedding stages.
    """
    import openmm

    mol = sr.morph.link_to_reference(merged_ethane_methanol[0])

    schedule = sr.cas.LambdaSchedule.standard_morph()
    sr.qm.add_embedding_stages(schedule)

    m = {
        "platform": openmm_platform,
        "constraint": "none",
        "cutoff_type": "none",
        "space": sr.vol.Cartesian(),
        "schedule": schedule,
    }

    omm = sr.convert.to(mol, "openmm", map=m)

    cljff = [
        f for f in omm.getSystem().getForces() if isinstance(f, openmm.NonbondedForce)
    ][0]

    # Ghost atoms' charges are in the ghost forces.
    real = [i for i in range(mol.num_atoms()) if all(_is_real(mol, s)[i] for s in "01")]
    q0 = [mol.atoms()[i].property("charge0").value() for i in real]
    q1 = [mol.atoms()[i].property("charge1").value() for i in real]

    for lam, expected in (
        (0.0, [0.0] * len(real)),
        (1 / 3, q0),
        (2 / 3, q1),
        (1.0, [0.0] * len(real)),
    ):
        omm.set_lambda(lam)
        charges = [
            cljff.getParticleParameters(i)[0].value_in_unit(
                openmm.unit.elementary_charge
            )
            for i in real
        ]
        assert charges == pytest.approx(expected, abs=1e-6)
