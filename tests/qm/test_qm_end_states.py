import pytest

import sire as sr

from sire.base import create_map
from sire.legacy.Mol import AtomIdx
from sire.qm._utils import _create_end_state_mol

_TERMS = (("bond", 2), ("angle", 3), ("dihedral", 4), ("improper", 4))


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
    Make sure that only the MM intramolecular terms between real atoms are
    removed from each end state.
    """

    mol = request.getfixturevalue(fixture)[0]
    new_mol = _create_end_state_mol(mol, create_map({}))
    info = mol.info()

    for state in ("0", "1"):
        is_real = _is_real(mol, state)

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


def test_end_state_energy_no_ghosts(merged_ethane_methanol, openmm_platform):
    """
    Make sure that no MM intramolecular energy is left in an end state
    without ghost atoms.
    """

    mol = sr.morph.link_to_reference(merged_ethane_methanol[0])
    mol = _create_end_state_mol(mol, create_map({}))

    m = {
        "platform": openmm_platform,
        "constraint": "none",
        "cutoff_type": "none",
        "space": sr.vol.Cartesian(),
    }

    omm = sr.convert.to(mol, "openmm", map=m)
    omm.set_lambda(0.0)

    assert omm.get_energy().value() == pytest.approx(0.0, abs=1e-6)
