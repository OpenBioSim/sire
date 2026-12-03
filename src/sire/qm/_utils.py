# SPDX-License-Identifier: MIT

# Typical X-H bond lengths (Angstrom), for link atoms when the force field has none.
_XH_BOND_LENGTHS = {
    "B": 1.19,
    "C": 1.09,
    "N": 1.01,
    "O": 0.96,
    "Si": 1.48,
    "P": 1.42,
    "S": 1.34,
    "Se": 1.47,
}


def _zero_charge(mols, qm_atoms, map=None):
    """
    Zero the charge for the QM atoms in the system.

    Parameters
    ----------

    mols : sire.system.System
        The molecular system.

    qm_atoms : str, int, list, molecule view/collection etc.
        Any valid search string, atom index, list of atom indicies,
        or molecule view/container that can be used to select
        qm_atoms from 'mols'.

    Returns
    -------

    mols : sire.system.System
        The molecular system with the QM atom charges zeroed.
    """

    from ..base import create_map as _create_map
    from ..mol import selection_to_atoms as _selection_to_atoms
    from ..morph import extract_reference as _extract_reference
    from ..units import e_charge as _e_charge

    # Clone the molecules.
    mols = mols.clone()

    # Try to extract the reference state.
    try:
        mols = _extract_reference(mols)
    # This is a regular molecule, so pass.
    except:
        pass

    try:
        qm_atoms = _selection_to_atoms(mols, qm_atoms)
    except:
        raise ValueError("Unable to select 'qm_atoms' from 'mols'")

    if map is not None:
        if not isinstance(map, dict):
            raise TypeError("'map' must be of type 'dict'")
    map = _create_map(map)

    # Create a dictionary mapping molecular numbers to QM atoms.
    qm_mol_to_atoms = _create_qm_mol_to_atoms(qm_atoms)

    # Get the charge property.
    charge_prop = map["charge"].source()

    # Loop over the molecules.
    for mol_num, qm_atoms in qm_mol_to_atoms.items():
        # Create a cursor for the molecule.
        cursor = mols[mol_num].cursor()

        # Zero the charges for the QM atoms.
        for atom in qm_atoms:
            cursor[atom][charge_prop] = 0.0 * _e_charge

        # Commit the changes.
        mols.update(cursor.commit())

    return mols


def _check_charge(mols, qm_atoms, map, redistribute_charge=False, tol=1e-2, state=""):
    """
    Internal helper function to check that the QM region has integer charge.

    Parameters
    ----------

    mols : sire.system.System
        The system containing the QM atoms.

    qm_atoms: [sire.legacy.Mol.AtomIdx]
        A list of QM atoms.

    redistribute_charge: bool
        Whether to redistribute charge to ensure that the QM region has an
        integer charge.

    map: sire.legacy.Base.PropertyMap
        The property map for the molecule.

    tol: float
        The tolerance for the charge check.

    state: str
        The suffix of the charge property, i.e. "0" or "1" for the end states
        of a perturbable molecule.

    Returns
    -------

    Raises
    ------

    Exception
        If the charge of the QM region is not an integer and charge redistribution
        is not allowed.

    """

    import math as _math
    import sys as _sys

    from sire.units import e_charge as _e_charge

    # Get the charge property.
    charge_prop = map["charge" + state].source()

    # Work out the charge of the QM atoms.
    qm_charge = 0
    for atom in qm_atoms:
        qm_charge += atom.property(charge_prop).value()

    # Check that the charge is an integer.
    if _math.isclose(qm_charge, round(qm_charge), abs_tol=tol):
        return
    else:
        if redistribute_charge:
            # Find the residues containing the QM atoms.
            residues = qm_atoms.residues()

            # Work out the fractional excess charge to the nearest integer.
            excess_charge = (round(qm_charge) - qm_charge) * _e_charge

            # Redistribute the charge over the QM atoms.
            qm_frac = excess_charge / len(qm_atoms)

            # Work out the number of non-QM atoms.
            num_mm = residues.num_atoms() - len(qm_atoms)

            # Redistribute the charge over the MM atoms.
            if num_mm > 0:
                rem_frac = excess_charge / num_mm

            print(
                f"Redistributing excess QM charge of {excess_charge}", file=_sys.stderr
            )

            # Loop over the residues.
            for res in residues:
                # Get the molecule from the system.
                mol = mols[res.molecule()]

                # Create a cursor for the molecule.
                cursor = mol.cursor()

                # Loop over the atoms in the residue.
                for atom in res:
                    # Shift the charge of the QM atoms.
                    if atom in qm_atoms:
                        cursor[atom][charge_prop] -= qm_frac
                    # Shift the charge of the MM atoms.
                    elif num_mm > 0:
                        cursor[atom][charge_prop] += rem_frac

                # Commit the changes.
                mol = cursor.commit()

                # Update the molecule in the system.
                mols.update(mol)

        else:
            name = f"End state {state} charge" if state else "Charge"
            raise Exception(
                f"{name} of the QM region ({qm_charge:.5f}) is not an integer!"
            )


def _create_qm_mol_to_atoms(qm_atoms):
    """
    Internal helper function to create a mapping between molecule numbers and
    a list of QM atoms.

    Parameters
    ----------

    qm_atoms: [sire.legacy.Mol.AtomIdx]
        A list of QM atoms.

    Returns
    -------

    qm_mol_to_atoms: {int: [sire.legacy.Mol.AtomIdx]}
        A dictionary with molecule numbers as keys and a list of QM atoms as
        values.
    """
    qm_mol_to_atoms = {}
    for atom in qm_atoms:
        mol_num = atom.molecule().number()
        if mol_num not in qm_mol_to_atoms:
            qm_mol_to_atoms[mol_num] = [atom]
        else:
            qm_mol_to_atoms[mol_num].append(atom)

    return qm_mol_to_atoms


def _get_connectivity(mol, map, state=""):
    """
    Return the connectivity of an end state of a molecule, which has one for
    each end state if a bond is broken or made, or of the molecule otherwise.
    """
    if state:
        props = [map["connectivity" + s] for s in ("0", "1")]
        if all(mol.has_property(prop) for prop in props):
            return mol.property(map["connectivity" + state])

    return mol.property(map["connectivity"])


def _get_coulomb_scales(mols, qm_atoms, map, state=""):
    """
    Internal helper function to get the Coulomb scale factors of the pairs of
    QM and MM atoms in the same molecule that aren't one, e.g. excluded and
    1-4 pairs, from the intrascale property of the given end state. Only the
    MM atoms within three bonds of a QM atom are checked, since intrascale
    is derived from the connectivity.

    Parameters
    ----------

    mols: sire.system.System
        The system containing the QM atoms.

    qm_atoms: [sire.mol.Atom]
        A list of QM atoms.

    map: sire.legacy.Base.PropertyMap
        The property map for the system.

    state: str
        The end state, e.g. "0" or "1", or "" for a molecule that isn't
        perturbable.

    Returns
    -------

    qm_idxs: [int]
        The indices of the QM atoms in the system.

    mm_idxs: [int]
        The indices of the MM atoms in the system.

    scales: [float]
        The Coulomb scale factor of each pair.
    """

    from ..legacy import Mol as _Mol

    qm_idxs, mm_idxs, scales = [], [], []

    for atoms in _create_qm_mol_to_atoms(qm_atoms).values():
        mol = atoms[0].molecule()
        offset = mols.atoms().find(mol.atoms()[0])
        intrascale = mol.property(map["intrascale" + state])
        connectivity = _get_connectivity(mol, map, state)

        qm = sorted(atom.index().value() for atom in atoms)
        qm_set = set(qm)

        for i in qm:
            near, shell = {i}, {i}
            for _ in range(3):
                shell = {
                    other.value()
                    for idx in shell
                    for other in connectivity.connections_to(_Mol.AtomIdx(idx))
                } - near
                near |= shell

            for j in sorted(near - qm_set):
                scale = intrascale.get(_Mol.AtomIdx(i), _Mol.AtomIdx(j)).coulomb()
                if scale != 1.0:
                    qm_idxs.append(offset + i)
                    mm_idxs.append(offset + j)
                    scales.append(scale)

    return qm_idxs, mm_idxs, scales


def _check_qm_atom_bonds(mol, atom, qm_idxs, map):
    """
    Internal helper function to check the bonding for QM atoms.

    Parameters
    ----------

    mol: sire.legacy.Mol.Molecule
        The molecule containing the QM atoms.

    atom: sire.legacy.Mol.Atom
        The QM atom to check the bonding for.

    qm_idxs: [sire.legacy.Mol.AtomIdx]
        The indices of the QM atoms.

    map: sire.legacy.Base.PropertyMap
        The property map for the molecule.

    Returns
    -------

    mm_atoms: [sire.legacy.Mol.AtomIdx]
        A list of MM atoms that are bonded to the QM atom.

    has_qm_bond: bool
        A flag to indicate if the QM atom has a bond to another QM atom.
    """

    # Get the bonds for the molecule.
    bonds = mol.property(map["bond"]).potentials()

    # Store the info for the molecule.
    info = mol.info()

    # Store the cut-group atom index pair.
    cg_atom_idx = info.cg_atom_idx(atom.index())

    # Initialise a list to store the MM atoms.
    mm_atoms = []

    # A flag to indicate if the atom has a bond to another QM atom.
    has_qm_bond = False

    # Loop over all of the bonds.
    for bond in bonds:
        # Get the indices of the atoms in the bond.
        idx0 = bond.atom0()
        idx1 = bond.atom1()

        # Work out which is the other atom in the bond.
        if idx0 == cg_atom_idx:
            idx = idx1
        elif idx1 == cg_atom_idx:
            idx = idx0
        else:
            continue

        # Convert to an atom index.
        idx = info.atom_idx(idx)

        # The atom is not in the QM region.
        if idx not in qm_idxs:
            mm_atoms.append(idx)
        else:
            has_qm_bond = True

    return mm_atoms, has_qm_bond


def _get_link_atoms(mols, qm_mol_to_atoms, map):
    """
    Internal helper function to get a dictionary with link atoms for each QM atom.

    Parameters
    ----------

    mols: sire.legacy.System.System
        The Sire system containing the QM atoms.

    qm_mol_to_atoms: {sire.legacy.Mol.MolNum: [sire.legacy.Mol.AtomIdx]}
        A dictionary with molecule numbers as keys and a list of QM atoms as
        values.

    map: sire.legacy.Base.PropertyMap
        The property map for the system.

    Returns

    mm1_to_qm: {sire.legacy.Mol.AtomIdx: sire.legacy.Mol.AtomIdx}
        A dictionary with link atoms as keys and QM atoms as values.

    mm1_to_mm2: {sire.legacy.Mol.AtomIdx: [sire.legacy.Mol.AtomIdx]}
        A dictionary with link atoms as keys and a list of MM atoms as values.

    bond_scale_factors: {sire.legacy.Mol.AtomIdx: float}
        A dictionary with link atoms as keys and bond scale factors as values.

    mm1_indices: [[sire.legacy.Mol.AtomIdx]]
        A list of lists of MM1 atom indices.
    """

    import warnings as _warnings

    from ..legacy import CAS as _CAS
    from ..legacy import Mol as _Mol
    from ..legacy import MM as _MM

    # Initialise the dictionaries.

    # List of MM1 atom indices as sire.legacy.Mol.AtomIdx objects.
    mm1_indices = []

    # Link atoms to QM atoms.
    mm1_to_qm = {}

    # Link atoms to MM atoms.
    mm1_to_mm2 = {}

    # QM to link atom bond scale factors. These are the ratios of the equilibrium
    # bond lengths for the QM-L bonds and the QM-MM1 bonds, taken from the MM
    # bond potentials, i.e. R0(QM-L) / R0(QM-MM1).
    bond_scale_factors = {}

    # Store carbon and hydrogen elements.
    carbon = _Mol.Element("C")
    hydrogen = _Mol.Element("H")

    # Store the element property.
    elem_prop = map["element"]

    # Loop over all molecules containing QM atoms.
    for mol_num, qm_atoms in qm_mol_to_atoms.items():
        # Get the molecule.
        qm_mol = qm_atoms[0].molecule()

        # Store the indices of the QM atoms.
        qm_idxs = [atom.index() for atom in qm_atoms]

        # Create a connectivity object.
        connectivity = _Mol.Connectivity(qm_mol.info())
        editor = connectivity.edit()

        # Connect atoms according to the bonding from the force field.
        for bond in qm_mol.property(map["bond"]).potentials():
            editor.connect(bond.atom0(), bond.atom1())
        connectivity = editor.commit()

        # List of (QM, MM1) atom index pairs, one for each link atom.
        mm1_atoms = []

        # Loop over the QM atoms and find any MM atoms that are bonded to them.
        for atom in qm_atoms:
            # Store the atom index.
            idx = atom.index()

            # Store the element of the atom.
            elem = atom.property(elem_prop)

            # Check the bonding for this atom.
            mm_atoms, has_qm_bond = _check_qm_atom_bonds(qm_mol, atom, qm_idxs, map)

            # If there are no QM bonds for this atom, raise an exception.
            if not has_qm_bond:
                raise ValueError(
                    f"Atom {idx} in the QM region has no bonds to other QM atoms!"
                )

            # Store the list of MM atoms.
            if len(mm_atoms) > 0:
                abs_idx = mols.atoms().find(atom)

                # If the element is hydrogen, raise an exception.
                if elem == hydrogen:
                    raise Exception(
                        "Attempting replace a hydrogen with a link atom "
                        f"(atom index {abs_idx})!"
                    )

                # Warn if multiple link atoms will be added to this QM atom.
                if len(mm_atoms) > 1:
                    _warnings.warn(
                        f"QM atom (index {abs_idx}) is bonded to {len(mm_atoms)} "
                        "MM atoms. Adding multiple link atoms to the same QM atom "
                        "is not recommended!"
                    )

                for mm_atom in mm_atoms:
                    # Get the element of the cut atom.
                    link_elem = qm_mol[mm_atom].property(elem_prop)

                    # Warn if the link atom is not for a carbon-carbon bond.
                    if elem != carbon or link_elem != carbon:
                        mm1_abs_idx = mols.atoms().find(qm_mol.atoms()[mm_atom])
                        _warnings.warn(
                            "Attempting to add a link atom for a non carbon-carbon "
                            f"bond (atom indices {abs_idx} and {mm1_abs_idx})!"
                        )

                    # Store the link (MM1) atom.
                    mm1_atoms.append((idx, mm_atom))

        # Now work out the MM atoms that are bonded to the link atoms. (MM2 atoms.)
        mm2_atoms = {}
        for qm_idx, mm1_idx in mm1_atoms:
            if mm1_idx not in mm2_atoms:
                bonds = connectivity.get_bonds(mm1_idx)
                mm_bonds = []
                for bond in bonds:
                    idx0 = bond.atom0()
                    idx1 = bond.atom1()
                    if idx0 != mm1_idx:
                        bond_idx = idx0
                    else:
                        bond_idx = idx1
                    if bond_idx not in qm_idxs:
                        mm_bonds.append(bond_idx)
                mm2_atoms[mm1_idx] = mm_bonds

        # The charge shift method can't handle MM1 atoms that are bonded to
        # each other, or MM2 atoms that are shared between MM1 atoms.
        seen_mm2 = set()
        for mm1_idx, mm_bonds in mm2_atoms.items():
            for mm2_idx in mm_bonds:
                abs_idx = mols.atoms().find(qm_mol.atoms()[mm2_idx])
                if mm2_idx in mm2_atoms:
                    raise Exception(
                        f"MM atom (index {abs_idx}) is bonded to the QM region and "
                        "to another MM atom that is bonded to the QM region!"
                    )
                if mm2_idx in seen_mm2:
                    raise Exception(
                        f"MM atom (index {abs_idx}) is bonded to more than one "
                        "MM atom that is bonded to the QM region!"
                    )
                seen_mm2.add(mm2_idx)

        # Convert MM1 to QM atom dictionary to absolute indices.
        mm1_to_qm_local = {}
        for k, v in mm1_atoms:
            qm_idx = mols.atoms().find(qm_mol.atoms()[k])
            link_idx = mols.atoms().find(qm_mol.atoms()[v])
            # Make sure that we haven't assigned this link atom already.
            if link_idx in mm1_to_qm_local or link_idx in mm1_to_qm:
                raise Exception(
                    f"Cannot substitue the same MM atom (index {link_idx}) "
                    "for more than one link atom!"
                )
            mm1_to_qm_local[link_idx] = qm_idx

        # Convert MM1 to MM2 atom dictionary to absolute indices.
        mm1_to_mm2_local = {}
        for k, v in mm2_atoms.items():
            link_idx = mols.atoms().find(qm_mol.atoms()[k])
            mm_idx = [mols.atoms().find(qm_mol.atoms()[x]) for x in v]
            mm1_to_mm2_local[link_idx] = mm_idx

        # Store the MM1 atom indices.
        mm1_indices.append([mm1_idx for _, mm1_idx in mm1_atoms])

        # Now work out the QM-MM1 bond distances based on the equilibrium
        # MM bond lengths.

        # A dictionary to store the bond lengths. Here 'bond_lengths' are the
        # equilibrium bond lengths for the QM-MM1 bonds, and 'link_bond_lengths',
        # are the equilibrium bond lengths for the QM-L (QM-link) bonds. Both of
        # these are evaluated from the MM bond potentials.
        bond_lengths = {}
        link_bond_lengths = {}

        # Store the bond potential symbol.
        r = _CAS.Symbol("r")

        # Loop over the link atoms.
        for qm_idx, mm1_idx in mm1_atoms:
            # Get the QM and MM1 atoms.
            qm_atom = qm_mol[qm_idx]
            mm1_atom = qm_mol[mm1_idx]

            # Store the element of the QM atom.
            qm_elem = qm_atom.element()
            hydrogen = _Mol.Element("H")

            qm_m1_bond_found = False
            qm_link_bond_found = False

            # Find all bonds involving the QM atom.
            try:
                bonds = qm_mol[f"element {qm_elem.symbol()}"].bonds()
            except:
                raise Exception(f"Unable to find bonds for QM atom {qm_idx}!")

            # Loop over the bonds.
            for bond in bonds:
                if qm_m1_bond_found and qm_link_bond_found:
                    break

                # Get the atoms in the bond.
                atom0 = bond.atom0()
                atom1 = bond.atom1()

                # If the bond is between the QM atom and the MM atom, store the
                # bond length.
                if (atom0 == qm_atom and atom1 == mm1_atom) or (
                    atom1 == qm_atom and atom0 == mm1_atom
                ):
                    # Cast as an AmberBond.
                    ab = _MM.AmberBond(bond.potential(), r)
                    bond_lengths[mm1_idx] = ab.r0()
                    qm_m1_bond_found = True
                else:
                    elem0 = atom0.element()
                    elem1 = atom1.element()

                    # Is this bond is between a hydrogen and and the same element
                    # as the QM atom? If so, store the bond length.
                    if (elem0 == hydrogen and elem1 == qm_elem) or (
                        elem0 == qm_elem and elem1 == hydrogen
                    ):
                        # Cast as an AmberBond.
                        ab = _MM.AmberBond(bond.potential(), r)
                        link_bond_lengths[mm1_idx] = ab.r0()
                        qm_link_bond_found = True

            # This should never happen, but just in case.
            if not qm_m1_bond_found:
                raise Exception(f"Unable to find QM-MM1 bond for MM1 atom {mm1_idx}!")

            # If the force field has no QM-H bond, use a standard X-H length.
            if not qm_link_bond_found:
                symbol = qm_elem.symbol()
                if symbol in _XH_BOND_LENGTHS:
                    link_bond_lengths[mm1_idx] = _XH_BOND_LENGTHS[symbol]
                else:
                    link_bond_lengths[mm1_idx] = (
                        qm_elem.bond_order_radius().value()
                        + hydrogen.bond_order_radius().value()
                    )

        # Work out the bond scale factors: R0(QM-L) / R0(QM-MM1)
        try:
            bond_scale_factors_local = {}
            for idx in bond_lengths:
                abs_idx = mols.atoms().find(qm_mol.atoms()[idx])
                bond_scale_factors_local[abs_idx] = (
                    link_bond_lengths[idx] / bond_lengths[idx]
                )
        except:
            raise Exception(
                f"Unable to compute the scaled the QM-MM1 bond lengths for MM1 atom {idx}!"
            )

        # Update the dictionaries.
        mm1_to_qm.update(mm1_to_qm_local)
        mm1_to_mm2.update(mm1_to_mm2_local)
        bond_scale_factors.update(bond_scale_factors_local)

    return mm1_to_qm, mm1_to_mm2, bond_scale_factors, mm1_indices


def _check_end_state_boundary(mol, qm_idxs, map):
    """
    Internal helper function to check that the atoms bonded across the boundary
    of the QM region of a perturbable molecule are real, with the same element,
    in both end states.

    Parameters
    ----------

    mol: sire.mol.Molecule
        The perturbable molecule.

    qm_idxs: [int]
        The indices of the QM atoms in the molecule.

    map: sire.legacy.Base.PropertyMap
        The property map for the molecule.
    """

    from ..legacy import Mol as _Mol

    qm_idxs = set(qm_idxs)

    # The bonds across the boundary in either end state.
    boundary = set()
    for state in ("0", "1"):
        connectivity = _get_connectivity(mol, map, state)
        for idx in qm_idxs:
            for other in connectivity.connections_to(_Mol.AtomIdx(idx)):
                if other.value() not in qm_idxs:
                    boundary.add((idx, other.value()))

    for idx, other in sorted(boundary):
        for i in (idx, other):
            atom = mol.atoms()[i]
            elem0 = atom.property(map["element0"])
            elem1 = atom.property(map["element1"])
            if elem0 != elem1 or elem0.num_protons() == 0:
                raise ValueError(
                    f"Atom {i} of the perturbable molecule is bonded across "
                    "the boundary of the QM region, so it must be real, with "
                    "the same element, in both end states. Move the boundary "
                    "so that it doesn't cut a bond to an atom that is a ghost "
                    "or changes element."
                )

    # The MM2 atoms, which take the charge of the MM1 atoms, must be real.
    mm1_idxs = {other for _, other in boundary}
    for state in ("0", "1"):
        connectivity = _get_connectivity(mol, map, state)
        for mm1 in sorted(mm1_idxs):
            for mm2 in connectivity.connections_to(_Mol.AtomIdx(mm1)):
                mm2 = mm2.value()
                if mm2 in qm_idxs:
                    continue
                atom = mol.atoms()[mm2]
                if any(
                    atom.property(map["element" + s]).num_protons() == 0
                    for s in ("0", "1")
                ):
                    raise ValueError(
                        f"Atom {mm2} of the perturbable molecule is bonded to atom "
                        f"{mm1}, which is bonded across the boundary of the QM "
                        "region, so it must be real in both end states. Move the "
                        "boundary away from the ghost atoms."
                    )


def _create_merged_mols(qm_mol_to_atoms, map):
    """
    Internal helper function to create a merged molecule from the QM molecule.

    Parameters
    ----------

    qm_mol_to_atoms: {sire.legacy.Mol.MolNum: [sire.legacy.Mol.AtomIdx]}
        A dictionary with molecule numbers as keys and a list of QM atoms as
        values.

    map: sire.legacy.Base.PropertyMap
        The property map for the system.

    Returns
    -------

    qm_mols: [sire.legacy.Mol.Molecule]
        A list of merged molecules.
    """

    from ..legacy import MM as _MM
    from ..morph import link_to_reference as _link_to_reference

    # Initialise a list to store the merged molecules.
    qm_mols = []

    # Loop over all molecules containing QM atoms.
    for qm_atoms in qm_mol_to_atoms.values():
        # Get the molecule.
        qm_mol = qm_atoms[0].molecule()

        # Store the indices of the QM atoms.
        qm_idxs = [atom.index() for atom in qm_atoms]

        # Get the user defined names for the properties that we need to
        # merge.
        bond_prop = map["bond"]
        angle_prop = map["angle"]
        dihedral_prop = map["dihedral"]
        improper_prop = map["improper"]
        connectivity_prop = map["connectivity"]
        intrascale_prop = map["intrascale"]

        # Get the molecular info object.
        info = qm_mol.info()

        # Make an editable version of the molecule.
        edit_mol = qm_mol.edit()

        for prop in qm_mol.property_keys():
            # For all bonded properties we copy the MM terms to the lambda = 0
            # (MM) end state, create a null set of terms for the lambda = 1 (QM)
            # end state for any terms that only involve QM atoms,  then remove
            # the existing property. All other properties, including the
            # charges, remain the same in both states.

            # Bonds.
            if prop == bond_prop:
                edit_mol = edit_mol.set_property(
                    prop + "0", qm_mol.property(prop)
                ).molecule()

                bonds = _MM.TwoAtomFunctions(info)

                for bond in qm_mol.property(prop).potentials():
                    atom0 = info.atom_idx(bond.atom0())
                    atom1 = info.atom_idx(bond.atom1())

                    # This bond doesn't only involve QM atoms.
                    if atom0 not in qm_idxs or atom1 not in qm_idxs:
                        bonds.set(atom0, atom1, bond.function())

                edit_mol = edit_mol.set_property(prop + "1", bonds).molecule()
                edit_mol = edit_mol.remove_property(prop).molecule()

            # Angles.
            elif prop == angle_prop:
                edit_mol = edit_mol.set_property(
                    prop + "0", qm_mol.property(prop)
                ).molecule()

                angles = _MM.ThreeAtomFunctions(info)

                for angle in qm_mol.property(prop).potentials():
                    atom0 = info.atom_idx(angle.atom0())
                    atom1 = info.atom_idx(angle.atom1())
                    atom2 = info.atom_idx(angle.atom2())

                    # This angle doesn't only involve QM atoms.
                    if (
                        atom0 not in qm_idxs
                        or atom1 not in qm_idxs
                        or atom2 not in qm_idxs
                    ):
                        angles.set(atom0, atom1, atom2, angle.function())

                edit_mol = edit_mol.set_property(prop + "1", angles).molecule()
                edit_mol = edit_mol.remove_property(prop).molecule()

            # Dihedrals.
            elif prop == dihedral_prop:
                edit_mol = edit_mol.set_property(
                    prop + "0", qm_mol.property(prop)
                ).molecule()

                dihedrals = _MM.FourAtomFunctions(info)

                for dihedral in qm_mol.property(prop).potentials():
                    atom0 = info.atom_idx(dihedral.atom0())
                    atom1 = info.atom_idx(dihedral.atom1())
                    atom2 = info.atom_idx(dihedral.atom2())
                    atom3 = info.atom_idx(dihedral.atom3())

                    # This dihedral doesn't only involve QM atoms.
                    if (
                        atom0 not in qm_idxs
                        or atom1 not in qm_idxs
                        or atom2 not in qm_idxs
                        or atom3 not in qm_idxs
                    ):
                        dihedrals.set(atom0, atom1, atom2, atom3, dihedral.function())

                edit_mol = edit_mol.set_property(prop + "1", dihedrals).molecule()
                edit_mol = edit_mol.remove_property(prop).molecule()

            # Impropers.
            elif prop == improper_prop:
                edit_mol = edit_mol.set_property(
                    prop + "0", qm_mol.property(prop)
                ).molecule()

                impropers = _MM.FourAtomFunctions(info)

                for improper in qm_mol.property(prop).potentials():
                    atom0 = info.atom_idx(improper.atom0())
                    atom1 = info.atom_idx(improper.atom1())
                    atom2 = info.atom_idx(improper.atom2())
                    atom3 = info.atom_idx(improper.atom3())

                    # This improper doesn't only involve QM atoms.
                    if (
                        atom0 not in qm_idxs
                        or atom1 not in qm_idxs
                        or atom2 not in qm_idxs
                        or atom3 not in qm_idxs
                    ):
                        impropers.set(atom0, atom1, atom2, atom3, improper.function())

                edit_mol = edit_mol.set_property(prop + "1", impropers).molecule()
                edit_mol = edit_mol.remove_property(prop).molecule()

            # Connectivity.
            elif prop == connectivity_prop:
                pass

            # Intrascale.
            elif prop == intrascale_prop:
                # We need to remove intramolecular non-bonded exceptions between QM atoms.

                # Get the existing property.
                intrascale = qm_mol.property(prop)

                # Set as the lambda = 0 (MM) end state.
                edit_mol = edit_mol.set_property(prop + "0", intrascale).molecule()

                # Zero the scale factors for all QM-QM interactions.
                for idx in qm_idxs:
                    for idx2 in qm_idxs:
                        intrascale.set(idx, idx2, _MM.CLJScaleFactor(0, 0))

                # Set as the lambda = 1 (QM) end state.
                edit_mol = edit_mol.set_property(prop + "1", intrascale).molecule()

                # Remove the existing property.
                edit_mol = edit_mol.remove_property(prop).molecule()

            # All other properties remain the same in both end states.
            else:
                edit_mol = edit_mol.set_property(
                    prop + "0", qm_mol.property(prop)
                ).molecule()
                edit_mol = edit_mol.set_property(
                    prop + "1", qm_mol.property(prop)
                ).molecule()

                edit_mol = edit_mol.remove_property(prop).molecule()

        # Flag the molecule as perturbable.
        edit_mol = edit_mol.set_property(map["is_perturbable"], True).molecule()

        # Commit the changes.
        qm_mol = edit_mol.commit()

        # Link to the perturbation to the reference state.
        qm_mol = _link_to_reference(qm_mol)

        # Add the molecule to the list.
        qm_mols.append(qm_mol)

    # Return the merged molecule.
    return qm_mols


def _create_end_state_mol(mol, qm_idxs, map):
    """
    Internal helper function to remove the MM intramolecular terms that an ML
    model replaces in each end state of a perturbable molecule.

    In each end state, the angle and torsion terms between QM atoms that are
    all real in that state are removed, as are the non-bonded interactions
    between them. Terms that involve a ghost atom are kept, since they hold the
    ghost atoms in place, as are terms that involve an MM atom. The bond terms
    are kept, so that they can be constrained, and the OpenMM conversion gives
    those between real QM atoms no energy when the QM engine interpolates
    between end states.

    Parameters
    ----------

    mol: sire.mol.Molecule
        The perturbable molecule.

    qm_idxs: [int]
        The indices of the QM atoms in the molecule.

    map: sire.legacy.Base.PropertyMap
        The property map for the system.

    Returns
    -------

    mol: sire.mol.Molecule
        The updated molecule.
    """

    from ..legacy import Mol as _Mol
    from ..legacy import MM as _MM

    info = mol.info()
    edit_mol = mol.edit()

    qm_idxs = set(qm_idxs)

    for state in ("0", "1"):
        # A ghost atom has the dummy element in the end state.
        is_real_qm = [
            i in qm_idxs and atom.property(map["element" + state]).num_protons() > 0
            for i, atom in enumerate(mol.atoms())
        ]

        for prop, num_atoms in (
            ("angle", 3),
            ("dihedral", 4),
            ("improper", 4),
        ):
            name = map[prop + state]

            if not mol.has_property(name):
                continue

            potentials = mol.property(name)
            kept = type(potentials)(info)

            for potential in potentials.potentials():
                atoms = [
                    info.atom_idx(getattr(potential, f"atom{i}")())
                    for i in range(num_atoms)
                ]

                if not all(is_real_qm[atom.value()] for atom in atoms):
                    kept.set(*atoms, potential.function())

            edit_mol = edit_mol.set_property(name.source(), kept).molecule()

        name = map["intrascale" + state]
        intrascale = mol.property(name)

        real_idxs = [_Mol.AtomIdx(i) for i, real in enumerate(is_real_qm) if real]

        for idx0 in real_idxs:
            for idx1 in real_idxs:
                intrascale.set(idx0, idx1, _MM.CLJScaleFactor(0, 0))

        edit_mol = edit_mol.set_property(name.source(), intrascale).molecule()

    return edit_mol.commit()


def _add_embedding_stages(
    schedule,
    off_stage="embedding_off",
    on_stage="embedding_on",
):
    """
    Sandwich the stages of a lambda schedule between stages that switch the
    electrostatic embedding of an end-states QM engine off and on, so that the
    existing stages use mechanical embedding. The schedule is updated in place.

    The prepended stage scales the 'embed' lever of the 'qmff' force from one
    to zero, so lambda = 0 is the reference state with electrostatic embedding.
    The appended stage does the reverse for the perturbed state, so lambda = 1 is the perturbed
    state with electrostatic embedding. The 'embed' lever is zero in the
    existing stages, and all other levers are held at their initial and final
    values in the prepended and appended stages. Each of the two stages takes
    a third of the lambda range, whatever the stages of the schedule, so the
    stages line up between a schedule and the schedules of its molecules.

    Parameters
    ----------

    schedule : sire.cas.LambdaSchedule
        The lambda schedule to update.

    off_stage : str, optional, default="embedding_off"
        The name of the prepended stage.

    on_stage : str, optional, default="embedding_on"
        The name of the appended stage.
    """

    for stage in schedule.get_stages():
        schedule.set_equation(stage=stage, force="qmff", lever="embed", equation=0)

    weight = sum(schedule.get_stage_weights()) or 1.0

    schedule.prepend_stage(off_stage, schedule.initial(), weight)
    schedule.append_stage(on_stage, schedule.final(), weight)

    lam = schedule.lam()

    schedule.set_equation(
        stage=off_stage, force="qmff", lever="embed", equation=1 - lam
    )
    schedule.set_equation(stage=on_stage, force="qmff", lever="embed", equation=lam)


def _configure_engine(engine, mols, qm_atoms, mm1_to_qm, mm1_to_mm2, bond_lengths, map):
    """
    Internal helper function to configure a QM engine ready for dynamics.

    Parameters
    ----------

    engine: sire.legacy.QM.Engine
        The QM engine to configure.

    mols: sire.legacy.System.System
        The Sire system containing the QM atoms.

    qm_atoms: [sire.legacy.Mol.AtomIdx]
        A list of QM atoms.

    mm1_to_qm: {sire.legacy.Mol.AtomIdx: sire.legacy.Mol.AtomIdx}
        A dictionary with link atoms as keys and QM atoms as values.

    mm1_to_mm2: {sire.legacy.Mol.AtomIdx: [sire.legacy.Mol.AtomIdx]}
        A dictionary with link atoms as keys and a list of MM atoms as values.

    bond_lengths: {sire.legacy.Mol.AtomIdx: float}
        A dictionary with link atoms as keys and bond lengths as values.

    map: sire.legacy.Base.PropertyMap
        The property map for the system.

    Returns
    -------

    engine: sire.legacy.Convert.PyQMEngine
        The configured QM engine.
    """

    # Work out the indices of the QM atoms.
    try:
        idxs = mols.atoms().find(qm_atoms)
        engine.set_atoms(idxs)
    except:
        raise Exception("Unable to set atom indices for the QM region.")

    # Work out the atomic numbers of the QM atoms.
    try:
        elem_prop = map["element"]
        numbers = [atom.property(f"{elem_prop}").num_protons() for atom in qm_atoms]
        engine.set_numbers(numbers)
    except:
        raise Exception("Unable to set atomic numbers for the QM region.")

    # Work out the atomic charge for all atoms in the system.
    try:
        charge_prop = map["charge"]
        charges = [atom.property(f"{charge_prop}").value() for atom in mols.atoms()]
        engine.set_charges(charges)
    except:
        raise Exception("Unable to set atomic charges for the system.")

    engine.set_coulomb_scales(*_get_coulomb_scales(mols, qm_atoms, map))

    # Set the link atom information.
    try:
        engine.set_link_atoms(mm1_to_qm, mm1_to_mm2, bond_lengths)
    except:
        raise Exception("Unable to set link atom information.")

    return engine
