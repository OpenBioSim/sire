# SPDX-License-Identifier: MIT

__all__ = ["add_embedding_stages", "create_engine", "emle", "zero_charge"]

from .. import use_new_api as _use_new_api

_use_new_api()

from ..legacy import Convert as _Convert

from ._emle import emle
from ._utils import _add_embedding_stages as add_embedding_stages
from ._utils import _zero_charge as zero_charge


def create_engine(
    mols,
    qm_atoms,
    py_object,
    callback=None,
    cutoff="7.5A",
    neighbour_list_frequency=0,
    mechanical_embedding=False,
    redistribute_charge=True,
    switch_width=0.2,
    gpu_resident=False,
    cuda_graph=False,
    max_mm_atoms=None,
    interpolate="mm_ml",
    map=None,
    _engine_class=None,
):
    """
    Create a QM engine to that can be used for QM/MM simulations with sire.mol.dynamics.

    Parameters
    ----------

    mols : sire.system.System
        The molecular system.

    qm_atoms : str, int, list, molecule view/collection etc.
        Any valid search string, atom index, list of atom indicies,
        or molecule view/container that can be used to select
        qm_atoms from 'mols'.

    py_object : object
        The Python object that will contains the callback for the QM calculation.
        This can be a class instance with a "callback" method, or a callable.

    callback : str, optional, default=None
        The name of the callback. If None, then the py_object is assumed to
        be a callable, i.e. it is itself the callback. The callback should
        take the following arguments:
            - numbers_qm: A list of atomic numbers for the atoms in the QM region.
            - charges_mm: A list of the MM charges in mod electron charge.
            - xyz_qm: A list of positions for the atoms in the QM region in Angstrom.
            - xyz_mm: A list of positions for the atoms in the MM region in Angstrom.
            - cell: The cell vectors in Angstrom, or None for non-periodic systems.
            - idx_mm: The indices of the MM atoms (optional).
        In addition, it should return a tuple containing the following:
            - energy: The QM energy in kJ/mol.
            - forces_qm: A list of forces on the atoms in the QM region in kJ/mol/nm.
            - forces_mm: A list of forces on the atoms in the MM region in kJ/mol/nm.
            - dE_dq: The gradient of the energy with respect to the MM charges
              in kJ/mol/e (optional), for the forces from the switching function.

    cutoff : str or sire.legacy.Units.GeneralUnit, optional, default="7.5A"
        The cutoff to use for the QM/MM calculation.

    neighbour_list_frequency : int, optional, default=0
        The frequency with which to update the neighbour list. A value of
        zero means that no neighbour list will be used.

    mechanical_embedding: bool, optional, default=False
        Whether to use mechanical embedding. If True, then electrostatics will
        be computed at the MM level by OpenMM. Note that the signature of the
        callback does not change when mechanical embedding is used, i.e. it will
        take an empty lists for the MM charges and positions and return an empty
        list of forces for the MM region. With electrostatic embedding, the QM
        atoms also keep their MM charges, so that OpenMM computes their
        electrostatic interactions with the MM atoms at all ranges, e.g. with
        PME. The Coulomb interactions between the MM charges of the QM atoms
        and the switched MM charges passed to the callback, excluded and scaled
        as in the MM force, are subtracted, so that the callback's embedding
        energy replaces them within the cutoff.

    redistribute_charge : bool
        Whether to redistribute charge of the QM atoms to ensure that the total
        charge of the QM region is an integer. If the QM region is a an entire
        molecule, then the charge on each atom is shifted so that the total
        charge is an integer. Alternatively, when the QM region is part of a
        molecule, the excess charge is redistributed over the MM atoms within
        the residues of the QM region.

    switch_width : float, optional, default=0.2
        The width of the switching region as a fraction of the cutoff (0 to 1).
        A quintic switching function is applied to the MM charges over the last
        ``switch_width * cutoff`` angstroms before the cutoff, smoothly scaling
        them to zero. Set to 0 or None to disable switching (not recommended
        for production MD with charged ML regions).

    gpu_resident : bool, optional, default=False
        Whether to evaluate the callback on GPU-resident data with the OpenMM
        CUDA platform, avoiding copies between the GPU and host. This requires
        a Linux version of Sire built with the OpenMM CUDA platform. The
        callback is called as callback(numbers, charges_mm, xyz_qm, xyz_mm, cell)
        with torch tensors on the GPU: the atomic numbers, the MM charges, the
        QM and MM positions in Angstrom and the cell vectors in Angstrom, or
        None for non-periodic systems. A fixed number of the MM atoms nearest
        the QM region are passed (none with mechanical embedding), set by
        'max_mm_atoms', re-imaged about the centre of the QM region, with their
        charges scaled by the switching function and zero beyond the cutoff.
        With 'neighbour_list_frequency', they are chosen from a list of the
        1.5 * 'max_mm_atoms' MM atoms nearest the QM region, updated every
        'neighbour_list_frequency' calls, rather than from all of them. MM atoms
        outside the list that come within the cutoff before the next update
        interact with the QM region at the MM level. The callback should return
        the energy in kJ/mol, the QM and MM forces in kJ/mol/nm and, optionally,
        the gradient of the energy with respect to the MM charges in kJ/mol/e,
        as torch tensors.

        On its own this gives little speed-up, since the model usually
        dominates. The gain comes with a capturable model and 'cuda_graph',
        and is largest when OpenMM shares PyTorch's CUDA context, i.e. with
        SIRE_SHARED_CUDA_CONTEXT=1 set before importing Sire.

    cuda_graph : bool, optional, default=False
        Whether to capture the GPU-resident callback in a CUDA graph, which
        removes most of the per-call overhead. The callback must be
        capturable, i.e. have no host synchronisation or data-dependent shapes.

    max_mm_atoms : int, optional, default=None
        The number of MM atoms passed to the GPU-resident callback with
        electrostatic embedding. If None, it is set from the number within the
        cutoff on the first call, plus 25%. Every 100 calls, it is increased if
        the most within the cutoff so far is close to it, and the CUDA graph is
        recaptured. MM atoms within the cutoff that don't fit interact with the
        QM region at the MM level, with a warning when it is increased.

    interpolate : str, optional, default="mm_ml"
        How the QM energy is interpolated with lambda. With "mm_ml", the
        QM atoms are interpolated from MM at lambda = 0 to QM at lambda = 1.
        With "end_states", 'qm_atoms' must be in a single perturbable molecule,
        and the energy is (1 - lambda) * E_0 + lambda * E_1, where E_0 and
        E_1 are the ML energies of the two end states. The MM intramolecular
        terms between real QM atoms are removed in each end state, keeping those
        that hold the ghost atoms in place. If 'qm_atoms' is part of the
        molecule, link atoms are added as for "mm_ml", and the atoms bonded
        across the boundary must be real, with the same element, in both end
        states. This requires 'gpu_resident'. The
        callback is passed both end states as a batch: atomic numbers with
        shape (2, N), zero for ghost atoms, which the model must ignore, the MM
        charges of each end state, e.g. of alchemical ions, with shape (2, M),
        QM positions with shape (2, N, 3) and MM positions with shape (2, M, 3),
        where M is zero with mechanical embedding. The MM charges of each end
        state are used throughout, so the charges of other atoms should be held
        at their end-state values while the embedding is on, as they are by
        sire.qm.add_embedding_stages. It should return the energy of
        each end state in kJ/mol, differentiable with respect to the positions
        and the MM charges, rather than forces: either the in vacuo energies,
        with shape (2,), or the in vacuo energies followed by one or more rows
        of embedding energies, with shape (K, 2).
        The embedding energies, less the Coulomb interactions that they replace,
        are scaled by the 'embed' lever of the 'qmff' force. This is zero by
        default, i.e. mechanical embedding, so use sire.qm.add_embedding_stages
        to switch the embedding on at the end states. The callback is also called
        once per element with a single atom at the origin and no MM atoms, and
        the sum of these energies over each end state's real atoms is subtracted
        from its energy. This keeps the energy small enough for OpenMM's single
        precision energy buffer, and only shifts the free energy by a constant
        that depends on the composition, which cancels between the legs of a
        free energy cycle. Lambda is set by the 'ml' lever of the 'qmff' force.

    Returns
    -------

    engine : sire.legacy.Convert._SireOpenMM.PyQMEngine
        The QM engine.
    """

    from ..base import create_map as _create_map
    from ..mol import selection_to_atoms as _selection_to_atoms
    from ..system import System as _System
    from ..legacy import Units as _Units
    from ..units import angstrom as _angstrom
    from .. import u as _u

    if not isinstance(mols, _System):
        raise TypeError("mols must be a of type 'sire.System'")

    # Clone the system.
    mols = mols.clone()

    try:
        qm_atoms = _selection_to_atoms(mols, qm_atoms)
    except:
        raise ValueError("Unable to select 'qm_atoms' from 'mols'")

    if callback is not None:
        if not isinstance(callback, str):
            raise TypeError("'callback' must be of type 'str'")
        if not hasattr(py_object, callback):
            raise ValueError(f"'py_object' does not have a method called '{callback}'.")
    else:
        callback = ""

    if not isinstance(cutoff, (str, _Units.GeneralUnit)):
        raise TypeError(
            "cutoff must be of type 'str' or 'sire.legacy.Units.GeneralUnit'"
        )

    if isinstance(cutoff, str):
        try:
            cutoff = _u(cutoff)
        except:
            raise ValueError("Unable to parse cutoff as a GeneralUnit")

    if not cutoff.has_same_units(_angstrom):
        raise ValueError("'cutoff' must be in units of length")

    if not isinstance(neighbour_list_frequency, int):
        raise TypeError("'neighbour_list_frequency' must be of type 'int'")

    if neighbour_list_frequency < 0:
        raise ValueError("'neighbour_list_frequency' must be >= 0")

    if not isinstance(mechanical_embedding, bool):
        raise TypeError("'mechanical_embedding' must be of type 'bool'")

    if not isinstance(redistribute_charge, bool):
        raise TypeError("'redistribute_charge' must be of type 'bool'")

    if switch_width is None:
        switch_width = 0.0
    if not isinstance(switch_width, (int, float)):
        raise TypeError("'switch_width' must be of type 'int' or 'float'")
    switch_width = float(switch_width)
    if switch_width < 0.0 or switch_width > 1.0:
        raise ValueError("'switch_width' must be between 0 and 1")
    use_switch = switch_width > 0.0

    if map is not None:
        if not isinstance(map, dict):
            raise TypeError("'map' must be of type 'dict'")
    map = _create_map(map)

    if interpolate not in ("mm_ml", "end_states"):
        raise ValueError("'interpolate' must be 'mm_ml' or 'end_states'")

    is_end_states = interpolate == "end_states"

    if is_end_states:
        qm_mols = qm_atoms.molecules()

        if len(qm_mols) != 1 or not qm_mols[0].has_property(map["is_perturbable"]):
            raise ValueError(
                "With 'interpolate=\"end_states\"', 'qm_atoms' must be in a single "
                "perturbable molecule."
            )

        if not gpu_resident:
            raise ValueError("'interpolate=\"end_states\"' requires 'gpu_resident'")
    else:
        for mol in qm_atoms.molecules():
            if mol.has_property(map["is_perturbable"]):
                raise ValueError(
                    "'qm_atoms' can't be in a perturbable molecule with "
                    "'interpolate=\"mm_ml\"', since the QM/MM interpolation is "
                    "set up with a perturbable molecule. Use "
                    "'interpolate=\"end_states\"' to interpolate between the ML "
                    "energies of its end states."
                )

    if not isinstance(gpu_resident, bool):
        raise TypeError("'gpu_resident' must be of type 'bool'")

    if not isinstance(cuda_graph, bool):
        raise TypeError("'cuda_graph' must be of type 'bool'")

    if cuda_graph and not gpu_resident:
        raise ValueError("'cuda_graph' requires 'gpu_resident'")

    if max_mm_atoms is not None:
        if not isinstance(max_mm_atoms, int) or isinstance(max_mm_atoms, bool):
            raise TypeError("'max_mm_atoms' must be of type 'int'")
        if max_mm_atoms < 1:
            raise ValueError("'max_mm_atoms' must be >= 1")
        if not gpu_resident or mechanical_embedding:
            raise ValueError(
                "'max_mm_atoms' requires 'gpu_resident' and electrostatic embedding"
            )

    if gpu_resident:
        if neighbour_list_frequency > 0 and mechanical_embedding:
            import warnings as _warnings

            _warnings.warn(
                "'neighbour_list_frequency' is ignored with 'gpu_resident' and "
                "mechanical embedding, since no MM atoms are passed to the callback."
            )

        from ._gpu_resident import GpuResidentCallback

        py_object = GpuResidentCallback(
            getattr(py_object, callback) if callback else py_object,
            cuda_graph=cuda_graph,
            max_mm_atoms=max_mm_atoms,
            neighbour_list_frequency=neighbour_list_frequency,
        )
        callback = ""

    # Create the QM engine.
    if _engine_class is None:
        _engine_class = _Convert.PyQMEngine

    engine = _engine_class(
        py_object,
        callback,
        cutoff,
        neighbour_list_frequency,
        mechanical_embedding,
    )
    engine.set_is_gpu_resident(gpu_resident)

    # Configure the switching function.
    engine.set_switch_width(switch_width)
    engine.set_use_switch(use_switch)

    from ._utils import (
        _check_charge,
        _create_qm_mol_to_atoms,
        _configure_engine,
        _create_merged_mols,
        _get_coulomb_scales,
        _get_link_atoms,
    )

    if is_end_states:
        from ._utils import _check_end_state_boundary, _create_end_state_mol
        from ..morph import link_to_perturbed as _link_to_perturbed
        from ..morph import link_to_reference as _link_to_reference

        qm_idxs = mols.atoms().find(qm_atoms)
        qm_mol_idxs = [atom.index().value() for atom in qm_atoms]

        _check_end_state_boundary(qm_mols[0], qm_mol_idxs, map)

        for state in ("0", "1"):
            _check_charge(
                mols,
                _selection_to_atoms(mols, qm_idxs),
                map,
                redistribute_charge,
                state=state,
            )

        mol = _create_end_state_mol(mols[qm_mols[0].number()], qm_mol_idxs, map)

        # Find the link atoms in each end state, finishing with the reference
        # state, which the molecule is linked to.
        link_atoms = []
        for link in (_link_to_perturbed, _link_to_reference):
            mols.update(link(mol))
            qm_atoms = _selection_to_atoms(mols, qm_idxs)
            if len(qm_atoms) == mol.num_atoms():
                link_atoms.append(({}, {}, {}, []))
            else:
                link_atoms.append(
                    _get_link_atoms(mols, _create_qm_mol_to_atoms(qm_atoms), map)
                )

        mm1_to_qm, mm1_to_mm2, scale_factors0, _ = link_atoms[1]
        scale_factors1 = link_atoms[0][2]

        if link_atoms[0][:2] != link_atoms[1][:2]:
            raise ValueError(
                "The bonds between the QM region and the rest of the molecule "
                "differ between the end states."
            )

        numbers0 = [atom.property(map["element0"]).num_protons() for atom in qm_atoms]
        numbers1 = [atom.property(map["element1"]).num_protons() for atom in qm_atoms]

        # The MM charges of each end state, e.g. of alchemical ions.
        charges0, charges1 = [], []
        for m in mols.molecules():
            if m.has_property(map["is_perturbable"]):
                names = (map["charge0"], map["charge1"])
            else:
                names = (map["charge"], map["charge"])
            for charges, name in zip((charges0, charges1), names):
                charges.extend(q.value() for q in m.property(name).to_list())

        engine.set_atoms(mols.atoms().find(qm_atoms))
        engine.set_numbers(numbers0)
        engine.set_charges(charges0)
        engine.set_charges1(charges1)
        engine.set_link_atoms(mm1_to_qm, mm1_to_mm2, scale_factors0)
        engine.set_coulomb_scales(*_get_coulomb_scales(mols, qm_atoms, map, "0"))
        engine.set_is_end_states(True)

        py_object.configure(engine, mm1_to_qm, mm1_to_mm2, scale_factors0)
        py_object.configure_end_states(
            numbers0,
            numbers1,
            scale_factors1,
            _get_coulomb_scales(mols, qm_atoms, map, "1"),
        )

        engine._mols = mols

        return mols, engine

    # Check that the charge of the QM region is integer valued.
    qm_idxs = mols.atoms().find(qm_atoms)
    _check_charge(mols, qm_atoms, map, redistribute_charge)

    # Re-select the QM atoms, so that the merged molecule has the redistributed charges.
    qm_atoms = _selection_to_atoms(mols, qm_idxs)

    # Get the mapping between molecule numbers and QM atoms.
    qm_mol_to_atoms = _create_qm_mol_to_atoms(qm_atoms)

    # Get link atom information.
    mm1_to_qm, mm1_to_mm2, bond_scale_factors, _ = _get_link_atoms(
        mols, qm_mol_to_atoms, map
    )

    # Configure the engine.
    engine = _configure_engine(
        engine, mols, qm_atoms, mm1_to_qm, mm1_to_mm2, bond_scale_factors, map
    )

    if gpu_resident:
        py_object.configure(engine, mm1_to_qm, mm1_to_mm2, bond_scale_factors)

    # Create the merged molecule.
    qm_mols = _create_merged_mols(qm_mol_to_atoms, map)

    # Update the molecule in the system.
    mols.update(qm_mols)

    # Bind the system as a private attribute of the engine.
    engine._mols = mols

    return mols, engine
