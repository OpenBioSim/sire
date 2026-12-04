# SPDX-License-Identifier: MIT

__all__ = ["emle"]

from ..legacy import Convert as _Convert


class EMLEEngine(_Convert._SireOpenMM.PyQMEngine):
    """A class to enable use of EMLE as a QM engine."""

    def get_forces(self):
        """
        Get the OpenMM forces for this engine. The first force is the actual
        EMLE force, which uses a CustomCPPForceImpl to calculate the electrostatic
        embedding force. The second is a null CustomBondForce that can be used to
        add a "lambda_emle" global parameter to a context to allow the force to be
        scaled.

        Returns
        -------

        emle_force : openmm.Force
            The EMLE force object to compute the electrostatic embedding force.

        interpolation_force : openmm.CustomBondForce
            A null CustomBondForce object that can be used to add a "lambda_emle"
            global parameter to an OpenMM context. This allows the electrostatic
            embedding force to be scaled.
        """

        from copy import deepcopy as _deepcopy
        from openmm import CustomBondForce as _CustomBondForce

        # Create a dynamics object for the QM region.
        d = self._mols["property is_perturbable"].dynamics(
            timestep="1fs",
            constraint="none",
            platform="cuda" if self.get_is_gpu_resident() else "cpu",
            qm_engine=self,
        )

        # Get the OpenMM EMLE force.
        for force in d._d._omm_mols.getSystem().getForces():
            if "QMForce" in force.getName():
                break
        emle_force = _deepcopy(force)

        # Create a null CustomBondForce to add the EMLE interpolation
        # parameter.
        interpolation_force = _CustomBondForce("0")
        interpolation_force.addGlobalParameter("lambda_emle", 1.0)

        # Return the forces.
        return emle_force, interpolation_force


class TorchEMLEEngine(_Convert._SireOpenMM.TorchQMEngine):
    """A class to enable use of EMLE as a QM engine using C++ Torch."""

    def get_forces(self):
        """
        Get the OpenMM forces for this engine. The first force is the actual
        EMLE force, which uses a CustomCPPForceImpl to calculate the electrostatic
        embedding force. The second is a null CustomBondForce that can be used to
        add a "lambda_emle" global parameter to a context to allow the force to be
        scaled.

        Returns
        -------

        emle_force : openmm.Force
            The EMLE force object to compute the electrostatic embedding force.

        interpolation_force : openmm.CustomBondForce
            A null CustomBondForce object that can be used to add a "lambda_emle"
            global parameter to an OpenMM context. This allows the electrostatic
            embedding force to be scaled.
        """

        from copy import deepcopy as _deepcopy
        from openmm import CustomBondForce as _CustomBondForce

        # Create a dynamics object for the QM region.
        d = self._mols["property is_perturbable"].dynamics(
            timestep="1fs",
            constraint="none",
            platform="cpu",
            qm_engine=self,
        )

        # Get the OpenMM EMLE force.
        for force in d._d._omm_mols.getSystem().getForces():
            if "QMForce" in force.getName():
                break
        emle_force = _deepcopy(force)

        # Create a null CustomBondForce to add the EMLE interpolation
        # parameter.
        interpolation_force = _CustomBondForce("0")
        interpolation_force.addGlobalParameter("lambda_emle", 1.0)

        # Return the forces.
        return emle_force, interpolation_force


def _get_qm_charge(calculator):
    """
    Return the QM charge of an EMLE calculator or model, which is stored on the
    EMLE model wrapped by e.g. ANI2xEMLE, or None if it can't be found.
    """
    for obj in (calculator, getattr(calculator, "_emle", None)):
        charge = getattr(obj, "_qm_charge", None)
        if charge is not None:
            return int(charge)
    return None


def emle(
    mols,
    qm_atoms,
    calculator,
    cutoff="7.5A",
    neighbour_list_frequency=0,
    redistribute_charge=True,
    switch_width=0.2,
    gpu_resident=False,
    cuda_graph=False,
    max_mm_atoms=None,
    interpolate="mm_ml",
    mechanical_embedding=False,
    map=None,
):
    """
    Create an EMLE engine object to allow QM/MM simulations using sire.mol.dynamics.

    Parameters
    ----------

    mols : sire.system.System
        The molecular system.

    qm_atoms : str, int, list, molecule view/collection etc.
        Any valid search string, atom index, list of atom indicies,
        or molecule view/container that can be used to select
        qm_atoms from 'mols'.

    calculator : emle.calculator.EMLECalculator, emle.models.EMLE
        The EMLE calculator or model to use for elecotrostatic embedding
        calculations.

    cutoff : str or sire.legacy.Units.GeneralUnit, optional, default="7.5A"
        The cutoff to use for the QM/MM calculation.

    neighbour_list_frequency : int, optional, default=0
        The frequency with which to update the neighbour list. A value of
        zero means that no neighbour list will be used.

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
        Whether to evaluate the model on GPU-resident data with the OpenMM
        CUDA platform, avoiding copies between the GPU and host. This requires
        an EMLE model, e.g. emle.models.ANI2xEMLE, and a Linux version of Sire
        built with the OpenMM CUDA platform. The MM atoms are selected with
        'cutoff' and 'switch_width', so the model doesn't need to be created
        with them, and the charge of the QM region is taken from its MM charges.

    cuda_graph : bool, optional, default=False
        Whether to capture the model in a CUDA graph when 'gpu_resident' is True,
        which removes most of the per-call overhead. The model must be
        capturable, e.g. created with 'dense_aev' or 'use_fused_ops'. The
        speed-up is largest when OpenMM shares PyTorch's CUDA context, i.e.
        with SIRE_SHARED_CUDA_CONTEXT=1 set before importing Sire.

    max_mm_atoms : int, optional, default=None
        The number of MM atoms nearest the QM region passed to the model when
        'gpu_resident' is True, as for sire.qm.create_engine. If None, it is
        set automatically, and it is increased as needed.

    interpolate : str, optional, default="mm_ml"
        How the QM energy is interpolated with lambda, as for
        sire.qm.create_engine. With "end_states", 'qm_atoms' must be in a
        single perturbable molecule and 'gpu_resident' is required. The model is
        evaluated for both end states as a batch, with the total charge of
        each end state, and its in vacuo and EMLE energies are weighted by
        the 'ml' and 'embed' levers of the 'qmff' force.

    mechanical_embedding : bool, optional, default=False
        Whether to use mechanical embedding, so that only the in vacuo energy
        of the model is used and the electrostatics are treated at the MM
        level. This requires 'interpolate="end_states"'.

    Returns
    -------

    engine : sire.qm.EMLEEngine
        The EMLE engine object.
    """

    try:
        from emle.calculator import EMLECalculator as _EMLECalculator
    except:
        raise ImportError(
            "Could not import emle. Please install emle-engine and try again."
        )

    try:
        import torch as _torch

        has_model = True
    except:
        has_model = False

    from ..base import create_map as _create_map
    from ..mol import selection_to_atoms as _selection_to_atoms
    from ..system import System as _System
    from ..legacy import Units as _Units
    from ..units import angstrom as _angstrom
    from .. import u as _u

    if not isinstance(mols, _System):
        raise TypeError("mols must be a of type 'sire.System'")

    if not isinstance(gpu_resident, bool):
        raise TypeError("'gpu_resident' must be of type 'bool'")

    if not isinstance(cuda_graph, bool):
        raise TypeError("'cuda_graph' must be of type 'bool'")

    if max_mm_atoms is not None and not gpu_resident:
        raise ValueError("'max_mm_atoms' requires 'gpu_resident'")

    if interpolate not in ("mm_ml", "end_states"):
        raise ValueError("'interpolate' must be 'mm_ml' or 'end_states'")

    if interpolate == "end_states" and not gpu_resident:
        raise ValueError("'interpolate=\"end_states\"' requires 'gpu_resident'")

    if not isinstance(mechanical_embedding, bool):
        raise TypeError("'mechanical_embedding' must be of type 'bool'")

    if mechanical_embedding and interpolate != "end_states":
        raise ValueError("'mechanical_embedding' requires 'interpolate=\"end_states\"'")

    user_map = map

    # Clone the system.
    mols = mols.clone()

    try:
        qm_atoms = _selection_to_atoms(mols, qm_atoms)
    except:
        raise ValueError("Unable to select 'qm_atoms' from 'mols'")

    if has_model:
        # EMLECalculator.
        if isinstance(calculator, _EMLECalculator):
            pass
        # EMLE model. Note that TorchScript doesn't support inheritance, so
        # we need to check whether this is a torch.nn.Module and whether it
        # has the "_is_emle" attribute, which is added to all EMLE models.
        elif isinstance(calculator, _torch.nn.Module) and hasattr(
            calculator, "_is_emle"
        ):
            pass
        else:
            raise TypeError(
                "'calculator' must be a of type 'emle.calculator.EMLECalculator' or 'emle.models.EMLE'"
            )
    else:
        if not isinstance(calculator, _EMLECalculator):
            raise TypeError(
                "'calculator' must be a of type 'emle.calculator.EMLECalculator'"
            )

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

    if interpolate == "mm_ml":
        for mol in qm_atoms.molecules():
            if mol.has_property(map["is_perturbable"]):
                raise ValueError(
                    "'qm_atoms' can't be in a perturbable molecule with "
                    "'interpolate=\"mm_ml\"', since the QM/MM interpolation is "
                    "set up with a perturbable molecule. Use "
                    "'interpolate=\"end_states\"' to interpolate between the ML "
                    "energies of its end states."
                )

    if gpu_resident:
        if not has_model or isinstance(calculator, _EMLECalculator):
            raise ValueError(
                "'gpu_resident' requires an EMLE model, e.g. emle.models.ANI2xEMLE, "
                "rather than an EMLECalculator."
            )

        from . import create_engine
        from ._gpu_resident import emle_callback, emle_end_states_callback

        is_end_states = interpolate == "end_states"

        # The element and charge properties of each end state, or of the QM atoms.
        states = ("0", "1") if is_end_states else ("",)

        # Only evaluate the networks of the QM elements, plus hydrogen for link atoms.
        if hasattr(calculator, "set_species"):
            species = {1} | {
                atom.property(map["element" + state]).num_protons()
                for atom in qm_atoms
                for state in states
            }
            species.discard(0)
            if calculator.species is not None:
                species |= set(calculator.species)
            if calculator.species is None or species != set(calculator.species):
                calculator.set_species(sorted(species))

        qm_charges = []
        for state in states:
            charge = sum(
                atom.property(map["charge" + state]).value() for atom in qm_atoms
            )
            # create_engine redistributes the charge to the nearest integer.
            if not redistribute_charge and abs(charge - round(charge)) > 1e-2:
                name = f"end state {state} of the QM region" if state else "QM region"
                raise ValueError(
                    f"The charge of the {name} ({charge:.4f} e) isn't an integer."
                )
            qm_charges.append(round(charge))

        if is_end_states:
            callback = emle_end_states_callback(calculator, qm_charges)
        else:
            callback = emle_callback(calculator, qm_charges[0])

        return create_engine(
            mols,
            qm_atoms,
            callback,
            cutoff=cutoff,
            neighbour_list_frequency=neighbour_list_frequency,
            mechanical_embedding=mechanical_embedding,
            redistribute_charge=redistribute_charge,
            switch_width=switch_width,
            gpu_resident=True,
            cuda_graph=cuda_graph,
            max_mm_atoms=max_mm_atoms,
            interpolate=interpolate,
            map=user_map,
            _engine_class=EMLEEngine,
            # TEMPORARY: models created with electrostatics="pme".
            _pme=getattr(getattr(calculator, "_emle", None), "_use_pme", False),
        )

    # Create an engine from an EMLE calculator.
    if isinstance(calculator, _EMLECalculator):
        if getattr(calculator, "_is_interpolate", False):
            raise ValueError(
                "The EMLE calculator's 'lambda_interpolate' isn't supported. Use the "
                "'lambda_value' or 'lambda_interpolate' options of 'dynamics' instead."
            )

        # Create the EMLE engine.
        engine = EMLEEngine(
            calculator,
            "_sire_callback",
            cutoff,
            neighbour_list_frequency,
            False,
        )

    # Create an engine from an EMLE model.
    else:
        import torch as _torch

        try:
            script_module = _torch.jit.script(calculator)
        except:
            raise ValueError(
                "Unable to compile the EMLE model to a TorchScript module."
            )

        # Save the script module to a file.
        module_path = calculator.__class__.__name__ + ".pt"
        _torch.jit.save(script_module, calculator.__class__.__name__ + ".pt")

        try:
            # Create the EMLE engine.
            engine = TorchEMLEEngine(
                module_path,
                cutoff,
                neighbour_list_frequency,
                False,
            )
        except Exception as e:
            raise ValueError("Unable to create a TorchEMLEEngine: " + str(e))

    # The model's charge must match the MM charges, which keep the net charge in
    # the MM force, so that it cancels in the subtracted Coulomb energy.
    model_charge = _get_qm_charge(calculator)
    charge = round(sum(atom.property(map["charge"]).value() for atom in qm_atoms))
    if model_charge is not None and model_charge != charge:
        import warnings as _warnings

        _warnings.warn(
            f"The 'qm_charge' of the EMLE calculator ({model_charge}) doesn't match "
            f"the total MM charge of the QM region ({charge})."
        )

    # Configure the switching function.
    engine.set_switch_width(switch_width)
    engine.set_use_switch(use_switch)

    from ._utils import (
        _check_charge,
        _create_qm_mol_to_atoms,
        _configure_engine,
        _create_merged_mols,
        _get_link_atoms,
    )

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

    # Create the merged molecule.
    qm_mols = _create_merged_mols(qm_mol_to_atoms, map)

    # Update the molecule in the system.
    mols.update(qm_mols)

    # Bind the system as a private attribute of the engine.
    engine._mols = mols

    return mols, engine
