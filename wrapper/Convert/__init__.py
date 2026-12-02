__all__ = [
    "sire_to_rdkit",
    "rdkit_to_sire",
    "rdkit_to_smiles",
    "rdkit_to_smarts",
    "rdkit_remove_hydrogens",
    "smiles_to_rdkit",
    "smarts_to_rdkit",
    "sire_to_openmm",
    "openmm_to_sire",
    "openmm_extract_coordinates",
    "openmm_extract_coordinates_and_velocities",
    "openmm_extract_space",
    "sire_to_gemmi",
    "gemmi_to_sire",
    "supported_formats",
    "LambdaLever",
    "PerturbableOpenMMMolecule",
    "OpenMMMetaData",
    "SOMMContext",
    "QMEngine",
    "PyQMCallback",
    "PyQMEngine",
    "TorchQMEngine",
]

import warnings as _warnings

try:
    from ._SireRDKit import (
        sire_to_rdkit,
        rdkit_to_sire,
        rdkit_to_smiles,
        rdkit_to_smarts,
        rdkit_remove_hydrogens,
        smiles_to_rdkit,
        smarts_to_rdkit,
        _register_smarts_search,
        _set_bond_order_inference_callback,
    )

    _has_rdkit = True
    _register_smarts_search()

    def _infer_bond_info_via_mdanalysis(pickle: bytes) -> bytes:
        """
        Callback registered with the C++ layer as the fallback used when
        RDKit's own determineBondOrders() fails (e.g. dummy atoms present).
        Calls the real MDAnalysis package to infer bond orders/formal
        charges, rather than keeping a derived copy of its algorithm in
        Sire's own source.
        """
        from rdkit import Chem

        mol = Chem.Mol(pickle)

        # All hydrogens are explicit. Without this, RDKit fills any missing
        # valence with implicit hydrogens and MDAnalysis sees nothing to infer.
        # The index property lets MDAnalysis restore the original atom order
        # after its pattern standardisation step, which can renumber atoms.
        for i, atom in enumerate(mol.GetAtoms()):
            if atom.GetAtomicNum() > 1:
                atom.SetNoImplicit(True)
            atom.SetIntProp("_MDAnalysis_index", i)

        mol = MDAnalysisInferrer()(mol)

        return mol.ToBinary()

    try:
        from MDAnalysis.converters.RDKitInferring import MDAnalysisInferrer

        _set_bond_order_inference_callback(_infer_bond_info_via_mdanalysis)
    except Exception:
        # MDAnalysis is an optional soft dependency - if it isn't installed,
        # simply don't register the callback. RDKit's own determineBondOrders
        # is tried first regardless and normally succeeds; this is only a
        # fallback for the rare cases (e.g. dummy atoms) where it doesn't.
        pass

except Exception as e:
    _rdkit_import_error = e

    # RDKit support is not available
    def _no_rdkit():
        print(_rdkit_import_error)
        raise ModuleNotFoundError(
            "Unable to convert to/from RDKit as it is not installed. "
            "Please install using `conda install -c conda-forge rdkit` "
            "and then re-run this script."
        )

    _has_rdkit = False

    def sire_to_rdkit(*args, **kwargs):
        _no_rdkit()

    def rdkit_to_sire(*args, **kwargs):
        _no_rdkit()

    def rdkit_to_smiles(*args, **kwargs):
        _no_rdkit()

    def rdkit_to_smarts(*args, **kwargs):
        _no_rdkit()

    def rdkit_remove_hydrogens(*args, **kwargs):
        _no_rdkit()

    def smiles_to_rdkit(*args, **kwargs):
        _no_rdkit()

    def smarts_to_rdkit(*args, **kwargs):
        _no_rdkit()


try:
    from ._SireOpenMM import sire_to_openmm_system as _sire_to_openmm_system
    from ._SireOpenMM import openmm_system_to_sire as _openmm_system_to_sire
    from ._SireOpenMM import extract_coordinates as _openmm_extract_coordinates
    from ._SireOpenMM import (
        extract_coordinates_and_velocities as _openmm_extract_coordinates_and_velocities,
    )
    from ._SireOpenMM import extract_space as _openmm_extract_space
    from ._SireOpenMM import minimise_openmm_context as _minimise_openmm_context

    from ._sommcontext import SOMMContext
    from ._perturbablemol import (
        _changed_atoms,
        _changed_bonds,
        _changed_angles,
        _changed_torsions,
        _changed_exceptions,
        _changed_constraints,
        _changed_cmaps,
        _get_lever_values,
    )

    from ._SireOpenMM import (
        LambdaLever,
        PerturbableOpenMMMolecule,
        OpenMMMetaData,
        QMEngine,
        PyQMCallback,
        PyQMEngine,
        TorchQMEngine,
    )

    from ..._pythonize import _pythonize

    _pythonize(
        [
            LambdaLever,
            PerturbableOpenMMMolecule,
            OpenMMMetaData,
            QMEngine,
            PyQMCallback,
            PyQMEngine,
            TorchQMEngine,
        ],
        delete_old=True,
    )

    PerturbableOpenMMMolecule.changed_atoms = _changed_atoms
    PerturbableOpenMMMolecule.changed_bonds = _changed_bonds
    PerturbableOpenMMMolecule.changed_angles = _changed_angles
    PerturbableOpenMMMolecule.changed_torsions = _changed_torsions
    PerturbableOpenMMMolecule.changed_exceptions = _changed_exceptions
    PerturbableOpenMMMolecule.changed_constraints = _changed_constraints
    PerturbableOpenMMMolecule.changed_cmaps = _changed_cmaps
    PerturbableOpenMMMolecule.get_lever_values = _get_lever_values

    _has_openmm = True

    def openmm_to_sire(mols, map):
        import openmm

        if type(mols) is not openmm.Context:
            raise TypeError(
                f"You can only convert an openmm.Context to sire, not a {type(mols)}."
            )

        # Need to be sure that 'mols' is an openmm.System or else
        # we will crash!
        system = mols.getSystem()

        if type(system) is not openmm.System:
            raise TypeError(
                f"You can only convert an openmm.System to sire, not a {type(system)}"
            )

        sire_mols = _openmm_system_to_sire(system, map)

        # now set the coordinates and velocities...
        # mols.getState()... state.getCoordinates()... state.getVelocities()

        return sire_mols

    def _unsupported_cupotential_constraints(system, mols, map):
        """
        Return the atoms of each constraint group that cuPotential's integrator
        can't solve at either end state. It only supports rigid three-site water,
        and one to three atoms constrained to a central atom with one length and
        one mass.
        """
        from collections import defaultdict

        import openmm

        nm = openmm.unit.nanometer
        dalton = openmm.unit.dalton

        mass = [
            system.getParticleMass(i).value_in_unit(dalton)
            for i in range(system.getNumParticles())
        ]

        # Constraint lengths at the two end states, keyed by atom pair.
        lengths = {}
        for i in range(system.getNumConstraints()):
            a, b, r = system.getConstraintParameters(i)
            if mass[a] == 0 and mass[b] == 0:
                continue
            r = r.value_in_unit(nm)
            lengths[(min(a, b), max(a, b))] = (r, r)

        try:
            pert_mols = mols.molecules("property is_perturbable")
        except Exception:
            pert_mols = []

        atoms = mols.atoms() if len(pert_mols) > 0 else None

        for mol in pert_mols:
            pert_mol = mol.perturbation().to_openmm(map=map)
            for (atom0, atom1), r0, r1 in pert_mol.changed_constraints(to_pandas=False):
                a, b = atoms.find(atom0), atoms.find(atom1)
                key = (min(a, b), max(a, b))
                # Treat a constraint that can't be matched as unsupported.
                if key not in lengths:
                    return [list(key)]
                lengths[key] = (r0, r1)

        neighbours = defaultdict(set)
        for a, b in lengths:
            neighbours[a].add(b)
            neighbours[b].add(a)

        def same(values):
            return all(abs(v - values[0]) <= 1e-8 * abs(values[0]) for v in values)

        def supported(group):
            pairs = [(a, b) for a in group for b in neighbours[a] if a < b]
            if len(group) == 3 and len(pairs) == 3:
                for state in (0, 1):
                    r = sorted(lengths[pair][state] for pair in pairs)
                    if not (same(r[:2]) or same(r[1:])):
                        return False
                return True
            centres = [a for a in group if len(neighbours[a]) == len(group) - 1]
            if not centres or len(group) > 4:
                return False
            centre = centres[0]
            outer = [a for a in group if a != centre]
            if any(len(neighbours[a]) != 1 for a in outer):
                return False
            if not same([mass[a] for a in outer]):
                return False
            for state in (0, 1):
                r = [lengths[(min(centre, a), max(centre, a))][state] for a in outer]
                if not same(r):
                    return False
            return True

        unsupported = []
        seen = set()
        for start in neighbours:
            if start in seen:
                continue
            group, stack = set(), [start]
            while stack:
                atom = stack.pop()
                if atom not in group:
                    group.add(atom)
                    stack.extend(neighbours[atom])
            seen |= group
            if not supported(group):
                unsupported.append(sorted(group))

        return unsupported

    def sire_to_openmm(mols, map):
        import openmm

        # OpenMM has system data spread over several objects.
        # The forces / parameters are in an openmm.System.
        # We create this first...
        system = openmm.System()

        # Next, we need to create an openmm.Integrator, so that we can
        # then create an openmm.Context, into which the coordinate
        # and velocity data can be placed

        from ...units import femtosecond, picosecond, kelvin, atm
        from ...move import Ensemble

        if map.specified("timestep"):
            timestep = map["timestep"].value()
        else:
            timestep = 1 * femtosecond

        if not timestep.has_same_units(femtosecond):
            raise TypeError(
                f"The timestep should be in units of time. You cannot use '{timestep}'"
            )

        timestep_in_fs = timestep.to(femtosecond)
        timestep = timestep.to(picosecond) * openmm.unit.picosecond
        map.set("timestep_in_fs", timestep_in_fs)

        ensemble = Ensemble(map=map)

        if map.specified("cutoff"):
            # we need to make sure that this is a unit
            cutoff = map["cutoff"]

            if cutoff.has_source():
                cutoff = cutoff.source()

                if cutoff.lower() == "none" or cutoff.lower().startswith("infinit"):
                    map.set("cutoff_type", "NONE")
                    map.unset("cutoff")
                elif cutoff.lower() == "auto":
                    map.unset("cutoff")
                elif cutoff != "cutoff":
                    from ... import u

                    map.set("cutoff", u(cutoff))

        if map.specified("pme_spacing"):
            spacing = map["pme_spacing"]

            if spacing.has_source():
                from ... import u

                map.set("pme_spacing", u(spacing.source()))

        if map.specified("integrator"):
            integrator = map["integrator"]

            if integrator.has_value():
                integrator = integrator.value()
            else:
                integrator = integrator.source()
        else:
            integrator = None

        if map.specified("friction"):
            friction = map["friction"].value()
        else:
            friction = 1.0 / picosecond

        friction = friction.to(1.0 / picosecond) / openmm.unit.picosecond

        if map.specified("surface_tension"):
            surface_tension = map["surface_tension"].value()
            surface_tension = surface_tension.to("bar * nanometer")
        else:
            surface_tension = None

        use_andersen = False
        temperature = None
        is_langevin_middle = False

        if isinstance(integrator, str):
            from ...options import Integrator

            integrator = Integrator.create(integrator)

            if integrator == "verlet" or integrator == "leapfrog":
                if not ensemble.is_nve():
                    raise ValueError(
                        f"You cannot use a verlet integrator with the {ensemble}"
                    )

                integrator = openmm.VerletIntegrator(timestep)

            elif integrator != "auto":
                temperature = ensemble.temperature().to(kelvin) * openmm.unit.kelvin

                if ensemble.is_nve():
                    raise ValueError(
                        f"You cannot use a {integrator} integrator "
                        f"with the ensemble {ensemble}"
                    )

                if integrator == "langevin_middle":
                    integrator = openmm.LangevinMiddleIntegrator(
                        temperature, friction, timestep
                    )
                    is_langevin_middle = True

                elif integrator == "langevin":
                    integrator = openmm.LangevinIntegrator(
                        temperature, friction, timestep
                    )

                elif integrator == "nose_hoover":
                    integrator = openmm.NoseHooverIntegrator(
                        temperature, friction, timestep
                    )

                elif integrator == "brownian":
                    integrator = openmm.BrownianIntegrator(
                        temperature, friction, timestep
                    )

                elif integrator == "andersen":
                    # use a verlet integrator and switch on the
                    # andersen thermostat with the specified frequency
                    integrator = openmm.VerletIntegrator(timestep)
                    use_andersen = True

                else:
                    raise ValueError(f"Unrecognised integrator {integrator}")

        if integrator is None:
            if ensemble.is_nve():
                integrator = openmm.VerletIntegrator(timestep)
            else:
                integrator = openmm.LangevinMiddleIntegrator(
                    ensemble.temperature().to(kelvin) * openmm.unit.kelvin,
                    friction,
                    timestep,
                )

                temperature = ensemble.temperature().to(kelvin) * openmm.unit.kelvin
                is_langevin_middle = True
        elif openmm.Integrator not in type(integrator).mro():
            raise TypeError(
                f"Cannot cast the integrator {integrator} to the correct "
                "type. It should be a string or an openmm.Integrator object"
            )

        if map.specified("constraint"):
            from ...options import Constraint

            constraint = Constraint.create(map.get_string("constraint"))

            if constraint == "auto":
                # choose the constraint based on the timestep
                if timestep_in_fs > 4:
                    # need constraint on everything
                    constraint = "bonds-not-heavy-perturbed"

                elif timestep_in_fs > 1:
                    # need it just on H bonds and angles
                    constraint = "h-bonds-not-heavy-perturbed"

                else:
                    # can get away with no constraints
                    constraint = "none"

            map.set("constraint", constraint)

        if map.specified("perturbable_constraint"):
            from ...options import PerturbableConstraint

            constraint = PerturbableConstraint.create(
                map.get_string("perturbable_constraint")
            )

            if constraint == "auto":
                # only apply the constraint to non-perturbed hydrogens
                constraint = "h-bonds-not-heavy-perturbed"

            map.set("perturbable_constraint", constraint)

        # Next, convert the sire system to an openmm system

        use_cupotential = (
            map.specified("use_cupotential")
            and map["use_cupotential"].value().as_boolean()
        )

        convert_map = map

        if use_cupotential:
            # The cuPotential plugin must be loaded so OpenMM can find its CUDA kernels.
            try:
                import nv_openmm_plugin
            except Exception as e:
                raise ImportError(
                    "cuPotential was requested, but the cuPotential OpenMM "
                    f"plugin (nv_openmm_plugin) could not be loaded: {e}"
                )

            if (
                map.specified("precision")
                and map.get_string("precision").lower() == "double"
            ):
                raise ValueError(
                    "cuPotential doesn't support double precision. Use 'mixed' "
                    "or 'single' precision."
                )

            # cuPotential only supports its own PME tolerance.
            if not map.specified("tolerance"):
                map.set("tolerance", 5e-4)

        # The cuPotential integrator and barostat replace OpenMM's when using
        # the Langevin middle integrator.
        use_cupotential_integrator = use_cupotential and is_langevin_middle

        if use_cupotential_integrator:
            openmm_integrator = integrator

            # The cuPotential integrator removes centre of mass motion itself,
            # so the CMMotionRemover must not be added to the system.
            com_frequency = 0

            if map.specified("com_reset_frequency"):
                from ...base import PropertyMap

                com_frequency = max(0, map["com_reset_frequency"].value().as_integer())
                convert_map = PropertyMap(map)
                convert_map.unset("com_reset_frequency")

            integrator = nv_openmm_plugin.LangevinMiddleIntegrator(
                temperature.value_in_unit(openmm.unit.kelvin),
                friction.value_in_unit(openmm.unit.picosecond**-1),
                timestep.value_in_unit(openmm.unit.picosecond),
                com_frequency,
            )

        # system must be an openmm.System() or else we will crash!
        openmm_metadata = _sire_to_openmm_system(system, mols, convert_map)

        if use_cupotential_integrator:
            unsupported = _unsupported_cupotential_constraints(
                system, mols, convert_map
            )

            if unsupported:
                _warnings.warn(
                    "cuPotential's integrator can't solve "
                    f"{len(unsupported)} constraint group(s), e.g. atoms "
                    f"{unsupported[0]}, since it needs the atoms constrained to a "
                    "central atom to share one length and mass at both end states. "
                    "OpenMM's integrator and barostat will be used instead, with "
                    "cuPotential's nonbonded force. For perturbed hydrogens, setting "
                    "'perturbable_constraint' to 'h_bonds_not_perturbed' avoids this."
                )
                integrator = openmm_integrator
                if com_frequency > 0:
                    system.addForce(openmm.CMMotionRemover(com_frequency))
                use_cupotential_integrator = False

        # If we want temperature controlled by an Andersen thermostat
        # then add this here
        if use_andersen:
            system.addForce(openmm.AndersenThermostat(temperature, friction))

        # If we want NPT and this is periodic then we have to
        # add the barostat to the system
        if ensemble.is_npt():
            if not system.usesPeriodicBoundaryConditions():
                raise ValueError(
                    "You cannot run a constant pressure simulation "
                    "on a system with a non-periodic space."
                )

            barostat_freq = 25

            if map.specified("barostat_frequency"):
                barostat_freq = map["barostat_frequency"].value().as_integer()

            pressure = ensemble.pressure().to(atm) * openmm.unit.atmosphere

            if surface_tension is None and use_cupotential_integrator:
                barostat = nv_openmm_plugin.MonteCarloBarostat(
                    pressure.value_in_unit(openmm.unit.bar),
                    temperature.value_in_unit(openmm.unit.kelvin),
                    barostat_freq,
                )
            elif surface_tension is not None:
                barostat = openmm.MonteCarloMembraneBarostat(
                    pressure,
                    surface_tension,
                    temperature,
                    openmm.MonteCarloMembraneBarostat.XYIsotropic,
                    openmm.MonteCarloMembraneBarostat.ZFree,
                    barostat_freq,
                )
            else:
                barostat = openmm.MonteCarloBarostat(
                    pressure, temperature, barostat_freq
                )

            system.addForce(barostat)

        platform = None

        if map.specified("platform"):
            from ...options import Platform

            desired_platform = Platform.create(map.get_string("platform"))

            # only look for the desired platform if it is not "auto"
            if desired_platform != "auto":
                platforms = []

                for i in range(0, openmm.Platform.getNumPlatforms()):
                    p = openmm.Platform.getPlatform(i)

                    if (p.getName().lower() == desired_platform.lower()) or (
                        p.getName() == "HIP" and desired_platform.lower() == "metal"
                    ):
                        platform = p
                        break
                    else:
                        platforms.append(p.getName().lower())

                if platform is None:
                    platforms = ", ".join(platforms)
                    raise ValueError(
                        f"Cannot create the openmm platform {desired_platform} "
                        "as this is not supported by this installation of "
                        f"openmm. Available platforms are [{platforms}]"
                    )

        if platform is None:
            # just find the fastest platform - this will be "metal" if that
            # is available and we are on Mac, or CUDA if CUDA works,
            # or OpenCL if OpenCL works, or CPU if nothing is left...
            import sys

            platforms = {}

            for i in range(0, openmm.Platform.getNumPlatforms()):
                p = openmm.Platform.getPlatform(i)
                platforms[p.getName().lower()] = p

            platform = None

            if sys.platform == "darwin":
                if "hip" in platforms:
                    platform = platforms["hip"]
                elif "metal" in platforms:
                    platform = platforms["metal"]

            if platform is None:
                if "cuda" in platforms:
                    platform = platforms["cuda"]

                elif "opencl" in platforms:
                    platform = platforms["opencl"]

                elif "cpu" in platforms:
                    platform = platforms["cpu"]

                elif len(platforms) > 0:
                    platform = platforms[list(platforms.keys())[0]]

            if platform is None:
                raise ValueError(
                    "This installation of openmm is broken, as there "
                    "are no available platforms!"
                )

        supported_properties = platform.getPropertyNames()

        # Passed to the context, since the platform's defaults are shared between
        # threads.
        properties = {}

        if "Precision" in supported_properties and map.specified("precision"):
            precision = map.get_string("precision")
            properties["Precision"] = precision

        if "Threads" in supported_properties and map.specified("threads"):
            try:
                threads = map["threads"].value().as_integer()
            except Exception:
                threads = map["threads"].source()

            properties["Threads"] = str(threads)

        if "DeviceIndex" in supported_properties and map.specified("device"):
            try:
                device_index = map["device"].value().as_integer()
            except Exception:
                device_index = map["device"].source()

            properties["DeviceIndex"] = str(device_index)

        if map.specified("cpu_pme") and "UseCpuPme" in supported_properties:
            usecpu = int(map["cpu_pme"].value().as_boolean())
            properties["UseCpuPme"] = str(usecpu).lower()

        if "OpenCLPlatformIndex" in supported_properties and map.specified(
            "opencl_platform_index"
        ):
            try:
                opencl_platform_index = (
                    map["opencl_platform_index"].value().as_integer()
                )
            except Exception:
                opencl_platform_index = map["opencl_platform_index"].source()

            properties["OpenCLPlatformIndex"] = str(opencl_platform_index)

        try:
            from ._sommcontext import SOMMContext

            context = SOMMContext(
                system=system,
                integrator=integrator,
                platform=platform,
                properties=properties,
                metadata=openmm_metadata,
                map=map,
            )
        except Exception as e:
            raise ValueError(
                "There was a problem creating the OpenMM context. Perhaps "
                "the platform was not supported for this system, options "
                f"or on this computer? The error message is: {e}"
            )

        return context

    def openmm_extract_coordinates(state, mols, perturbable_maps=None, map=None):
        from ...base import create_map

        map = create_map(map)

        if perturbable_maps is None:
            perturbable_maps = {}

        return _openmm_extract_coordinates(
            state=state, mols=mols, perturbable_maps=perturbable_maps, map=map
        )

    def openmm_extract_coordinates_and_velocities(
        state, mols, perturbable_maps=None, map=None
    ):
        from ...base import create_map

        map = create_map(map)

        if perturbable_maps is None:
            from ..Mol import MolNum

            perturbable_maps = {}

        return _openmm_extract_coordinates_and_velocities(
            state=state, mols=mols, perturbable_maps=perturbable_maps, map=map
        )

    def openmm_extract_space(state):
        return _openmm_extract_space(state)

    def minimise_openmm_context(
        context,
        max_iterations: int = 10000,
        tolerance: float = 10.0,
        max_restarts: int = 10,
        max_ratchets: int = 20,
        ratchet_frequency: int = 500,
        starting_k: float = 100.0,
        ratchet_scale: float = 2.0,
        max_constraint_error: float = 0.01,
        timeout: str = "300s",
    ):
        return _minimise_openmm_context(
            context,
            max_iterations=max_iterations,
            tolerance=tolerance,
            max_restarts=max_restarts,
            max_ratchets=max_ratchets,
            ratchet_frequency=ratchet_frequency,
            starting_k=starting_k,
            ratchet_scale=ratchet_scale,
            max_constraint_error=max_constraint_error,
            timeout=timeout,
        )

except Exception as e:
    _openmm_import_exception = e

    _warnings.warn(f"Unable to load the Sire OpenMM plugin: {e}")

    # OpenMM support is not available
    def _no_openmm():
        print(_openmm_import_exception)

        raise ModuleNotFoundError(
            "Unable to convert to/from OpenMM as this code hasn't been "
            "written yet. We hope to support this soon!"
        )

    _has_openmm = False

    class LambdaLever:
        def __init__(self, *args, **kwargs):
            _no_openmm()

    class PerturbableOpenMMMolecule:
        def __init__(self, *args, **kwargs):
            _no_openmm()

    class OpenMMMetaData:
        def __init__(self, *args, **kwargs):
            _no_openmm()

    class SOMMContext:
        def __init__(self, *args, **kwargs):
            _no_openmm()

    def sire_to_openmm(*args, **kwargs):
        _no_openmm()

    def openmm_to_sire(*args, **kwargs):
        _no_openmm()

    def openmm_extract_coordinates(*arg, **kwargs):
        _no_openmm()

    def openmm_extract_coordinates_and_velocities(*args, **kwargs):
        _no_openmm()

    def openmm_extract_space(*args, **kwargs):
        _no_openmm()

    def minimise_openmm_context(*args, **kwargs):
        _no_openmm()


try:
    from ._SireGemmi import (
        _sire_to_gemmi_state,
        _gemmi_state_to_sire,
        _gemmi_version,
        _register_pdbx_loader,
    )

    import gemmi as _gemmi

    def _check_gemmi_version():
        if _gemmi.__version__ != _gemmi_version:
            raise ModuleNotFoundError(
                f"Sire was compiled against gemmi {_gemmi_version}, but "
                f"gemmi {_gemmi.__version__} is installed. Please install "
                f"gemmi {_gemmi_version} to convert to/from gemmi."
            )

    def sire_to_gemmi(mols, map):
        _check_gemmi_version()
        structure = _gemmi.Structure.__new__(_gemmi.Structure)
        structure.__setstate__(_sire_to_gemmi_state(mols, map))
        return structure

    def gemmi_to_sire(mols, map):
        _check_gemmi_version()
        return _gemmi_state_to_sire(mols.__getstate__(), map)

    _has_gemmi = True
    _register_pdbx_loader()
except Exception as e:
    _gemmi_import_error = e

    # Gemmi support is not available
    def _no_gemmi():
        print(_gemmi_import_error)
        raise ModuleNotFoundError(
            "Unable to convert to/from Gemmi as it is not installed. "
            "Please install using `conda install -c conda-forge gemmi` "
            "and then re-run this script."
        )

    _has_gemmi = False

    def sire_to_gemmi(*args, **kwargs):
        _no_gemmi()

    def gemmi_to_sire(*args, **kwargs):
        _no_gemmi()


def supported_formats():
    """Return all of the formats supported by this installation"""
    f = ["sire"]

    if _has_openmm:
        f.append("openmm")

    if _has_rdkit:
        f.append("rdkit")

    if _has_gemmi:
        f.append("gemmi")

    import sys

    # BioSimSpace needs to have already been loaded
    # otherwise it can't be imported
    if "BioSimSpace" in sys.modules:
        f.append("biosimspace")

    f.sort()

    return f
