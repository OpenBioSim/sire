__all__ = ["GpuResidentCallback", "emle_callback", "emle_end_states_callback"]

_HARTREE_TO_KJ_PER_MOL = 2625.499639479

# The offset of the virtual point charges either side of the MM2 atoms, in
# Angstrom, matching the host implementation.
_VIRTUAL_PC_DELTA = 0.01

# The per-context tensors created by GpuResidentCallback._setup.
_STATE = (
    "_xyz_qm",
    "_xyz_mm",
    "_charges_mm",
    "_cell",
    "_forces_qm",
    "_forces_mm",
    "_energy",
    "_weights",
    "_offsets",
    "_channel_energies",
    "_charges_ext",
    "_link_tensors",
    "_link_scales",
    "_numbers_tensor",
    "_mm_groups",
)


class _CudaArray:
    """Expose a raw device pointer through the CUDA array interface."""

    def __init__(self, pointer, shape, typestr):
        self.__cuda_array_interface__ = {
            "shape": shape,
            "typestr": typestr,
            "data": (pointer, False),
            "version": 3,
        }


def _minimum_image(delta, cell):
    import torch

    if cell is None:
        return delta
    # Closed-form inverse: LU routines are slow for 3x3 matrices.
    a, b, c = cell[0], cell[1], cell[2]
    bc = torch.linalg.cross(b, c)
    inv_cell = torch.stack(
        (bc, torch.linalg.cross(c, a), torch.linalg.cross(a, b)), dim=1
    ) / torch.dot(a, bc)
    frac = torch.matmul(delta, inv_cell)
    return delta - torch.matmul(torch.round(frac), cell)


class GpuResidentCallback:
    """
    Run a Torch callback on OpenMM's device buffers, handling link atoms and
    optional CUDA graph capture. See sire.qm.create_engine for the signature.
    """

    _num_warmup = 3

    def __init__(self, func, cuda_graph=False):
        import inspect

        self._func = func
        self._cuda_graph = cuda_graph
        try:
            self._pass_groups = "mm_groups" in inspect.signature(func).parameters
        except (TypeError, ValueError):
            self._pass_groups = False
        self._groups = None
        self._numbers = None
        self._is_mechanical = False
        self._links = None
        self._check_box = False
        self._states = {}
        self._stream = None
        self._end_state_numbers = None

    def configure_end_states(self, numbers0, numbers1, scale_factors1=None):
        """
        Evaluate the callback for both end states of a perturbable molecule in
        one batch, with these atomic numbers (zero for ghost atoms). This must
        follow configure, whose link atom scale factors are those of the
        reference state, and 'scale_factors1' are those of the perturbed state.
        """
        links = [1] * len(self._links["qm1"]) if self._links is not None else []
        self._end_state_numbers = [list(numbers0) + links, list(numbers1) + links]

        if self._links is not None:
            mm1s = sorted(scale_factors1.keys())
            self._links["scale1"] = [scale_factors1[mm1] for mm1 in mm1s]

        self._states = {}

    def configure(self, engine, mm1_to_qm, mm1_to_mm2, scale_factors):
        """Store the QM region from the engine, and the link atom information."""
        from ..units import angstrom

        self._numbers = list(engine.get_numbers())
        self._is_mechanical = engine.get_is_mechanical()
        self._cutoff = engine.get_cutoff().to(angstrom)
        self._check_box = not self._is_mechanical

        atoms = list(engine.get_atoms())

        # The group of each MM atom, in the order the MM atoms are gathered, i.e.
        # all non-QM atoms, excluding restraint anchors, renumbered from zero.
        groups = list(engine.get_groups())
        if groups:
            qm = set(atoms)
            renumber = {}
            self._groups = [
                renumber.setdefault(group, len(renumber))
                for i, group in enumerate(groups)
                if i not in qm
            ]
        else:
            self._groups = None

        if len(mm1_to_qm) == 0:
            self._links = None
        else:
            import bisect

            sorted_atoms = sorted(atoms)
            qm_slot = {atom: i for i, atom in enumerate(atoms)}

            # The MM atoms are all of the other particles, in order.
            def mm_slot(atom):
                return atom - bisect.bisect_left(sorted_atoms, atom)

            mm1s = sorted(mm1_to_qm.keys())
            pairs = [
                (mm1, mm2)
                for mm1 in sorted(mm1_to_mm2.keys())
                for mm2 in mm1_to_mm2[mm1]
            ]

            self._links = {
                "qm1": [qm_slot[mm1_to_qm[mm1]] for mm1 in mm1s],
                "mm1": [mm_slot(mm1) for mm1 in mm1s],
                "scale": [scale_factors[mm1] for mm1 in mm1s],
                "pair_mm1": [mm_slot(mm1) for mm1, _ in pairs],
                "pair_mm2": [mm_slot(mm2) for _, mm2 in pairs],
                "pair_count": [len(mm1_to_mm2[mm1]) for mm1, _ in pairs],
            }

            # Each link's MM1 and MM2 atoms form their own group, since the host
            # engines handle them separately from their residues.
            if self._groups is not None:
                group = len(renumber)
                for mm1 in sorted(mm1_to_mm2.keys()):
                    for atom in [mm1] + list(mm1_to_mm2[mm1]):
                        self._groups[mm_slot(atom)] = group
                    group += 1
                renumber = {}
                self._groups = [
                    renumber.setdefault(g, len(renumber)) for g in self._groups
                ]

        self._states = {}

    def release(self, stream=None):
        """Release the CUDA graph and tensors for a context's stream, or all if None."""
        self._states = {
            key: state
            for key, state in self._states.items()
            if stream is not None and state["stream"] != stream
        }
        if stream is None or stream == self._stream:
            self._stream = None
            for name in _STATE:
                self.__dict__.pop(name, None)

    def _setup(
        self,
        xyz_qm,
        xyz_mm,
        charges_mm,
        cell,
        forces_qm,
        forces_mm,
        energy,
        weights,
        num_qm,
        num_mm,
        num_weights,
    ):
        import torch

        self._xyz_qm = torch.as_tensor(_CudaArray(xyz_qm, (num_qm, 3), "<f8"))
        device = self._xyz_qm.device
        # A null cell means that the system isn't periodic.
        self._cell = torch.as_tensor(_CudaArray(cell, (3, 3), "<f8")) if cell else None
        self._forces_qm = torch.as_tensor(_CudaArray(forces_qm, (num_qm, 3), "<f8"))
        self._energy = torch.as_tensor(_CudaArray(energy, (1,), "<f8"))
        # The (ml, embed) lambda weights, updated on the device before each call.
        self._weights = torch.as_tensor(_CudaArray(weights, (num_weights,), "<f8"))

        # An end-states engine has a row of MM charges for each end state.
        charges_shape = (num_mm,) if self._end_state_numbers is None else (2, num_mm)

        if num_mm > 0:
            self._xyz_mm = torch.as_tensor(_CudaArray(xyz_mm, (num_mm, 3), "<f8"))
            self._charges_mm = torch.as_tensor(
                _CudaArray(charges_mm, charges_shape, "<f8")
            )
            self._forces_mm = torch.as_tensor(_CudaArray(forces_mm, (num_mm, 3), "<f8"))
        else:
            self._xyz_mm = torch.zeros((0, 3), dtype=torch.float64, device=device)
            self._charges_mm = torch.zeros(
                charges_shape, dtype=torch.float64, device=device
            )
            self._forces_mm = torch.zeros((0, 3), dtype=torch.float64, device=device)

        numbers = list(self._numbers)

        if self._links is not None:
            links = {
                k: torch.tensor(
                    v,
                    device=device,
                    dtype=torch.float64 if k.startswith("scale") else torch.int64,
                )
                for k, v in self._links.items()
            }
            self._link_tensors = links
            numbers += [1] * len(self._links["qm1"])

            # The scale factors of each end state, or of the QM region.
            self._link_scales = [links["scale"]]
            if "scale1" in links:
                self._link_scales.append(links["scale1"])

            # Move the charge of each MM1 atom to its MM2 atoms, with a pair of
            # virtual point charges either side of each MM2 atom. An end-states
            # engine has a row of charges for each end state.
            frac = self._charges_mm[..., links["pair_mm1"]] / links["pair_count"]
            charges = self._charges_mm.clone()
            charges[..., links["mm1"]] = 0.0
            charges.index_add_(-1, links["pair_mm2"], frac)
            self._charges_ext = torch.cat([charges, -frac, frac], dim=-1)

        if self._end_state_numbers is not None:
            numbers = self._end_state_numbers
            self._offsets = self._reference_energies(device)
            self._channel_energies = torch.zeros(
                (2, 2), dtype=torch.float64, device=device
            )

        self._numbers_tensor = torch.tensor(numbers, dtype=torch.int64, device=device)

        # Each virtual point charge takes the group of its link.
        self._mm_groups = None
        if self._groups is not None and len(self._groups) == num_mm:
            groups = torch.tensor(self._groups, dtype=torch.int64, device=device)
            if self._links is not None:
                pair_groups = groups[self._link_tensors["pair_mm2"]]
                groups = torch.cat([groups, pair_groups, pair_groups])
            self._mm_groups = groups

        if self._check_box and self._cell is not None:
            self._check_box = False
            self._warn_if_box_too_small()

    def _reference_energies(self, device):
        """
        Return the energy of the isolated real atoms of each end state. This is
        subtracted so that the energy added to OpenMM's buffer, which is float32
        in single precision, is small. It only depends on the composition, so it
        cancels between the legs of a free energy cycle.
        """
        import torch

        elements = sorted({z for numbers in self._end_state_numbers for z in numbers})

        empty_q = torch.zeros((2, 0), dtype=torch.float64, device=device)
        empty_xyz = torch.zeros((2, 0, 3), dtype=torch.float64, device=device)

        reference = {0: 0.0}

        for z in elements:
            if z > 0:
                numbers = torch.full((2, 1), z, dtype=torch.int64, device=device)
                xyz = torch.zeros((2, 1, 3), dtype=torch.float64, device=device)
                nrg = self._end_state_energies(numbers, empty_q, xyz, empty_xyz, None)
                reference[z] = nrg[0, 0].item()

        return torch.tensor(
            [sum(reference[z] for z in numbers) for numbers in self._end_state_numbers],
            dtype=torch.float64,
            device=device,
        )

    def _end_state_energies(self, numbers, charges_mm, xyz_qm, xyz_mm, mm_groups):
        """
        Return the in vacuo and embedding energies of each end state, with
        shape (2, 2). The callback returns the in vacuo energies, with shape (2,),
        or the in vacuo energies followed by the embedding terms, which are summed.
        """
        import torch

        energies = self._call(numbers, charges_mm, xyz_qm, xyz_mm, mm_groups).double()

        if energies.ndim == 1:
            energies = energies.unsqueeze(0)

        return torch.stack((energies[0], energies[1:].sum(dim=0)))

    def _combine(self, energies):
        """Weight the end-state energies by the ml and embed lambda values."""
        import torch

        lam, embed = self._weights[0], self._weights[1]
        weights = torch.stack((1.0 - lam, lam))

        return (weights * (energies[0] + embed * energies[1])).sum()

    def _warn_if_box_too_small(self):
        """Match the host engines' box check. Only run at setup, since it syncs."""
        import torch

        xyz_qm = self._xyz_qm
        if self._links is not None:
            xyz_qm, _ = self._extend(xyz_qm, self._xyz_mm, self._link_scales[0])

        cell = self._cell
        center = xyz_qm.mean(dim=0)
        extent = torch.linalg.norm(xyz_qm - center, dim=1).max().item()

        a, b, c = cell
        volume = torch.abs(torch.dot(a, torch.linalg.cross(b, c)))
        areas = torch.stack(
            [
                torch.linalg.norm(torch.linalg.cross(b, c)),
                torch.linalg.norm(torch.linalg.cross(c, a)),
                torch.linalg.norm(torch.linalg.cross(a, b)),
            ]
        )
        half_width = (0.5 * volume / areas.max()).item()

        if half_width < self._cutoff + extent:
            import warnings

            warnings.warn(
                f"The periodic box is too small for the QM/MM cutoff: half the "
                f"smallest box width ({half_width:.2f} A) is less than the cutoff "
                f"({self._cutoff:.2f} A) plus the extent of the QM region from its "
                f"centre ({extent:.2f} A). Some MM atoms within the cutoff may be "
                f"passed to the model at the wrong periodic image, which can cause "
                f"jumps in the energy. Use a larger box or a smaller cutoff."
            )

    def _extend(self, xyz_qm, xyz_mm, scale):
        """Append the link atoms, with these scale factors, and virtual point charges."""
        import torch

        links = self._link_tensors

        qm1 = xyz_qm[links["qm1"]]
        mm1 = xyz_mm[links["mm1"]]
        link = qm1 + scale.unsqueeze(1) * _minimum_image(mm1 - qm1, self._cell)

        pair_mm1 = xyz_mm[links["pair_mm1"]]
        pair_mm2 = xyz_mm[links["pair_mm2"]]
        normal = torch.nn.functional.normalize(
            _minimum_image(pair_mm2 - pair_mm1, self._cell), dim=1
        )

        return (
            torch.cat([xyz_qm, link]),
            torch.cat(
                [
                    xyz_mm,
                    pair_mm2 + _VIRTUAL_PC_DELTA * normal,
                    pair_mm2 - _VIRTUAL_PC_DELTA * normal,
                ]
            ),
        )

    def _call(self, numbers, charges, xyz_qm, xyz_mm, mm_groups):
        if self._pass_groups:
            return self._func(
                numbers, charges, xyz_qm, xyz_mm, self._cell, mm_groups=mm_groups
            )
        return self._func(numbers, charges, xyz_qm, xyz_mm, self._cell)

    def _run(self):
        import torch

        empty_xyz = self._xyz_mm[:0]
        empty_q = self._charges_mm[:0]

        if self._end_state_numbers is not None:
            xyz_qm = self._xyz_qm.detach().requires_grad_(True)
            inputs = [xyz_qm]

            # The MM positions are needed for the embedding and the link atoms.
            if self._is_mechanical and self._links is None:
                xyz_mm = empty_xyz
            else:
                xyz_mm = self._xyz_mm.detach().requires_grad_(True)
                inputs.append(xyz_mm)

            if self._links is None:
                xyz_qm_states = [xyz_qm, xyz_qm]
                xyz_mm_ext = xyz_mm
                charges = self._charges_mm
            else:
                xyz_qm_states = []
                for scale in self._link_scales:
                    xyz_qm_ext, xyz_mm_ext = self._extend(xyz_qm, xyz_mm, scale)
                    xyz_qm_states.append(xyz_qm_ext)
                charges = self._charges_ext

            mm_groups = None
            if self._is_mechanical:
                xyz_mm_ext = empty_xyz
                charges = charges[..., :0]
            elif self._mm_groups is not None:
                mm_groups = self._mm_groups.expand(2, -1)

            vac, emb = self._end_state_energies(
                self._numbers_tensor,
                charges,
                torch.stack(xyz_qm_states),
                xyz_mm_ext.expand(2, -1, -1),
                mm_groups,
            )
            energies = torch.stack((vac - self._offsets, emb))
            nrg = self._combine(energies)

            grads = torch.autograd.grad(
                nrg, inputs, allow_unused=True, materialize_grads=True
            )
            self._forces_qm.copy_(-10.0 * grads[0])
            if len(inputs) > 1:
                self._forces_mm.copy_(-10.0 * grads[1])

            self._channel_energies.copy_(energies.detach())
            nrg = nrg.detach()
        elif self._links is None:
            xyz_mm = empty_xyz if self._is_mechanical else self._xyz_mm
            charges = empty_q if self._is_mechanical else self._charges_mm
            nrg, f_qm, f_mm = self._call(
                self._numbers_tensor,
                charges,
                self._xyz_qm,
                xyz_mm,
                None if self._is_mechanical else self._mm_groups,
            )
            self._forces_qm.copy_(f_qm)
            if not self._is_mechanical:
                self._forces_mm.copy_(f_mm)
        else:
            xyz_qm = self._xyz_qm.detach().requires_grad_(True)
            xyz_mm = self._xyz_mm.detach().requires_grad_(True)
            xyz_qm_ext, xyz_mm_ext = self._extend(xyz_qm, xyz_mm, self._link_scales[0])

            if self._is_mechanical:
                nrg, f_qm, _ = self._call(
                    self._numbers_tensor,
                    empty_q,
                    xyz_qm_ext.detach(),
                    empty_xyz,
                    None,
                )
                outputs, grads = [xyz_qm_ext], [-f_qm]
            else:
                nrg, f_qm, f_mm = self._call(
                    self._numbers_tensor,
                    self._charges_ext,
                    xyz_qm_ext.detach(),
                    xyz_mm_ext.detach(),
                    self._mm_groups,
                )
                outputs, grads = [xyz_qm_ext, xyz_mm_ext], [-f_qm, -f_mm]

            g_qm, g_mm = torch.autograd.grad(
                outputs,
                [xyz_qm, xyz_mm],
                grads,
                allow_unused=True,
                materialize_grads=True,
            )
            self._forces_qm.copy_(-g_qm)
            self._forces_mm.copy_(-g_mm)

        self._energy.copy_(torch.as_tensor(nrg, device=self._xyz_qm.device).reshape(1))

    def _reuse(self):
        """
        Recompute the energy from the last end-state energies with the current
        lambda weights. Otherwise the last energy is unchanged, and is scaled by
        lambda when it is added to OpenMM's buffer.
        """
        if self._end_state_numbers is not None:
            self._energy.copy_(self._combine(self._channel_energies).reshape(1))

    def __call__(
        self,
        xyz_qm,
        xyz_mm,
        charges_mm,
        cell,
        forces_qm,
        forces_mm,
        energy,
        weights,
        num_qm,
        num_mm,
        num_weights,
        reuse,
        stream,
    ):
        import torch

        key = (
            xyz_qm,
            xyz_mm,
            charges_mm,
            cell,
            forces_qm,
            forces_mm,
            energy,
            weights,
            num_qm,
            num_mm,
            num_weights,
        )

        torch_stream = torch.cuda.ExternalStream(stream)

        with torch.cuda.stream(torch_stream):
            # Each OpenMM context has its own buffers, so cache the setup per context.
            state = self._states.get(key)
            if state is None:
                self._setup(*key)
                state = {
                    "tensors": {
                        n: self.__dict__[n] for n in _STATE if n in self.__dict__
                    },
                    "graph": None,
                    "calls": 0,
                    "stream": stream,
                }
                self._states[key] = state
            else:
                self.__dict__.update(state["tensors"])
            self._stream = stream

            # The inputs are unchanged and only the energy is needed.
            if reuse:
                self._reuse()
                return

            if state["graph"] is not None:
                state["graph"].replay()
            elif self._cuda_graph and state["calls"] >= self._num_warmup:
                # MAGMA's linear algebra can't be captured.
                previous = torch.backends.cuda.preferred_linalg_library()
                torch.backends.cuda.preferred_linalg_library("cusolver")
                graph = torch.cuda.CUDAGraph()
                try:
                    with torch.cuda.graph(
                        graph, stream=torch_stream, capture_error_mode="thread_local"
                    ):
                        self._run()
                except Exception as e:
                    import warnings

                    warnings.warn(
                        f"Unable to capture the QM callback in a CUDA graph, so it will "
                        f"run without one: {e}"
                    )
                    self._cuda_graph = False
                    self._run()
                else:
                    state["graph"] = graph
                    graph.replay()
                finally:
                    torch.backends.cuda.preferred_linalg_library(previous)
            else:
                self._run()

        state["calls"] += 1


def _preprocess_supports_groups():
    """
    Whether EMLE's preprocessing can switch the MM charges by group, warning
    if it can't.
    """
    import inspect
    from emle.models import preprocess

    supports_groups = "mm_groups" in inspect.signature(preprocess).parameters
    if not supports_groups:
        import warnings

        warnings.warn(
            "This version of emle-engine can't switch the MM charges by residue, so "
            "each MM atom is switched by its own distance from the QM region, which "
            "can cause spurious forces on molecules at the cutoff."
        )

    return supports_groups


def emle_callback(model, cutoff, switch_width):
    """
    Return a GPU-resident callback that evaluates an EMLE model, using EMLE's
    preprocessing to select and re-image the MM atoms with the given cutoff (in
    Angstrom) and switch width, by MM group if supported. A switch width of zero
    disables switching.
    """
    import torch
    from emle.models import preprocess

    supports_groups = _preprocess_supports_groups()

    param = next(model.parameters(), None)
    dtype = param.dtype if param is not None else torch.float32

    use_switch = switch_width > 0.0
    if not use_switch:
        switch_width = 1.0

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell, mm_groups=None):
        xyz_qm = xyz_qm.to(dtype).detach().requires_grad_(True)
        xyz_mm = xyz_mm.to(dtype).detach().requires_grad_(True)
        cell = None if cell is None else cell.to(dtype)

        kwargs = {"mm_groups": mm_groups} if supports_groups else {}
        qm, mm, charges = preprocess(
            numbers,
            charges_mm.to(dtype),
            xyz_qm,
            xyz_mm,
            cell,
            cutoff,
            switch_width=switch_width,
            use_switching_function=use_switch,
            **kwargs,
        )

        energy = model(
            numbers,
            charges,
            qm,
            mm,
            cell=cell,
            preprocess=False,
            use_switching_function=False,
        ).sum()

        grad_qm, grad_mm = torch.autograd.grad(energy, [xyz_qm, xyz_mm])

        # Convert from Hartree and Hartree/Angstrom to kJ/mol and kJ/mol/nm.
        return (
            _HARTREE_TO_KJ_PER_MOL * energy.double(),
            -10.0 * _HARTREE_TO_KJ_PER_MOL * grad_qm.double(),
            -10.0 * _HARTREE_TO_KJ_PER_MOL * grad_mm.double(),
        )

    return callback


def emle_end_states_callback(model, cutoff, switch_width, qm_charges):
    """
    Return a GPU-resident end-states callback that evaluates an EMLE model for
    both end states of a perturbable molecule as a batch, with the given total
    charge of each end state, switching the MM charges by group if supported.
    It returns the in vacuo, static and induced energies of each end state in
    kJ/mol, with shape (3, 2).
    """
    import torch
    from emle.models import preprocess

    supports_groups = _preprocess_supports_groups()

    param = next(model.parameters(), None)
    dtype = param.dtype if param is not None else torch.float32

    use_switch = switch_width > 0.0
    if not use_switch:
        switch_width = 1.0

    # Created on the first call, outside any CUDA graph capture.
    qm_charge = {}

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell, mm_groups=None):
        device = xyz_qm.device
        if device not in qm_charge:
            qm_charge[device] = torch.tensor(
                qm_charges, dtype=torch.int64, device=device
            )

        # EMLE marks padding atoms with -1.
        numbers = torch.where(numbers > 0, numbers, -1)
        xyz_qm = xyz_qm.to(dtype)
        xyz_mm = xyz_mm.to(dtype)
        charges_mm = charges_mm.to(dtype)
        cell = None if cell is None else cell.to(dtype)

        if xyz_mm.shape[1] > 0:
            kwargs = {"mm_groups": mm_groups} if supports_groups else {}
            xyz_qm, xyz_mm, charges_mm = preprocess(
                numbers,
                charges_mm,
                xyz_qm,
                xyz_mm,
                cell,
                cutoff,
                switch_width=switch_width,
                use_switching_function=use_switch,
                **kwargs,
            )

        energies = model(
            numbers,
            charges_mm,
            xyz_qm,
            xyz_mm,
            cell=cell,
            qm_charge=qm_charge[device],
            preprocess=False,
            use_switching_function=False,
        )

        return _HARTREE_TO_KJ_PER_MOL * energies

    return callback
