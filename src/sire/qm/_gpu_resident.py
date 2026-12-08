__all__ = ["GpuResidentCallback", "emle_callback", "emle_end_states_callback"]

_HARTREE_TO_KJ_PER_MOL = 2625.499639479

# OpenMM's Coulomb constant, in kJ/mol Angstrom / e^2, matching the host implementation.
_COULOMB_CONSTANT = 1389.3545764438198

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
    "_charges_qm",
    "_unswitched",
    "_coulomb_tensors",
    "_reaction_field",
    "_max_mm_atoms",
    "_max_mm_seen",
    "_candidates",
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
    # Broadcast rather than matmul, so that torch.compile can fuse these.
    frac = (delta.unsqueeze(-1) * inv_cell).sum(dim=-2)
    return delta - (torch.round(frac).unsqueeze(-1) * cell).sum(dim=-2)


def _distances(xyz_qm, xyz_mm, real, cell):
    """
    Re-image the MM atoms of each state about the centre of its real QM atoms.
    Returns them with their distances to the QM atoms and to the nearest real one.
    """
    import torch

    centre = (real.unsqueeze(-1) * xyz_qm).sum(dim=1) / real.sum(dim=1, keepdim=True)
    xyz_mm = centre.unsqueeze(1) + _minimum_image(xyz_mm - centre.unsqueeze(1), cell)

    # Exact distances, since cdist's exact mode is slow for many MM atoms.
    r = torch.linalg.vector_norm(xyz_mm.unsqueeze(2) - xyz_qm.unsqueeze(1), dim=-1)
    r_min = torch.where(real.unsqueeze(1) > 0, r, torch.inf).min(dim=-1).values
    return xyz_mm, r, r_min


class GpuResidentCallback:
    """
    Run a Torch callback on OpenMM's device buffers, handling link atoms and
    optional CUDA graph capture. See sire.qm.create_engine for the signature.
    """

    _num_warmup = 3

    # How often the number of MM atoms within the cutoff is checked, in calls,
    # and the headroom added when 'max_mm_atoms' is set or grown.
    _check_interval = 100
    _headroom = 1.25

    # The size of the neighbour list, relative to 'max_mm_atoms'.
    _list_factor = 1.5

    def __init__(
        self, func, cuda_graph=False, max_mm_atoms=None, neighbour_list_frequency=0
    ):
        self._func = func
        self._cuda_graph = cuda_graph
        self._list_frequency = neighbour_list_frequency
        self._initial_max_mm_atoms = max_mm_atoms
        self._numbers = None
        self._is_mechanical = False
        self._links = None
        self._check_box = False
        self._states = {}
        self._stream = None
        self._end_state_numbers = None
        self._compile_embed = True
        self._compiled_embed = None

    def configure_end_states(
        self, numbers0, numbers1, scale_factors1=None, coulomb_scales1=None
    ):
        """
        Evaluate the callback for both end states of a perturbable molecule in
        one batch, with these atomic numbers (zero for ghost atoms). This must
        follow configure, whose link atom and Coulomb scale factors are those of
        the reference state, and 'scale_factors1' and 'coulomb_scales1' are those
        of the perturbed state.
        """
        links = [1] * len(self._links["qm1"]) if self._links is not None else []
        self._end_state_numbers = [list(numbers0) + links, list(numbers1) + links]

        if self._links is not None:
            mm1s = sorted(scale_factors1.keys())
            self._links["scale1"] = [scale_factors1[mm1] for mm1 in mm1s]

        if coulomb_scales1 is not None:
            self._coulomb.append(self._coulomb_slots(*coulomb_scales1))

        self._states = {}

    def configure(self, engine, mm1_to_qm, mm1_to_mm2, scale_factors):
        """
        Store the QM region and the switching function from the engine, the
        Coulomb scale factors of the QM-MM pairs, and the link atom information.
        """
        import bisect

        from ..units import angstrom

        self._numbers = list(engine.get_numbers())
        self._is_mechanical = engine.get_is_mechanical()
        self._cutoff = engine.get_cutoff().to(angstrom)
        self._switch_width = engine.get_switch_width()
        self._use_switch = engine.get_use_switch() and self._switch_width > 0.0
        self._check_box = not self._is_mechanical

        atoms = list(engine.get_atoms())

        sorted_atoms = sorted(atoms)
        qm_slot = {atom: i for i, atom in enumerate(atoms)}

        # The MM atoms are all of the other particles, in order.
        def mm_slot(atom):
            return atom - bisect.bisect_left(sorted_atoms, atom)

        self._qm_slot = qm_slot
        self._mm_slot = mm_slot

        # The MM charges of the QM atoms in each end state, or of the QM region.
        charges = list(engine.get_charges())
        self._qm_charges = [[charges[atom] for atom in atoms]]
        charges1 = list(engine.get_charges1())
        if len(charges1) > 0:
            self._qm_charges.append([charges1[atom] for atom in atoms])

        self._coulomb = [self._coulomb_slots(*engine.get_coulomb_scales())]

        if len(mm1_to_qm) == 0:
            self._links = None
        else:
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

        self._states = {}

    def _coulomb_slots(self, qm_atoms, mm_atoms, scales):
        """Convert the Coulomb scale factors of QM-MM atom pairs to QM and MM slots."""
        return (
            [self._qm_slot[atom] for atom in qm_atoms],
            [self._mm_slot(atom) for atom in mm_atoms],
            list(scales),
        )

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
        reaction_field,
    ):
        import torch

        # The reaction field (k, c, cutoff) of the MM force, in Angstrom, or None
        # for plain Coulomb.
        self._reaction_field = reaction_field if reaction_field[2] > 0.0 else None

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
        else:
            self._charges_ext = self._charges_mm

        if not self._is_mechanical:
            self._charges_qm = torch.tensor(
                self._qm_charges, dtype=torch.float64, device=device
            )

            # The MM1 and MM2 atoms and the virtual point charges aren't switched,
            # as on the host.
            unswitched = torch.zeros(
                self._charges_ext.shape[-1], dtype=torch.bool, device=device
            )
            if self._links is not None:
                unswitched[links["mm1"]] = True
                unswitched[links["pair_mm2"]] = True
                unswitched[num_mm:] = True
            self._unswitched = unswitched

            num_ext = self._charges_ext.shape[-1]
            num_unswitched = int(unswitched.sum())
            self._max_mm_atoms = min(
                max(self._initial_max_mm_atoms or num_ext, num_unswitched), num_ext
            )
            self._max_mm_seen = torch.zeros((), dtype=torch.int64, device=device)
            self._candidates = None

            self._coulomb_tensors = [
                (
                    torch.tensor(qm, dtype=torch.int64, device=device),
                    torch.tensor(mm, dtype=torch.int64, device=device),
                    torch.tensor(scales, dtype=torch.float64, device=device),
                )
                for qm, mm, scales in self._coulomb
            ]

        if self._end_state_numbers is not None:
            numbers = self._end_state_numbers
            self._offsets = self._reference_energies(device)
            self._channel_energies = torch.zeros(
                (2, 2), dtype=torch.float64, device=device
            )

        self._numbers_tensor = torch.tensor(numbers, dtype=torch.int64, device=device)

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
                nrg = self._end_state_energies(numbers, empty_q, xyz, empty_xyz)
                reference[z] = nrg[0, 0].item()

        return torch.tensor(
            [sum(reference[z] for z in numbers) for numbers in self._end_state_numbers],
            dtype=torch.float64,
            device=device,
        )

    def _end_state_energies(self, numbers, charges_mm, xyz_qm, xyz_mm):
        """
        Return the in vacuo and embedding energies of each end state, with
        shape (2, 2). The callback returns the in vacuo energies, with shape (2,),
        or the in vacuo energies followed by the embedding terms, which are summed.
        """
        import torch

        energies = self._func(numbers, charges_mm, xyz_qm, xyz_mm, self._cell).double()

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

    def _nearest(self, xyz_qm, xyz_mm, unswitched, count):
        """
        Return the indices of the 'count' MM atoms nearest the real QM atoms of
        each state, always including the unswitched ones, and the distances of
        all of them, in single precision, which is enough to rank them.
        """
        import torch

        real = (self._numbers_tensor.reshape(xyz_qm.shape[0], -1) > 0).float()
        cell = None if self._cell is None else self._cell.float()
        r_min = _distances(xyz_qm.float(), xyz_mm.float(), real, cell)[2]
        key = torch.where(unswitched, -1.0, r_min)
        idx = torch.topk(key, count, dim=-1, largest=False, sorted=False).indices
        return idx, r_min

    def _update_neighbour_list(self, state):
        """
        Store the MM atoms nearest the QM region, which the ones passed to the
        callback are chosen from until the next update.
        """
        import math

        import torch

        num_ext = self._charges_ext.shape[-1]
        if self._max_mm_atoms >= num_ext:
            return
        count = min(math.ceil(self._list_factor * self._max_mm_atoms), num_ext)
        num_states = 1 if self._end_state_numbers is None else 2

        with torch.no_grad():
            xyz_qm, xyz_mm = self._xyz_qm, self._xyz_mm
            if self._links is None:
                xyz_qm = xyz_qm.expand(num_states, -1, -1)
            else:
                ext = [self._extend(xyz_qm, xyz_mm, s) for s in self._link_scales]
                xyz_qm, xyz_mm = torch.stack([e[0] for e in ext]), ext[0][1]
            unswitched = self._unswitched.expand(num_states, -1)
            idx, r_min = self._nearest(
                xyz_qm, xyz_mm.expand(num_states, -1, -1), unswitched, count
            )
            # The list hides the atoms beyond it from the count in _embed.
            needed = ((r_min < self._cutoff) | unswitched).sum(dim=-1).max()
            self._max_mm_seen.copy_(torch.maximum(self._max_mm_seen, needed))

        # The CUDA graph reads this buffer, so only replace it with the size.
        if self._candidates is None or self._candidates.shape != idx.shape:
            self._candidates = state["tensors"]["_candidates"] = idx
        else:
            self._candidates.copy_(idx)

    def _run_embed(self, xyz_qm, xyz_mm):
        """
        Run _embed compiled with torch.compile, which fuses its many small
        kernels, or eagerly if it can't be compiled.
        """
        if self._compile_embed:
            import torch

            if self._compiled_embed is None:
                self._compiled_embed = torch.compile(self._embed)
            try:
                return self._compiled_embed(xyz_qm, xyz_mm)
            except Exception as e:
                import warnings

                warnings.warn(
                    f"Unable to compile the QM/MM embedding, so it will run "
                    f"without torch.compile: {e}"
                )
                self._compile_embed = False

        return self._embed(xyz_qm, xyz_mm)

    def _embed(self, xyz_qm, xyz_mm):
        """
        Re-image the MM atoms about the centre of the real QM atoms of each
        state, including link atoms, and scale their charges by the switching
        function at the distance to the nearest of them, which is zero beyond
        the cutoff. 'xyz_qm' has shape (S, N, 3), for S states, and 'xyz_mm'
        includes the virtual point charges. Returns the positions and charges of
        the nearest 'max_mm_atoms' MM atoms of each state, with shapes (S, M, 3)
        and (S, M), and the Coulomb energy of each state with those atoms,
        in kJ/mol, between the MM charges of the QM atoms and the switched MM
        charges, with the pairs scaled and the reaction field applied as in the
        MM force, which the embedding replaces.
        """
        import torch

        num_states = xyz_qm.shape[0]
        num_qm = self._xyz_qm.shape[0]
        num_mm = self._xyz_mm.shape[0]
        num_ext = self._charges_ext.shape[-1]

        real = (self._numbers_tensor.reshape(num_states, -1) > 0).to(xyz_qm.dtype)
        xyz_mm = xyz_mm.expand(num_states, -1, -1)
        unswitched = self._unswitched.expand(num_states, -1)
        charges_ext = self._charges_ext.expand(num_states, -1)
        # The virtual point charges aren't in the MM force.
        charges_mm = torch.nn.functional.pad(
            self._charges_mm, (0, num_ext - num_mm)
        ).expand(num_states, -1)

        # Pass only the nearest MM atoms, always including the unswitched ones.
        # Any others within the cutoff are left to the MM force. They are chosen
        # without gradients, from the neighbour list if there is one, and only
        # the selected ones are embedded.
        idx = None
        ranked = unswitched
        if self._max_mm_atoms < num_ext:
            with torch.no_grad():
                cand = self._candidates
                if cand is None:
                    idx, r_min_all = self._nearest(
                        xyz_qm, xyz_mm, ranked, self._max_mm_atoms
                    )
                else:
                    ranked = torch.gather(unswitched, 1, cand)
                    xyz_cand = torch.gather(
                        xyz_mm, 1, cand.unsqueeze(-1).expand(-1, -1, 3)
                    )
                    idx, r_min_all = self._nearest(
                        xyz_qm, xyz_cand, ranked, self._max_mm_atoms
                    )
                    idx = torch.gather(cand, 1, idx)
            xyz_mm = torch.gather(xyz_mm, 1, idx.unsqueeze(-1).expand(-1, -1, 3))
            unswitched, charges_ext, charges_mm = (
                torch.gather(t, 1, idx) for t in (unswitched, charges_ext, charges_mm)
            )

        xyz_mm, r, r_min = _distances(xyz_qm, xyz_mm, real, self._cell)
        if idx is None:
            r_min_all = r_min

        needed = ((r_min_all < self._cutoff) | ranked).sum(dim=-1).max()
        self._max_mm_seen.copy_(torch.maximum(self._max_mm_seen, needed))

        if self._use_switch:
            r_switch = (1.0 - self._switch_width) * self._cutoff
            x = ((r_min - r_switch) / (self._cutoff - r_switch)).clamp(0.0, 1.0)
            switch = 1.0 - x**3 * (6.0 * x**2 - 15.0 * x + 10.0)
        else:
            switch = (r_min < self._cutoff).to(r_min.dtype)

        switch = torch.where(unswitched, 1.0, switch)
        charges = switch * charges_ext

        # The QM atoms' MM charges with the switched MM charges, excluding link
        # atoms and virtual point charges.
        charges_qm = self._charges_qm
        charges_mm = switch * charges_mm
        r_qm_mm = r[:, :, :num_qm]
        coulomb = (
            charges_mm.unsqueeze(-1)
            * charges_qm.unsqueeze(1)
            * self._coulomb_kernel(r_qm_mm)
        ).sum(dim=(1, 2))

        if idx is not None:
            # The position of each MM atom among the selected ones, or -1.
            local = torch.full(
                (num_states, num_ext), -1, dtype=idx.dtype, device=idx.device
            ).scatter_(
                1, idx, torch.arange(idx.shape[1], device=idx.device).expand_as(idx)
            )

        # Exceptions are scaled plain Coulomb, without the reaction field.
        corrections = []
        for i in range(num_states):
            qm, mm, scales = self._coulomb_tensors[
                min(i, len(self._coulomb_tensors) - 1)
            ]
            if idx is None:
                q_exc = charges_mm[i, mm]
            else:
                # Atoms that weren't selected have no switched charge.
                mm = local[i, mm]
                q_exc = torch.where(mm >= 0, charges_mm[i, mm.clamp(min=0)], 0.0)
                mm = mm.clamp(min=0)
            r_exc = r_qm_mm[i, mm, qm]
            corrections.append(
                (
                    charges_qm[i, qm]
                    * q_exc
                    * (scales / r_exc - self._coulomb_kernel(r_exc))
                ).sum()
            )

        coulomb = _COULOMB_CONSTANT * (coulomb + torch.stack(corrections))

        return xyz_mm, charges, coulomb

    def _coulomb_kernel(self, r):
        """The QM-MM Coulomb kernel of the MM force, with any reaction field."""
        import torch

        if self._reaction_field is None:
            return 1.0 / r
        k_rf, c_rf, cutoff_rf = self._reaction_field
        return torch.where(r < cutoff_rf, 1.0 / r + k_rf * r**2 - c_rf, 0.0)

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
            else:
                xyz_qm_states = []
                for scale in self._link_scales:
                    xyz_qm_ext, xyz_mm_ext = self._extend(xyz_qm, xyz_mm, scale)
                    xyz_qm_states.append(xyz_qm_ext)

            xyz_qm_states = torch.stack(xyz_qm_states)

            if self._is_mechanical:
                xyz_mm_states = empty_xyz.expand(2, -1, -1)
                charges = self._charges_ext[..., :0]
                coulomb = 0.0
            else:
                xyz_mm_states, charges, coulomb = self._run_embed(
                    xyz_qm_states, xyz_mm_ext
                )

            vac, emb = self._end_state_energies(
                self._numbers_tensor, charges, xyz_qm_states, xyz_mm_states
            )
            energies = torch.stack((vac - self._offsets, emb - coulomb))
            nrg = self._combine(energies)

            grads = torch.autograd.grad(
                nrg, inputs, allow_unused=True, materialize_grads=True
            )
            self._forces_qm.copy_(-10.0 * grads[0])
            if len(inputs) > 1:
                self._forces_mm.copy_(-10.0 * grads[1])

            self._channel_energies.copy_(energies.detach())
            nrg = nrg.detach()
        elif self._is_mechanical and self._links is None:
            nrg, f_qm = self._func(
                self._numbers_tensor, empty_q, self._xyz_qm, empty_xyz, self._cell
            )[:2]
            self._forces_qm.copy_(f_qm)
        else:
            xyz_qm = self._xyz_qm.detach().requires_grad_(True)
            xyz_mm = self._xyz_mm.detach().requires_grad_(True)

            if self._links is None:
                xyz_qm_ext, xyz_mm_ext = xyz_qm, xyz_mm
            else:
                xyz_qm_ext, xyz_mm_ext = self._extend(
                    xyz_qm, xyz_mm, self._link_scales[0]
                )

            if self._is_mechanical:
                nrg, f_qm = self._func(
                    self._numbers_tensor,
                    empty_q,
                    xyz_qm_ext.detach(),
                    empty_xyz,
                    self._cell,
                )[:2]
                outputs, grads = [xyz_qm_ext], [-f_qm]
            else:
                xyz_mm_emb, charges, coulomb = self._run_embed(
                    xyz_qm_ext.unsqueeze(0), xyz_mm_ext
                )
                xyz_mm_emb, charges, coulomb = xyz_mm_emb[0], charges[0], coulomb[0]

                result = self._func(
                    self._numbers_tensor,
                    charges.detach(),
                    xyz_qm_ext.detach(),
                    xyz_mm_emb.detach(),
                    self._cell,
                )
                nrg, f_qm, f_mm = result[:3]
                dE_dq = result[3] if len(result) > 3 else torch.zeros_like(charges)

                # The forces are in kJ/mol/nm and the positions in Angstrom, so the
                # gradients of the charges and the Coulomb energy are scaled by 10.
                outputs = [xyz_qm_ext, xyz_mm_emb, coulomb]
                grads = [-f_qm, -f_mm, -10.0 * torch.ones_like(coulomb)]
                # Without switching, the charges don't depend on the positions.
                if charges.requires_grad:
                    outputs.append(charges)
                    grads.append(10.0 * dE_dq)
                nrg = nrg - coulomb.detach()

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
        reaction_field,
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
            tuple(reaction_field),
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
                    "sized": False,
                    "since_check": 0,
                }
                self._states[key] = state
            else:
                self.__dict__.update(state["tensors"])
            self._stream = stream

            # The inputs are unchanged and only the energy is needed.
            if reuse:
                self._reuse()
                return

            if (
                self._list_frequency > 0
                and not self._is_mechanical
                and state["calls"] % self._list_frequency == 0
            ):
                self._update_neighbour_list(state)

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

            if not self._is_mechanical:
                state["since_check"] += 1
                if not state["sized"] or state["since_check"] >= self._check_interval:
                    self._resize(state)

    def _resize(self, state):
        """
        Set 'max_mm_atoms' from the most MM atoms within the cutoff after the
        first call, unless it was given, and grow it when that approaches it.
        """
        import math

        state["since_check"] = 0
        num_ext = self._charges_ext.shape[-1]
        limit = self._max_mm_atoms
        seen = int(self._max_mm_seen.item())

        if seen > limit:
            import warnings

            warnings.warn(
                f"Up to {seen} MM atoms were within the QM/MM cutoff, but only the "
                f"nearest {limit} were passed to the model, and the rest interacted "
                f"with the QM region at the MM level. Increasing 'max_mm_atoms'."
            )

        target = limit
        if seen > 0.9 * limit or (
            not state["sized"] and self._initial_max_mm_atoms is None
        ):
            target = min(max(math.ceil(self._headroom * seen), 1), num_ext)
        state["sized"] = True

        if target != limit:
            self._max_mm_atoms = target
            state["tensors"]["_max_mm_atoms"] = target
            # Recapture with the new shapes, after warming up.
            state["graph"] = None
            state["calls"] = 0


def emle_callback(model, qm_charge):
    """
    Return a GPU-resident callback that evaluates an EMLE model for a QM region
    with the given total charge. It returns the energy, the forces and the
    gradient of the energy with respect to the MM charges, for the switching
    forces.
    """
    import torch

    param = next(model.parameters(), None)
    dtype = param.dtype if param is not None else torch.float32

    # Created on the first call, outside any CUDA graph capture.
    charge = {}

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        device = xyz_qm.device
        if device not in charge:
            charge[device] = torch.tensor(qm_charge, dtype=torch.int64, device=device)

        xyz_qm = xyz_qm.to(dtype).detach().requires_grad_(True)
        xyz_mm = xyz_mm.to(dtype).detach().requires_grad_(True)
        charges_mm = charges_mm.to(dtype).detach().requires_grad_(True)
        cell = None if cell is None else cell.to(dtype)

        energy = model(
            numbers,
            charges_mm,
            xyz_qm,
            xyz_mm,
            cell=cell,
            qm_charge=charge[device],
            preprocess=False,
            use_switching_function=False,
        ).sum()

        grad_qm, grad_mm, grad_q = torch.autograd.grad(
            energy,
            [xyz_qm, xyz_mm, charges_mm],
            allow_unused=True,
            materialize_grads=True,
        )

        # Convert from Hartree, Hartree/Angstrom and Hartree/e to kJ/mol,
        # kJ/mol/nm and kJ/mol/e.
        return (
            _HARTREE_TO_KJ_PER_MOL * energy.double(),
            -10.0 * _HARTREE_TO_KJ_PER_MOL * grad_qm.double(),
            -10.0 * _HARTREE_TO_KJ_PER_MOL * grad_mm.double(),
            _HARTREE_TO_KJ_PER_MOL * grad_q.double(),
        )

    return callback


def emle_end_states_callback(model, qm_charges):
    """
    Return a GPU-resident end-states callback that evaluates an EMLE model for
    both end states of a perturbable molecule as a batch, with the given total
    charge of each end state. It returns the in vacuo, static and induced
    energies of each end state in kJ/mol, with shape (3, 2).
    """
    import torch

    param = next(model.parameters(), None)
    dtype = param.dtype if param is not None else torch.float32

    # Created on the first call, outside any CUDA graph capture.
    qm_charge = {}

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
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
