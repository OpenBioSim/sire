__all__ = ["GpuResidentCallback", "emle_callback"]

_HARTREE_TO_KJ_PER_MOL = 2625.499639479

# The offset of the virtual point charges either side of the MM2 atoms, in
# Angstrom, matching the host implementation.
_VIRTUAL_PC_DELTA = 0.01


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

    frac = torch.matmul(delta, torch.linalg.inv_ex(cell)[0])
    return delta - torch.matmul(torch.round(frac), cell)


class GpuResidentCallback:
    """
    Adapt a GPU-resident callback to the interface used by the C++ engine.

    The C++ engine passes raw device pointers to the QM and MM positions, the
    MM charges and the cell, and to the buffers for the QM and MM forces and
    the energy, along with the CUDA stream that orders them. These are wrapped
    as zero-copy torch tensors and the callback runs on that stream, so no data
    leaves the GPU.

    The wrapped function is called as func(numbers, charges_mm, xyz_qm, xyz_mm,
    cell) with the atomic numbers (int64), the MM charges (e), the QM and MM
    positions in Angstrom with shapes (N_QM, 3) and (N_MM, 3), and the cell
    vectors in Angstrom with shape (3, 3). All MM atoms are passed, so the
    callback should apply its own cutoff. It should return the energy in
    kJ/mol, and the QM and MM forces in kJ/mol/nm, as torch tensors on the same
    device. With mechanical embedding there are no MM atoms.

    Link atoms are handled here with the same charge-shift scheme as the host
    implementation: the link atoms are appended to the QM atoms, the charge of
    each MM1 atom is moved to its MM2 atoms, and pairs of virtual point charges
    are appended to the MM atoms. Their forces are mapped back onto the real
    atoms with autograd.

    If 'cuda_graph' is True, the callback is captured in a CUDA graph after a
    few warm-up calls and replayed on later calls. It must then be capturable,
    i.e. have no host synchronisation or data-dependent shapes.
    """

    _num_warmup = 3

    def __init__(self, func, cuda_graph=False):
        self._func = func
        self._cuda_graph = cuda_graph
        self._numbers = None
        self._is_mechanical = False
        self._links = None
        self._key = None
        self._check_box = False

    def configure(self, engine, mm1_to_qm, mm1_to_mm2, scale_factors, is_periodic):
        """Store the QM region from the engine, and the link atom information."""
        from ..units import angstrom

        self._numbers = list(engine.get_numbers())
        self._is_mechanical = engine.get_is_mechanical()
        self._cutoff = engine.get_cutoff().to(angstrom)
        self._check_box = is_periodic and not self._is_mechanical

        atoms = list(engine.get_atoms())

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

        self._key = None

    def release(self):
        """
        Release the CUDA graph and the tensors that wrap the engine's device
        memory. The engine calls this before it destroys the stream and memory.
        """
        self._graph = None
        self._key = None
        for name in (
            "_xyz_qm",
            "_xyz_mm",
            "_charges_mm",
            "_cell",
            "_forces_qm",
            "_forces_mm",
            "_energy",
            "_charges_ext",
            "_link_tensors",
        ):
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
        num_qm,
        num_mm,
    ):
        import torch

        self._xyz_qm = torch.as_tensor(_CudaArray(xyz_qm, (num_qm, 3), "<f8"))
        device = self._xyz_qm.device
        self._cell = torch.as_tensor(_CudaArray(cell, (3, 3), "<f8"))
        self._forces_qm = torch.as_tensor(_CudaArray(forces_qm, (num_qm, 3), "<f8"))
        self._energy = torch.as_tensor(_CudaArray(energy, (1,), "<f8"))

        if num_mm > 0:
            self._xyz_mm = torch.as_tensor(_CudaArray(xyz_mm, (num_mm, 3), "<f8"))
            self._charges_mm = torch.as_tensor(_CudaArray(charges_mm, (num_mm,), "<f8"))
            self._forces_mm = torch.as_tensor(_CudaArray(forces_mm, (num_mm, 3), "<f8"))
        else:
            self._xyz_mm = torch.zeros((0, 3), dtype=torch.float64, device=device)
            self._charges_mm = torch.zeros((0,), dtype=torch.float64, device=device)
            self._forces_mm = torch.zeros((0, 3), dtype=torch.float64, device=device)

        numbers = list(self._numbers)

        if self._links is not None:
            links = {
                k: torch.tensor(
                    v,
                    device=device,
                    dtype=torch.float64 if k == "scale" else torch.int64,
                )
                for k, v in self._links.items()
            }
            self._link_tensors = links
            numbers += [1] * len(self._links["qm1"])

            # Move the charge of each MM1 atom to its MM2 atoms, with a pair of
            # virtual point charges either side of each MM2 atom.
            frac = self._charges_mm[links["pair_mm1"]] / links["pair_count"]
            charges = self._charges_mm.clone()
            charges[links["mm1"]] = 0.0
            charges.index_add_(0, links["pair_mm2"], frac)
            self._charges_ext = torch.cat([charges, -frac, frac])

        self._numbers_tensor = torch.tensor(numbers, dtype=torch.int64, device=device)

        if self._check_box:
            self._check_box = False
            self._warn_if_box_too_small()

    def _warn_if_box_too_small(self):
        """
        Warn if half the smallest box width is less than the cutoff plus the
        extent of the QM region, matching the check in the host engines. This
        only runs at setup, since it needs a host synchronisation.
        """
        import torch

        xyz_qm = self._xyz_qm
        if self._links is not None:
            xyz_qm, _ = self._extend(xyz_qm, self._xyz_mm)

        cell = self._cell
        xyz_qm = xyz_qm[0] + _minimum_image(xyz_qm - xyz_qm[0], cell)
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

    def _extend(self, xyz_qm, xyz_mm):
        """Append the link atoms and virtual point charges."""
        import torch

        links = self._link_tensors

        qm1 = xyz_qm[links["qm1"]]
        mm1 = xyz_mm[links["mm1"]]
        link = qm1 + links["scale"].unsqueeze(1) * _minimum_image(mm1 - qm1, self._cell)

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

    def _run(self):
        import torch

        empty_xyz = self._xyz_mm[:0]
        empty_q = self._charges_mm[:0]

        if self._links is None:
            xyz_mm = empty_xyz if self._is_mechanical else self._xyz_mm
            charges = empty_q if self._is_mechanical else self._charges_mm
            nrg, f_qm, f_mm = self._func(
                self._numbers_tensor, charges, self._xyz_qm, xyz_mm, self._cell
            )
            self._forces_qm.copy_(f_qm)
            if not self._is_mechanical:
                self._forces_mm.copy_(f_mm)
        else:
            xyz_qm = self._xyz_qm.detach().requires_grad_(True)
            xyz_mm = self._xyz_mm.detach().requires_grad_(True)
            xyz_qm_ext, xyz_mm_ext = self._extend(xyz_qm, xyz_mm)

            if self._is_mechanical:
                nrg, f_qm, _ = self._func(
                    self._numbers_tensor,
                    empty_q,
                    xyz_qm_ext.detach(),
                    empty_xyz,
                    self._cell,
                )
                outputs, grads = [xyz_qm_ext], [-f_qm]
            else:
                nrg, f_qm, f_mm = self._func(
                    self._numbers_tensor,
                    self._charges_ext,
                    xyz_qm_ext.detach(),
                    xyz_mm_ext.detach(),
                    self._cell,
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

    def __call__(
        self,
        xyz_qm,
        xyz_mm,
        charges_mm,
        cell,
        forces_qm,
        forces_mm,
        energy,
        num_qm,
        num_mm,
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
            num_qm,
            num_mm,
        )

        torch_stream = torch.cuda.ExternalStream(stream)

        with torch.cuda.stream(torch_stream):
            # Set up on the callback's stream, which doesn't wait for other streams.
            if key != self._key:
                self._setup(*key)
                self._key = key
                self._calls = 0
                self._graph = None

            if self._graph is not None:
                self._graph.replay()
            elif self._cuda_graph and self._calls >= self._num_warmup:
                # MAGMA's linear algebra can't be captured.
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
                    self._graph = graph
                    self._graph.replay()
            else:
                self._run()

        self._calls += 1


def emle_callback(model, cutoff, switch_width):
    """
    Return a GPU-resident callback that evaluates an EMLE model, using EMLE's
    preprocessing to select and re-image the MM atoms with the given cutoff (in
    Angstrom) and switch width. A switch width of zero disables switching.
    """
    import torch
    from emle.models import preprocess

    param = next(model.parameters(), None)
    dtype = param.dtype if param is not None else torch.float32

    use_switch = switch_width > 0.0
    if not use_switch:
        switch_width = 1.0

    def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
        xyz_qm = xyz_qm.to(dtype).detach().requires_grad_(True)
        xyz_mm = xyz_mm.to(dtype).detach().requires_grad_(True)
        cell = cell.to(dtype)

        qm, mm, charges = preprocess(
            numbers,
            charges_mm.to(dtype),
            xyz_qm,
            xyz_mm,
            cell,
            cutoff,
            switch_width=switch_width,
            use_switching_function=use_switch,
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
