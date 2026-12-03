=================================
Alchemical free energies with ML
=================================

The previous sections showed how to interpolate a molecule between MM and
ML levels of theory, e.g. to correct an MM free energy to ML at each end
state. ``sire`` can also run the alchemical transformation itself with an ML
potential, so that the intramolecular energy of the perturbed molecule comes
from the ML model, rather than the force field, at every λ. This works for
relative free energies, where a merged molecule is perturbed from one ligand
to another, and for absolute free energies, where a ligand is decoupled from
its environment. For an introduction to merged molecules, ghost atoms and
λ schedules, see `Part 7 <../index_part07.html>`_.

The interactions between the perturbed molecule and its environment stay at
the MM level, so the usual softcore potentials and λ schedules handle the
alchemical part. The energy at λ is

.. math::

   E(\lambda) = (1 - \lambda) \, E_{\mathrm{ML}}^A + \lambda \, E_{\mathrm{ML}}^B + E_{\mathrm{MM}}(\lambda)

where :math:`E_{\mathrm{ML}}^A` and :math:`E_{\mathrm{ML}}^B` are the ML
energies of the two end states of the merged molecule, each evaluated on the
atoms that are real in that state, and :math:`E_{\mathrm{MM}}(\lambda)` is the
MM energy of the rest of the system, the interactions between the perturbed
molecule and its environment, and the terms that hold the ghost atoms in
place.

.. note::

    Alchemical ML simulations use the GPU-resident engine described in the
    `introduction <01_intro.html#gpu-resident-callbacks>`_, so require a Linux
    version of ``sire`` built with the ``OpenMM`` CUDA platform, and a GPU.

Creating an end-state engine
----------------------------

As an example, we will perturb ethane to methanol in water, with the
intramolecular energy of each end state given by
`ANI-2x <https://github.com/aiqm/torchani>`_. First, load the merged molecule:

>>> import sire as sr
>>> mols = sr.load_test_files("merged_molecule.s3")

Next, write a callback that evaluates the model. Both end states are passed
to the callback as a batch: the atomic numbers have shape ``(2, N)``, and the
positions of the QM atoms have shape ``(2, N, 3)``. Ghost
atoms have an atomic number of zero, and the model must ignore them. The
callback returns the energy of each end state in kJ/mol, with shape ``(2,)``.
It doesn't need to return forces, since ``sire`` computes them from the
weighted energy with a single backward pass.

>>> import torch
>>> import torchani
>>> HARTREE_TO_KJ_PER_MOL = 2625.499639479
>>> model = torchani.models.ANI2x(periodic_table_index=True, device="cuda")
>>> def callback(numbers, charges_mm, xyz_qm, xyz_mm, cell):
...     # torchani marks padding atoms with -1.
...     species = torch.where(numbers > 0, numbers, -1)
...     energies = model((species, xyz_qm.float())).energies
...     return HARTREE_TO_KJ_PER_MOL * energies

We can now create the engine, passing ``interpolate="end_states"``. Here the
QM region is the whole merged molecule (see
`below <#perturbing-part-of-a-molecule>`_ for part of a molecule):

>>> qm_mols, engine = sr.qm.create_engine(
...     mols,
...     mols[0],
...     callback,
...     mechanical_embedding=True,
...     gpu_resident=True,
...     interpolate="end_states",
... )

This returns a copy of the system in which the MM angle and torsion terms,
and the intramolecular non-bonded interactions, between QM atoms that are real
in each end state are removed, since the ML model replaces them. Terms that
involve a ghost atom are kept, since they hold the ghost atoms in place. The
bonds are kept, so that they can be constrained in the same way as for an MM
simulation, but the bonds between real atoms have no energy.

The callback is also called once for each element, with a single isolated
atom, and the sum of these energies over each end state's real atoms is
subtracted from its energy. This keeps the energy small enough to be
accurate when ``OpenMM`` runs in single precision. It only
shifts the free energy by a constant that depends on the composition of each
end state, which cancels between the legs of a relative or absolute free
energy calculation.

Running the simulation
----------------------

The engine is passed to ``dynamics`` in the same way as for any other QM/MM
simulation, and the simulation is run as for any other free energy
simulation, e.g.:

>>> d = qm_mols.dynamics(
...     timestep="2fs",
...     temperature="25oC",
...     constraint="h-bonds",
...     perturbable_constraint="h-bonds-not-heavy-perturbed",
...     qm_engine=engine,
...     platform="cuda",
...     lambda_value=0.5,
... )
>>> d.minimise()
>>> d.run("100ps", energy_frequency="1ps", lambda_windows=[0.0, 0.5, 1.0])
>>> print(d.energy_trajectory())

When the energies at the other λ values are calculated, the positions
haven't changed, so ``sire`` reuses the ML energies of the two end states
rather than evaluating the model again. This makes each extra λ window as
cheap as for an MM simulation. It requires an integrator whose kinetic
energy doesn't need the forces, such as the default Langevin middle
integrator used when a temperature is given. With a Verlet integrator,
``OpenMM`` calculates the forces for every energy, so the model is evaluated
for each λ window.

The weight of the ML energy of state B is controlled by the ``ml`` lever of
the ``qmff`` force, which by default follows λ, so its equation can be set in
the λ schedule like any other lever.

Electrostatic embedding
-----------------------

With mechanical embedding, the electrostatic interactions between the
perturbed molecule and its environment are calculated with the MM charges.
The ``EMLE`` model described in the `previous section <02_emle.html>`_ can
instead be used for electrostatic embedding. However, switching on the
electrostatic embedding of appearing atoms while their Lennard-Jones
interactions are still soft would let solvent atoms overlap them, and
``EMLE`` has no softcore. Instead, the electrostatic embedding is switched on
in separate stages at either end of the λ schedule, where the perturbed
molecule is fully coupled to its environment, and the alchemical stages use
mechanical embedding.

First, create an engine from an ``EMLE`` model. ``sire.qm.emle`` evaluates the
model for both end states, passing the total charge of each:

>>> from emle.models import ANI2xEMLE
>>> emle_model = ANI2xEMLE(device=torch.device("cuda"), dense_aev=True)
>>> qm_mols, engine = sr.qm.emle(
...     mols,
...     mols[0],
...     emle_model,
...     cutoff="7.5A",
...     switch_width=0.2,
...     gpu_resident=True,
...     cuda_graph=True,
...     interpolate="end_states",
... )

Then add the embedding stages to the λ schedule:

>>> schedule = sr.cas.LambdaSchedule.standard_morph()
>>> sr.qm.add_embedding_stages(schedule)
>>> print(schedule.get_stages())
['embedding_off', 'morph', 'embedding_on']
>>> print(schedule)
LambdaSchedule(
  embedding_off: initial
    qmff::embed: -λ + 1
  morph: (-λ + 1) * initial + λ * final
    qmff::embed: 0
  embedding_on: final
    qmff::embed: λ
)

At λ = 0 the perturbed molecule is in its reference state, with
electrostatic embedding. The MM charges of the perturbed molecule are kept,
so that its electrostatic interactions with its environment are calculated
by ``OpenMM`` at all ranges, and within the cutoff the embedding energy
replaces the Coulomb interactions between its MM charges and those of its
environment. During the ``embedding_off`` stage, the ``embed`` lever of the
``qmff`` force scales this replacement to zero, leaving mechanical embedding.
The ``morph`` stage then
perturbs the molecule with mechanical embedding, and the ``embedding_on``
stage switches the electrostatic embedding back on in the perturbed state.
All of the other levers are held at their reference values in the first
stage, and at their perturbed values in the last. The simulation is then run
with this schedule, e.g.:

>>> d = qm_mols.dynamics(
...     timestep="2fs",
...     temperature="25oC",
...     constraint="h-bonds",
...     perturbable_constraint="h-bonds-not-heavy-perturbed",
...     qm_engine=engine,
...     platform="cuda",
...     schedule=schedule,
...     lambda_value=0.5,
... )
>>> d.minimise()
>>> d.run(
...     "100ps",
...     energy_frequency="1ps",
...     lambda_windows=[0.0, 1 / 6, 1 / 3, 1 / 2, 2 / 3, 5 / 6, 1.0],
... )

The change from mechanical to electrostatic embedding can be large for polar
or charged molecules in water, so the embedding stages may need several λ
windows.

Absolute free energies
----------------------

For an absolute free energy calculation, the perturbed molecule is a
decoupled molecule created by :func:`sire.morph.decouple`. Its two end states
have the same atoms, so the ML intramolecular energy is the same at every λ,
while the MM interactions with the environment are decoupled as usual:

>>> mols = sr.load_test_files("benzene.prm7", "benzene.rst")
>>> benzene = sr.morph.decouple(mols[0], as_new_molecule=False)
>>> mols.update(benzene)
>>> qm_mols, engine = sr.qm.create_engine(
...     mols,
...     mols[0],
...     callback,
...     mechanical_embedding=True,
...     gpu_resident=True,
...     interpolate="end_states",
... )

.. note::

    For production absolute binding free energy calculations, which need
    restraints and a suitable λ schedule and softcore potential, we recommend
    using `SOMD2 <https://github.com/OpenBioSim/somd2>`_.

Perturbing part of a molecule
-----------------------------

The QM region can also be part of a perturbable molecule, e.g. a mutated
residue in a protein, by passing a selection from the molecule as the QM
atoms. As described in the `introduction <01_intro.html>`_, a hydrogen link
atom is added for each bond between the QM region and the rest of the
molecule, and is passed to the callback as an extra real atom, after the QM
atoms, in both end states. Its position depends on the bond lengths of each
end state. The atoms bonded across the boundary must be real, with the same
element, in both end states, so the boundary should be placed away from the
perturbed atoms. With ``redistribute_charge=True``, the excess charge of the
QM region in each end state is moved to the MM atoms of its residues, so that
the QM region has an integer charge in both states. The MM terms between QM
atoms are removed as before, while those that involve any other atom are kept.

Performance
-----------

The engine evaluates both end states of the perturbed molecule in a single
batch, so the cost of an ML step is similar to that of an ML/MM simulation of
one molecule. As for any GPU-resident engine, passing ``cuda_graph=True``
captures the model in a CUDA graph, if the model can be captured, and setting
``SIRE_SHARED_CUDA_CONTEXT=1`` before importing ``sire`` lets ``OpenMM`` share
``PyTorch``'s CUDA context. See the `previous section <02_emle.html#gpu-resident-simulations>`_
for details.
