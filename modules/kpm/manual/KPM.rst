.. _KPMTheory:

Kernel Polynomial Method
========================

The ``kpm`` module calculates electronic spectra and related observables from
a Hamiltonian supplied by another tiberCAD module. It is useful for large
systems for which calculating individual eigenstates would be too expensive.
For the empirical tight-binding model, see :ref:`ETBTheory`.

A typical calculation has four steps:

#. Define the device, materials and Hamiltonian provider.
#. Choose the physical quantity to calculate and its energy range.
#. Set the spectral resolution and sample reciprocal space.
#. Check convergence before interpreting peaks, populations or band edges.

Theory
------

What is calculated?
^^^^^^^^^^^^^^^^^^^

The **density of states** (DOS) counts electronic states per unit energy.
Its full-spectrum integral is the number of basis states in the simulation
cell. The **local density of states** (LDOS) resolves this density on atoms;
the **projected density of states** (PDOS) sums selected atomic contributions
into groups, such as a material region.

The **spectral function**, :math:`A(\mathbf{k},E)`, resolves spectral weight
in both wave vector and energy. It gives a band-like picture without
calculating individual eigenstates. In a supercell calculation, **unfolding**
expresses this weight in the reciprocal space of a chosen reference crystal.
Disorder can spread a sharp reference-crystal band into a distribution of
spectral weight.

Optical spectra describe transitions between occupied and empty states.
Absorption, stimulated gain and spontaneous emission use the same
Hamiltonian and transition matrix elements, with different occupation factors.

How KPM works
^^^^^^^^^^^^^

KPM expands functions of the Hamiltonian in Chebyshev polynomials
[KPMWeisse]_. The **moments** are averages of these polynomials of the Hamiltonian;
they determine the expansion coefficients. They are calculated by repeated
matrix-vector operations, without diagonalizing the Hamiltonian.

The Hamiltonian is shifted and scaled so that its complete spectrum lies
inside :math:`(-1,1)`. The output energy window only selects the displayed
part of the spectrum; it does not replace these full-spectrum bounds.

A finite number of moments gives finite energy resolution. For DOS and
spectral functions, Jackson damping suppresses oscillations caused by
truncating the expansion. If :math:`a` is the spectrum's half-width in eV
and :math:`M` is the moment count, a useful resolution estimate near the
spectrum centre is :math:`\pi a/M`. Resolution varies across the spectrum.

For global spectra, the trace over all basis states is estimated using
**random probes**, vectors with random phases. More probes reduce this
statistical error; more moments improve energy resolution. These are separate
convergence controls. Atom-resolved quantities instead use the selected
atomic basis states, and can be substantially more expensive.

Preparing a calculation
-----------------------

The provider must supply a complete Hermitian Hamiltonian in an orthogonal
basis. KPM does not return eigenvalues or eigenvectors and is not an
eigensolver option within the provider. The provider defines the electronic
model; ``kpm`` requests its Hamiltonians and calculates the selected observables.

Define geometry, materials, regions and any atomistic structure as for the
provider's usual calculation. If strain or electrostatic fields affect the
Hamiltonian, solve the corresponding modules first in the simulation's
``solve`` sequence. A separate provider instance can be used if another part
of the simulation also needs eigenstates.

This input fragment assumes that the region ``Quantum`` and atomistic
structure ``bulk`` already exist, as described in the tight-binding manual.
The energies and sampling values are illustrative, not material defaults.

::

  Module empirical_tb
  {
    name = tb
    regions = Quantum
    atomistic_structure = bulk
  }

  Module kpm
  {
    name = spectrum
    hamiltonian = tb

    k_integration
    {
      number_of_elements = (8, 8, 8)
    }

    Solver
    {
      num_moments = 2048
      num_random_vectors = 8
    }

    DOS
    {
      energy_window = (-2, 4)
      num_energy_points = 1501
    }
  }

  Simulation
  {
    solve = (spectrum)
    resultpath = output
  }

Here ``hamiltonian`` names the provider instance. The default output is DOS.
For other quantities, set ``plot`` explicitly. Creating an options block
alone does not enable its output.

Choosing outputs
^^^^^^^^^^^^^^^^

``plot`` accepts one name or a list, for example ``plot = (dos, ldos)``.

.. list-table::
   :header-rows: 1
   :widths: 37 63

   * - Output selection
     - Quantity
   * - ``dos``
     - Total density of states.
   * - ``ldos``, ``pdos``, ``ldos_statistics``
     - Atomic density, grouped density, and statistics over selected atoms.
   * - ``spectral_function``
     - Wave-vector-resolved spectrum, optionally unfolded.
   * - ``atomic_population``, ``atomic_charge``
     - Occupied atomic populations and charge relative to specified references.
   * - ``thermodynamics``
     - Electronic band thermodynamics and charge response.
   * - ``greens_function``, ``local_greens_function``
     - Global or atomic retarded Green functions.
   * - ``optical_absorption``, ``optical_gain``, ``spontaneous_emission``
     - Photon-energy spectra.
   * - ``optical_transitions``
     - Full initial-energy/final-energy transition map.

Options belong to the case-sensitive blocks ``Solver``, ``DOS``, ``LDOS``,
``PDOS``, ``Occupation``, ``Charge``, ``GreenFunction`` and ``Dispersion``.
The blocks ``k_integration``, ``optics`` and ``cache`` use lower-case names.
Optical accuracy and caching have their own ``Solver`` and ``cache`` blocks
inside ``optics``.

Sampling reciprocal space
-------------------------

DOS and related cell-averaged quantities require integration over reciprocal
space. Periodic directions need a converged wave-vector mesh; nonperiodic
directions do not. An isolated system is evaluated at the Gamma point.

If the module has no ``k_integration`` block, DOS and LDOS are evaluated
only at Gamma, with unit integration weight. To select this explicitly::

  k_integration
  {
    gamma_point_calculation = true
  }

When true, all other entries in this block are ignored. When the block
is present, ``gamma_point_calculation`` defaults to false and reciprocal-space
integration is enabled. Spectral functions continue to use their
``Dispersion`` path. Gamma-only calculations do not use tetrahedra.

An integration block must explicitly specify its method and the parameters
needed to construct the grid. An empty or incomplete block is an error;
KPM does not supply a default grid. For ``wedge``, provide
``number_of_elements``; for ``gmp``, provide a positive ``min_distance``
or ``min_total_kpoints``. These entries belong inside ``k_integration``.
The ``iai`` method also requires ``number_of_elements`` for its accompanying
fixed grid.

The ``wedge`` method uses the provider's reciprocal-space mesh and symmetry
description:

::

  k_integration
  {
    method = wedge
    number_of_elements = (8, 8, 8)
  }

The positive integers specify mesh subdivisions, not powers of two.
Only periodic directions contribute. Lower-dimensional continuum meshes
follow the provider's coordinate convention.

For fully periodic three-dimensional atomistic structures, ``method = gmp``
provides a generalized Monkhorst-Pack grid [KPMGmp]_:

::

  k_integration
  {
    method = gmp
    min_total_kpoints = 64
    shift = gamma
    symmetry = none
  }

Specify a desired minimum point count with ``min_total_kpoints`` or a
minimum periodic-image separation criterion with ``min_distance`` (in angstrom).
A larger minimum separation corresponds to a finer reciprocal-space mesh.
Do not combine ``number_of_elements`` with ``gmp``. ``shift`` can be
``gamma`` or ``auto``. ``symmetry`` can be ``none``, ``time_reversal``,
``crystal`` or ``crystal_and_time_reversal``. Enable a symmetry only if
it is valid for the Hamiltonian, including applied fields and magnetism.
The crystallographic matching tolerance ``symmetry_tolerance`` defaults to
:math:`10^{-5}` angstrom.

Atom-resolved calculations use a full-cell mesh without spatial symmetry
reduction. Optical calculations also avoid spatial symmetry reduction, since
a chosen polarization need not preserve crystal symmetry. Explicitly requested,
valid GMP time-reversal reduction is retained.

A spectral-function path is configured separately under ``Dispersion``;
refining an integration mesh does not refine that path.

DOS and atom-resolved spectra
-----------------------------

The ``DOS`` block selects the energy interval and grid:

::

  DOS
  {
    energy_window = (-2, 4)
    num_energy_points = 1501
  }

Without ``energy_window``, the full spectral interval is used.
``num_energy_points`` defaults to ``1001`` and counts bin edges, so the file
contains one fewer energy bin. DOS and LDOS values are bin averages written
at bin midpoints. A denser output grid does not sharpen the KPM resolution.

Atomic selection
^^^^^^^^^^^^^^^^

LDOS is currently supported for unpassivated ``empirical_tb`` structures with
the same consecutive orbital and spin basis on every atom. Atom indices
refer to the original atomistic structure, starting at one.

::

  plot = (dos, ldos)

  LDOS
  {
    atom_list = (1, 25:40)
  }

``atom_list`` can select indices, inclusive ranges or chemical elements.
Omitting it selects all atoms. Duplicates are removed and invalid entries
produce warnings. Each selected atomic orbital requires a recurrence;
start with a small region if only a local feature is needed.

The output includes original atom indices and positions. Atomic spectra
already include the spin states present in the Hamiltonian; do not multiply
them by an additional factor of two. Summing all atomic LDOS and comparing
with stochastic DOS is a convergence check, rather than an exact equality
at finite probe count.

Grouped projections and local statistics
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

PDOS uses the same atomic selection and computational machinery as LDOS.
``PDOS { group_by = element }`` groups by element; alternatives are
``region`` and ``all``. For named groups, use:

::

  plot = pdos

  PDOS
  {
    Group well
    {
      regions = Well
    }

    Group selected_atoms
    {
      atom_list = (1, 25:40)
    }
  }

Do not combine ``group_by`` with named ``Group`` blocks. Group selections
are intersected with the common ``LDOS`` selection. Groups may overlap,
so their sum need not equal total DOS. An empty group is an error.
These are atomic projections, not separate orbital or spin projections.

``plot = ldos_statistics`` reports the arithmetic mean, population standard
deviation, geometric mean, logarithm of the geometric mean, zero fraction,
minimum and maximum over the selected atoms. The geometric mean is often
called the typical LDOS; a zero value makes it zero and its logarithm
negative infinity. These statistics do not constitute an inverse
participation ratio or establish localization by themselves. Averaging over
different disorder realizations remains a separate calculation.

Optional tetrahedron reconstruction
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``DOS { tetrahedron = true }`` adds an experimental three-dimensional
reconstruction based on spectral quantiles, energies at which prescribed
fractions of the cumulative state count are reached. It does not
diagonalize the Hamiltonian or interpolate individual eigenvalue bands.
Compare it with the Jackson result and converge the mesh independently.
``tetrahedron_quantiles`` is automatic by default, or accepts an integer
at least two. Optional module-level ``guess_midgap_energy`` (eV) supplies
a candidate energy inside the gap, shared with spectral band-edge analysis.
With tetrahedron reconstruction, this replaces automatic gap selection for
both DOS and LDOS. The supplied energy always partitions the quantiles into
lower (VB) and upper (CB) groups, preventing interpolation across the split.
Each group retains its full Jackson spectral weight, including tails.
The hint does not specify the gap edges or force a finite interval to zero;
finite-order broadening may therefore leave residual DOS inside a physical
gap. A group can be empty at individual wave vectors.

Populations, charge and thermodynamics
--------------------------------------

An occupation is the probability that a state is filled. Here it follows
the Fermi-Dirac distribution, specified by a chemical potential
(``fermi_energy``, in eV) and temperature (in K):

::

  plot = (atomic_population, atomic_charge)

  LDOS
  {
    atom_list = (Ga, As)
  }

  Occupation
  {
    fermi_energy = 0.0
    temperature = 300
  }

  Charge
  {
    Reference Ga
    {
      electrons = 3
    }
    Reference As
    {
      electrons = 5
    }
  }

Choose reference electron counts consistently with the Hamiltonian's valence
basis; these are not nuclear charges. ``fermi_energy`` is required for these
occupation-dependent observables. ``temperature`` defaults to ``300`` and
must be nonnegative. Lists evaluate every chemical-potential/temperature pair.

``atomic_population`` integrates occupied atomic spectral weight over the
full spectrum, independently of the displayed DOS energy window.
``atomic_charge`` additionally requires a reference for each selected
element and reports :math:`q/e=N_\mathrm{ref}-N`: positive charge means
missing electrons. This is population analysis in the orthogonal basis,
not real-space Bader analysis or a self-consistent Poisson calculation.

``plot = thermodynamics`` uses the global spectrum and ``Occupation`` to
report electron number, band energy, entropy, Helmholtz free energy, grand
potential, :math:`\partial N/\partial\mu` and quantum capacitance per cell.
These are electronic band contributions at specified chemical potential
and temperature, not total material energies including ionic terms.
Quantum capacitance does not include geometric capacitance or screening.
Converge spectral resolution carefully near a gap or at low temperature.

Green functions
---------------

A retarded Green function describes the response at complex energy
:math:`E+i\eta`. The positive energy width :math:`\eta` sets Lorentzian
broadening. The module provides the trace over the cell or selected atoms:

::

  plot = (greens_function, local_greens_function)

  GreenFunction
  {
    eta = 0.02
    tolerance = 1e-6
  }

``eta`` is required and is in eV. ``tolerance`` defaults to ``1e-6`` and
controls a truncation bound, not a pointwise relative error in the result.
If too few moments are available, increase ``num_moments`` or ``eta``.
Use the default ``spectral_bounds = gershgorin`` for these outputs.

Energy nodes come from ``DOS``. Unlike DOS bin averages, these are point
values. The reported density is :math:`-\mathrm{Im}\,G(E+i\eta)/\pi`;
Jackson damping is not applied. The outputs are traces, not complete orbital
Green-function matrices for contact or transport calculations.

Spectral function and unfolding
-------------------------------

Select ``spectral_function`` and describe the reciprocal-space path:

::

  plot = spectral_function

  Dispersion
  {
    k-path = G-X-L-G
    number_of_nodes = 100
    energy_window = (-2, 4)
    num_energy_points = 1501
  }

The notation follows the provider's dispersion conventions; ``G`` denotes
Gamma. The default ``number_of_nodes`` is ``20``. A scalar sets a total
path sampling; a list specifies counts on successive segments, including
their endpoints. Alternatively, ``number_of_nodes_per_segment`` sets
a common segment count of at least two.

For supercell unfolding, add ``unfold_to = ReferenceRegion`` inside
``Dispersion``, where ``ReferenceRegion`` identifies the reference material
region. This requires an unpassivated tight-binding structure with uniform
atomic basis ordering. The reference crystal defines reciprocal-space labels
and normalization; actual atomic positions define the projection.

``optimize_unfolding_nodes = true`` may adjust segment counts to nearby
values that improve folded-path coverage and Hamiltonian reuse. It defaults
to ``false``; keep that default when exact path nodes are required.
Shared folded wave vectors are reused automatically.

Optional module-level ``guess_midgap_energy`` enables a peak-based band-edge estimate for DOS and spectral functions;
declare it once directly in ``Module kpm``, outside ``DOS`` and ``Dispersion``.
DOS estimates use the output bins (tetrahedron when enabled, otherwise Jackson). These peak estimates depend on broadening, sampling and energy resolution; DOS alone does not identify k locations or direct/indirect gaps. LDOS does not provide a gap estimate.
The value is an energy inside the expected gap, in eV relative to the
Hamiltonian energy reference, not the gap width. For example::

  Module kpm
  {
    guess_midgap_energy = 0.15
    DOS { tetrahedron = true }
    Dispersion { k-path = L-G-X }
  }

The same estimate guides DOS/LDOS tetrahedron gap selection.
Without it, DOS/LDOS retain automatic selection and spectral band-edge
reporting remains disabled.

``band_edge_peak_threshold`` defaults to ``0.01`` and must lie in
:math:`[0,1)`. Interpret these edges with the finite KPM width in mind.
A gap estimated along one path need not be the fundamental gap and is not
an optical gap including excitonic effects.

For inspecting geometry and sampling, ``write_PC_mesh``,
``write_SC_mesh`` and ``write_k_points`` follow the provider's dispersion
export options.

Optical spectra
---------------

Optical response is currently available for fully periodic, three-dimensional
``empirical_tb`` systems. It describes independent-particle interband
transitions. Excitons, phonon-assisted transitions, optical cavities and
experimental collection efficiencies are not included.

A minimal absorption configuration is:

::

  plot = optical_absorption

  optics
  {
    valence_window = (-5, -0.1)
    conduction_window = (0.1, 5)
    photon_energy_window = (0.5, 4)
    refractive_index = 3.5

    Solver
    {
      num_moments = 256
      num_random_vectors = 8
    }
  }

The electronic windows select initial valence and final conduction states.
Choose them for the actual Hamiltonian and include all states relevant to
the photon range. They must be ordered and nonoverlapping. All energy
windows are in eV, and photon energies must be positive.
``photon_energy_window`` selects photon energies; it
does not replace the two electronic windows.

``num_photon_energy_points`` defaults to ``501``.
``polarization = isotropic`` averages the three Cartesian directions.
A real three-component vector selects a linear polarization and is
normalized automatically. A positive ``refractive_index`` is required
for absorption, gain and spontaneous emission. It supplies the background
refractive index used to convert the response into those quantities.

Occupation and emission
^^^^^^^^^^^^^^^^^^^^^^^

Without occupation inputs, the valence window is filled and the conduction
window empty. This gives absorption, zero spontaneous emission and negative gain.

For equilibrium occupations, add ``fermi_energy`` and optionally
``temperature`` inside ``optics``. For injected carriers, supply both
``electron_quasi_fermi_energy`` and ``valence_quasi_fermi_energy`` instead.
These chemical potentials describe electron occupations in their respective
windows; missing valence electrons are holes. They cannot be combined with
an equilibrium ``fermi_energy``. Optical temperature defaults to ``300`` K
and is independent of the ``Occupation`` block.

Absorption includes the occupation difference, gain has the opposite sign,
and spontaneous emission requires occupied conduction states and empty
valence states. Thus a photoluminescence spectrum generally requires suitable
carrier populations rather than just ground-state DOS or absorption.

``fermi_energy = auto`` determines an equilibrium chemical potential from
charge neutrality using the full spectrum [KPMSLQ]_.
``ionized_doping`` specifies ionized donor density minus ionized acceptor
density in :math:`\mathrm{cm}^{-3}`, defaulting to zero. This applies only
to automatic equilibrium occupations, not carrier injection.
Automatic occupations require a physical gap between the electronic windows.
Doped calculations require positive temperature.

Choosing an optical method
^^^^^^^^^^^^^^^^^^^^^^^^^^

The optical ``Solver`` has separate moment and probe counts, defaulting to
``256`` and ``8``. Start with the automatic method:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - ``method``
     - Use
   * - ``auto``
     - FastCheb for photon spectra; two-energy KPM for a full transition map.
   * - ``two_energy``
     - Expands initial and final electronic energy separately.
       Also supports ``optical_transitions``.
   * - ``fastcheb``
     - Contracts the transition response into photon spectra [FastCheb2024]_,
       avoiding the full two-energy table.
   * - ``tbpm``
     - Experimental time propagation [TBPM2010]_ and Fourier reconstruction of the
       optical correlation function; photon spectra only.

For two-energy KPM and FastCheb, ``num_energy_bins`` inside ``optics``
sets the two electronic energy discretizations, defaulting to twice the
optical moment count in each window. FastCheb uses a common energy step
and can adjust the wider window's bin count. Its finite-grid contraction
differs from the two-energy reconstruction; compare converged spectra,
rather than expecting equality at arbitrary finite settings.

For the tight-binding propagation method (TBPM), ``tbpm_broadening_eV`` in ``optics.Solver`` specifies the Gaussian
standard deviation. Zero selects an automatic width from the moment count.
``tbpm_time_step_fs`` specifies the propagation time step; zero selects it
automatically. TBPM does not use ``num_energy_bins`` or ``block_size`` and
currently requires fixed reciprocal-space sampling.

The full transition map can be large. Request it only when separate
initial- and final-energy dependence is needed. Photon spectra usually need
less memory and output.

Adaptive optical integration
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The default optical integration uses the module's fixed reciprocal-space
mesh. Experimental iterated adaptive integration (IAI) refines the mesh
where the photon response needs it [KPMIAI]_:

::

  optics
  {
    # Electronic and photon windows are specified here as above.

    k_integration
    {
      method = iai
      refinement_target = band_edge
      relative_tolerance = 0.02
      max_k_points = 4096
      max_depth = 12
    }
  }

This supports two-energy and FastCheb photon spectra, not TBPM or the
full transition map. It does not adapt the DOS mesh or the separate
automatic-occupation calculation.

``refinement_target = band_edge`` concentrates refinement near the absorption
onset and requires absorption or gain output. It is their default target.
``all`` targets the complete selected response and is the emission-only
default. An onset inferred from broadened spectra is not an independently
determined fundamental gap.

``relative_tolerance`` controls the integration estimator relative to each
response's scale; it does not guarantee relative accuracy in every weak
spectral bin. The defaults are shown above. The initial quadrature needs
343 points, so adaptive integration is not necessarily cheaper than a coarse
fixed mesh. Refine moments, probes and energy grids independently.

If a point or depth limit stops refinement, the result retains a complete
integration domain and reports that convergence was not achieved. Inspect
``kpm_optics_iai_progress.dat`` and final output headers. Live photon spectra
have the suffix ``_live.dat``. To stop refinement at a completed boundary,
create ``kpm_optics_iai.stop`` in the result directory; remove it before a
later run. A stable band-edge indicator alone does not establish convergence
of the whole spectrum.

Reusing calculations and selecting hardware
-------------------------------------------

Moments can be saved so that later runs reuse completed work. For a calculation
that may be interrupted, use the same result directory and:

::

  cache
  {
    save_cache = append
  }

On the next run, compatible completed records are read automatically and only
missing work is calculated. For optics, put this block inside the existing
``optics`` block. To read a cache from another directory, add
``load_cache_from = previous/kpm_cache.bin`` to the scalar block, or the
appropriate optical filename to the optical block.

``save_cache`` defaults to ``none``. ``append`` retains existing compatible
records; ``overwrite`` starts a new cache and replaces the previous file
when its first complete record is checkpointed. An incompatible append
target is preserved and saving is skipped.

New caches save completed records incrementally, with periodic checkpoints
at record boundaries. An interrupted write at the end of the file is ignored
on reading and trimmed before a later append. Checkpoints synchronize data
to the filesystem; protection against machine power loss also depends on
the filesystem and storage honoring synchronization. Work not yet returned
from a numerical batch or recorded in the cache still needs recalculation.

A companion ``.idx`` file speeds up opening large caches. It is optional and
can be rebuilt if absent or invalid; copy the binary cache alone or with its
index. Payloads are compressed automatically only when a lossless encoding
saves enough space. Double precision is retained exactly; no compression
settings or additional libraries are required. The cache summary reports
raw and stored payload bytes.

Compatibility is validated before reuse. Fixed-count DOS and spectral functions
can reuse matching moments for a different output energy grid. Changing the
Hamiltonian, moment/probe settings or seed can require recalculation.
Atomic quantities do not use this scalar moment cache.

Optics has a separate cache and method-dependent filenames. Compatibility
also depends on electronic windows, occupations and the method's
discretization. Do not assume an optical cache can be reused after changing
these inputs. The automatic chemical-potential prepass is separate from
cached optical response data. Batch execution remains available for missing
records when the selected backend supports it; caches store individual
unweighted records, not just their integrated sum.

CPU execution is the default. Thread and process allocation follow the
general :ref:`Parallel` settings and execution environment.
``Solver { backend = gpu }`` requests a CUDA-enabled installation.
Automatic scheduling, batching and memory choices are normally sufficient.

Running across nodes
^^^^^^^^^^^^^^^^^^^^

An MPI-enabled installation can use multiple processes on one or several
nodes. MPI (Message Passing Interface) carries numerical jobs and results
between processes, called ranks. Launch and bind those ranks through the
cluster scheduler as described in :ref:`Parallel`; no additional KPM keyword
is required.

For DOS and spectral functions, enough independent supercell wave vectors
enable a dynamic queue: a free worker rank receives the next K. Requests
sharing a folded K stay together, preserving Hamiltonian reuse. With fewer K
jobs, the existing projector/probe distribution is used instead.

Two-energy, FastCheb and TBPM optical response distribute independent
wave-vector, polarization and occupation-weight records. Cache hits are
handled on rank zero; missing records are scheduled on free workers.
Adaptive integration waits for a complete sample response before choosing
its next refinement. The automatic optical chemical-potential prepass and
atom-resolved LDOS moments remain on provider rank zero.

For CPU jobs, allocate CPU resources for every rank and set its OpenMP
thread allowance accordingly. During independent tasks a main thread handles
MPI/provider work and a separate numeric worker uses the remaining thread
allowance. Reconstruction can use the full allowance after tasks finish.
For GPU jobs, bind each compute rank to a distinct visible GPU. Duplicate
ranks selecting the same physical GPU participate in provider assembly
without launching duplicate numeric workers.

The independent-task queue needs MPI thread support at least
``MPI_THREAD_FUNNELED``: only the main thread calls MPI. If this support
or multiple distinct workers are unavailable, the module reports its fallback.
With ``MPI_THREAD_SINGLE``, KPM uses one OpenMP thread and synchronous
execution; existing modules retain their previous initialization behavior.

KPM applies its OpenMP budget only for the duration of a solve, then restores
the caller's thread limit and dynamic-team setting, including on failure.
It respects explicit ``OMP_NUM_THREADS``, ``OMP_DYNAMIC`` and
``OMP_THREAD_LIMIT`` settings. Without ``OMP_NUM_THREADS``, a valid
``SLURM_CPUS_PER_TASK`` can provide the KPM budget. This does not change
the default thread policy of other modules or libMesh.

CPU affinity and MPI pinning belong to the launcher. Set the intended binding
before launching a hybrid job; KPM diagnostics cannot enlarge a rank's inherited
CPU affinity. Likewise, set ``CUDA_DEVICE_ORDER`` before MPI initialization
if the site's numeric GPU masks require PCI ordering. KPM does not rewrite
the launcher's device order or GPU visibility mask.

Every active worker must hold a complete Hamiltonian and its recurrence
workspace. This parallelism does not combine node memories into a distributed
matrix. Hamiltonian assembly remains collective, while output/cache writing
is owned by rank zero. Small jobs, large transfers or few independent records
can limit the benefit of adding nodes. The task summary reports completed
jobs per rank, transferred bytes and numeric elapsed time summed over workers;
detailed kernel counters describe rank zero.

Numerical options reference
---------------------------

These controls supplement the examples above. Leave automatic execution
choices unchanged unless diagnosing a specific problem.

.. list-table:: Module ``Solver``
   :header-rows: 1
   :widths: 30 18 52

   * - Keyword
     - Default
     - Meaning
   * - ``num_moments``
     - ``1024``
     - Expansion length including order zero, at least two.
   * - ``num_random_vectors``
     - ``8``
     - Probes per wave vector and projection, at least one.
   * - ``seed``
     - ``12345``
     - Positive random seed, for reproducibility.
   * - ``spectral_bounds``
     - ``gershgorin``
     - Enclosing full-spectrum bounds. ``lanczos`` uses estimates which
       may miss spectral outliers; check stability and convergence.
   * - ``lanczos_steps``
     - ``32``
     - Iteration limit for Lanczos bounds, at least two.
   * - ``min_vectors``, ``max_vectors``
     - 2, 64
     - Initial and maximum counts per k point for ``num_random_vectors = auto``.
       Require at least two samples and a maximum at least as large as the minimum.
   * - ``relative_tolerance``, ``absolute_tolerance``
     - 0.01, 1e-4
     - Relative and absolute standard error targets for adaptive DOS.
       Both must be nonnegative and at least one must be positive.
   * - ``probe_mode``
     - ``random``
     - ``colored`` uses complete structured probe cycles for unprojected
       traces; the effective count can exceed the requested count.
   * - ``backend``
     - ``cpu``
     - ``cpu`` or ``gpu``.
   * - ``cpu_parallel``
     - ``auto``
     - Automatic scheduling; ``probe`` and ``block`` are diagnostic overrides.
   * - ``gpu_sparse_format``
     - ``auto``
     - Automatic sparse storage; ``csr`` stores individual entries and
       ``bsr`` groups atomic blocks. Ineligible BSR falls back to CSR.
   * - ``gpu_devices``
     - ``auto``
     - Eligible visible devices, or a positive device-count cap.
   * - ``gpu_overlap``
     - ``true``
     - Allow Hamiltonian preparation to overlap GPU calculation.

Within ``optics.Solver``, ``seed`` inherits the module seed.
``workspace_mb = auto`` selects temporary-memory allowance; a positive number
specifies MiB. ``block_size = auto`` selects batching; a positive integer
limits its size. These affect execution, not physical resolution.

For automatic optical occupations, additional ``optics.Solver`` controls
are ``fermi_num_random_vectors`` (optical probe count by default),
``fermi_max_lanczos_steps = 512``, ``fermi_tolerance = 1e-6`` eV and
``fermi_density_tolerance = 1e-3``. The last two specify chemical-potential
and relative density tolerances of the neutrality calculation. Inspect the
reported density uncertainty; a tight search tolerance cannot remove
statistical error from too few probes.

Reading the results
-------------------

Files are written below ``Simulation.resultpath``. Comments identify
selections, normalization and additional columns.

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - File
     - Contents and units
   * - ``kpm_dos.dat``
     - Energy (eV) and Jackson DOS (states/eV per cell). Optional
       tetrahedron columns add DOS and integrated state count.
   * - ``kpm_ldos.dat``
     - Energy and atomic LDOS (states/eV per atom). ``kpm_ldos.spt``
       supports visualization in Jmol.
   * - ``kpm_pdos.dat``, ``kpm_ldos_statistics.dat``
     - Group projections and local statistics; headers identify groups
       and reconstruction methods.
   * - ``kpm_A(k,E).dat``
     - Path distance, energy, spectral weight and wave-vector components.
       Distances and components are in inverse nm; energies are in eV.
       Unfolded weights use reference-cell normalization.
   * - ``kpm_atomic_population.dat``
     - Chemical potential, temperature, original atom index, population
       and, when requested, charge in units of positive elementary charge.
   * - ``kpm_thermodynamics.dat``
     - Electron number, band energy (eV), entropy (eV/K), free energies
       (eV), number response (1/eV) and quantum capacitance (F), per cell.
   * - ``kpm_greens_function.dat``, ``kpm_local_greens_function.dat``
     - Real and imaginary traces (1/eV), spectral density and truncation
       bound. Local records identify the original atom.
   * - ``kpm_optical_transitions.dat``
     - Initial, final and photon energy (eV), and transition density with
       velocity-squared units per volume and energy squared.
   * - ``kpm_optical_absorption.dat``
     - Photon energy (eV), real conductivity (S/m), imaginary relative
       permittivity and absorption coefficient (inverse cm).
   * - ``kpm_optical_gain.dat``
     - Photon energy (eV) and gain (inverse cm); positive means amplification.
   * - ``kpm_spontaneous_emission.dat``
     - Photon energy (eV), photon rate (photons/s/cm³/eV) and power
       (W/cm³/eV). Isotropic output integrates emission directions
       and polarizations; selected-polarization output is per steradian.
   * - ``kpm_optics_carriers.dat``
     - Automatic equilibrium occupation results, including electron and hole
       densities (inverse cubic cm).
   * - ``kpm_optics_k_quadrature.dat``
     - Optical integration points, weights and convergence information.

The scalar cache is ``kpm_cache.bin``. Fixed-mesh optical cache names are
``kpm_optics_cache.bin`` (two-energy), ``kpm_optics_fastcheb_cache.bin``
and ``kpm_optics_tbpm_cache.bin``. Adaptive calculations use
``kpm_optics_iai_cache.bin`` or ``kpm_optics_iai_fastcheb_cache.bin``.

Convergence and interpretation
------------------------------

Change one numerical control at a time and compare the observable of
interest, rather than just total runtime:

#. Increase ``num_moments`` until spectral features are resolved.
#. Increase ``num_random_vectors`` to reduce statistical fluctuations.
#. Refine reciprocal-space integration, or path nodes for a path plot.
#. Refine the output grid and, for optics, electronic energy bins.
#. Check electronic-window coverage and occupation convergence for optics.

A fixed seed makes comparisons reproducible, but does not demonstrate
statistical convergence. Small negative stochastic spectral values or weak
gap tails should be assessed against probe noise and finite resolution.
A finer displayed energy grid cannot remove either effect.

Check the full DOS state count and charge conventions before interpreting
populations. A path plot can miss an extremum elsewhere in reciprocal space.
For alloys, numerical convergence within one supercell does not replace
sampling different disorder configurations.

References
----------

.. [KPMWeisse] A. Weiße et al., *The kernel polynomial method*,
   Rev. Mod. Phys. 78, 275 (2006). https://doi.org/10.1103/RevModPhys.78.275

.. [KPMGmp] Y. Wang et al., Computational Materials Science 187, 110100
   (2021). https://doi.org/10.1016/j.commatsci.2020.110100

.. [KPMSLQ] S. Ubaru, J. Chen and Y. Saad, *Fast Estimation of tr(f(A)) via
   Stochastic Lanczos Quadrature*, SIAM J. Matrix Anal. Appl. 38, 1075 (2017).
   https://doi.org/10.1137/16M1104974

.. [KPMIAI] L. Van Muñoz, J. Kaye, A. Barnett and S. Beck,
   *High-order and adaptive optical conductivity calculations using Wannier
   interpolation*, Phys. Rev. B 111, 195162 (2025).
   https://doi.org/10.1103/PhysRevB.111.195162

.. [FastCheb2024] S. Gimenez de Castro et al.,
   *Fast Fourier-Chebyshev Approach to Real-Space Simulations of the Kubo Formula*,
   Phys. Rev. Lett. **132**, 076302 (2024), doi:10.1103/PhysRevLett.132.076302.

.. [TBPM2010] S. Yuan, H. De Raedt and M. I. Katsnelson,
   *Modeling electronic structure and transport properties of graphene with
   resonant scattering centers*, Phys. Rev. B **82**, 115448 (2010),
   doi:10.1103/PhysRevB.82.115448.

Internal example and validation
-------------------------------

A complete dilute GaSb:N example is available in modules/kpm/examples/GaSbN.
It demonstrates strain relaxation, total DOS, nitrogen LDOS and unfolding
onto L-G-X. Its README explains execution, convergence and scalar-cache reuse.

The modules/kpm/test directory contains a small GaAs validation against an
independent LAPACK spectrum and DOS/LDOS reference files. It uses the
standard test.conf/run_tests workflow; the larger example runs separately.
Reference provenance and numerical checks are documented in its reference directory.


Adaptive sampling for total DOS
-------------------------------

Set ``num_random_vectors = auto`` in the scalar ``Solver`` with ``plot = (dos)``.
Use random probes and Jackson reconstruction. Numeric probe counts retain
the fixed sampling path.

Use ``cache { save_cache = append }`` to resume completed k records in
``kpm_cache.bin``. To read from a different run, set ``load_cache_from``.
New scalar records store the actual probe count per k point. Adaptive
records also store the bin means, squared deviation sums, grid limits,
stopping parameters and pass streak. By default a k point is saved after convergence
or exhaustion of its budget. An interrupted point resumes from its last
saved state, if available.

To limit lost work on slow points, set a positive interval in seconds
for adaptive DOS with append or overwrite enabled. For example::

   cache
   {
       save_cache = append
       checkpoint_interval = 300
   }

The timer starts separately for each active k point. At the first completed
batch after the interval, the worker replaces one file in
``kpm_cache.bin.partial/`` using an atomic rename. Batch duration can extend
the interval. A completed point goes directly to the main journal.
MPI workers need access to the same output path. A failed intermediate
write issues a warning and disables timed writes for that point.

Append considers the output journal and its partial directory.
An explicit ``load_cache_from`` also searches the corresponding path with
``.partial`` appended, even when the main file is absent. This works without
setting an interval on restart. Keep the directory beside the binary when
moving a run. Overwrite does not read old output unless explicitly requested.
The compatible record with the most probes wins. Redundant local snapshots
are removed after the journal is synchronized. Snapshots in a different
input directory are preserved.

For example, increasing ``max_vectors`` from 16 to 64 allows an unconverged
point with 16 samples to start at probe 17. Converged points are reused.
Changing either tolerance or ``min_vectors`` resets the pass streak while
retaining compatible samples. A cap below the stored count requires fresh
sampling. Changing the DOS grid invalidates adaptive statistics. Use a new
output directory or overwrite for an incompatible journal.

Append writes a new complete record for an updated point. The latest
committed version wins, so repeated updates grow the file. Fixed-count
legacy files remain readable with matching settings and retain their old
format on append. They lack the variance needed for adaptive sampling.
Fixed and adaptive runs use separate cache formats.

Each k point finishes its own probe sequence before releasing its operator.
Independent k tasks can run concurrently. By default the first check uses
two probes. Subsequent batches add one probe on serial CPU, four on GPU
or one per participating rank for a distributed matrix, capped at 64 and
the remaining budget. Three consecutive successful checks are required.
The log identifies points that exhaust the budget. The DOS header gives
the minimum and maximum counts across k points.

Checks use the unweighted DOS at each k point on the requested DOS energy
window. Without a window the checks span the local spectral bounds.
The output still uses the common energy grid and quadrature weights.
Local convergence does not guarantee a relative error for the integrated DOS.

For each energy bin, let x be the increase in integrated DOS divided by
the bin width in eV. After R samples, let m be their mean and Q the sum
of squared deviations from m. Welford updates Q online without storing
earlier spectra. Every bin must meet the following condition.

.. math::

   \sqrt{Q/[R(R-1)]} \leq \epsilon_{abs}+\epsilon_{rel}|m|.

The absolute tolerance uses the DOS units and controls near-zero bins.
This stopping rule estimates sampling noise only. Refine the moment count
and k grid separately. Other observables sharing DOS moments inherit the
sample count without a separate accuracy guarantee.
