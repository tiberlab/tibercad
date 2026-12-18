.. _KPMTheory:

Kernel Polynomial Method
========================

The ``kpm`` module computes DOS, atomic LDOS, momentum-resolved spectral
functions and interband optical spectra from a sparse Hamiltonian, without
solving its eigenstates. It uses Chebyshev moments and Jackson damping
[KPMWeisse]_. Energies are in eV unless stated otherwise.

Basic idea
----------

A Hamiltonian's eigenvalues give its allowed energies. The density of states
(DOS) counts the states per energy interval. KPM approximates this spectral
density directly, without computing individual eigenvalues or eigenvectors.

First, the full spectrum of H is shifted and scaled inside (-1,1), where
Chebyshev polynomials are bounded. The spectral density is expanded in these
polynomials; its coefficients are called **moments**. For the DOS,
``mu_m = Tr[T_m(H_scaled)]``. Polynomial application uses the recurrence::

  v_0 = r
  v_1 = H_scaled * r
  v_(m+1) = 2 * H_scaled * v_m - v_(m-1)

The main work is therefore sparse matrix--vector multiplication. For a large
matrix, **random probes** estimate the trace by averaging
``r^dagger T_m(H_scaled) r`` over random-phase vectors with
``E[r r^dagger] = I``. More probes reduce sampling noise; more moments
resolve finer energy features. These control different errors.

Truncating the expansion creates oscillations near sharp spectral features.
**Jackson damping** suppresses them by smoothing the spectrum. For M moments
and physical half-bandwidth a, the broadening near the spectral center is
roughly ``pi*a/M``. A finer output energy grid only samples that curve more
densely; it does not improve the resolution. **Spectral bounds** must enclose
the full spectrum for a stable recurrence, even for a narrow output window.

Changing the projection gives atomic LDOS or momentum-resolved spectral
weight. **Unfolding** projects supercell spectra onto reference-cell momenta.
Optical response needs correlations between two energies and optical
operators, so it has separate moments and a higher cost. Periodic systems
also require k-point sampling, independently of moments and probes.

KPM is useful for spectra of large sparse Hamiltonians when individual
eigenstates are unnecessary. It returns spectra with finite resolution,
rather than a list of eigenpairs. Broadening, probe noise and k-point
sampling must be checked separately when interpreting weak peaks, gaps
or optical onsets.

Quick start
-----------

Use an existing Hamiltonian provider, for example::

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

    k-sampling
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

The default output is DOS. Only ``hamiltonian`` is mandatory in KPM itself;
the example sets an output window and starting discretizations explicitly.
Run strain, electrostatics and other provider inputs before KPM. Use a
dedicated provider if another task also needs its eigenstate results.

The provider must export a complete Hermitian Hamiltonian in an orthogonal
basis on its root rank. Full or triangular CSR, with either index base,
is supported. KPM obtains the lattice and periodic axes from the provider's
Atomistic structure; continuum providers use their normal Kspace setup.

What must be specified?
-----------------------

.. list-table::
   :header-rows: 1
   :widths: 18 42 40

   * - Category
     - Settings
     - Meaning
   * - Required
     - ``hamiltonian``
     - Name of the provider simulation.
   * - Required for a task
     - Path, optical inputs, occupation or Green broadening as needed
     - Dispersion.k-path for spectral output; optical windows/index for optics;
       Occupation.fermi_energy for populations/thermodynamics; Charge.Reference
       counts for charge; GreenFunction.eta for Green functions.
   * - Automatic from the problem
     - Lattice, periodic axes, full-spectrum bounds, omitted output limits,
       ETB orbital block size, optical energy-bin counts
     - These are derived without additional input.
   * - Automatic execution
     - CPU scheduling, GPU sparse layout, visible GPU count, batch sizes,
       eligible CPU/GPU overlap
     - Leave defaults unless diagnosing performance.
   * - Optional accuracy controls
     - Moments, probes, k-grid, path nodes, tetrahedron quantiles
     - Defaults are starting values, not an automatic convergence guarantee.
   * - Optional physical choices
     - Unfolding reference, selected atoms, polarization, occupations, doping
     - The code cannot infer the intended experiment or observable.
   * - Optional output/storage
     - Energy grids, mesh export, cache
     - These control sampling and reuse, independently of physical resolution.

Input layout
------------

Block names are case-sensitive. ``Solver``, ``DOS`` and ``Dispersion``
follow the existing quantum-module conventions. ``plot`` remains at module
level, as in other TiberCAD modules. Each configuration block occurs at
most once per scope.

.. list-table::
   :header-rows: 1
   :widths: 23 77

   * - Location
     - Purpose
   * - Module level
     - ``name``, ``hamiltonian``, ``plot`` and standard simulation options.
   * - ``Solver``
     - Scalar DOS/LDOS/spectral accuracy and CPU/GPU execution.
   * - ``k-sampling``
     - Brillouin-zone quadrature shared by DOS, LDOS and optics.
   * - ``DOS``
     - Shared DOS/LDOS energy bins and optional tetrahedron integration.
   * - ``LDOS``
     - Common atom selection for LDOS, PDOS, population/charge, local statistics
       and atom-projected Green functions.
   * - ``PDOS``
     - Element/region grouping or named groups; also used by LDOS statistics.
   * - ``Occupation`` / ``Charge``
     - Chemical potentials/temperatures and explicit basis-electron charge references.
   * - ``GreenFunction``
     - Positive resolvent broadening eta and truncation tolerance.
   * - ``Dispersion``
     - Spectral path, unfolding, its own energy grid and optional gap estimate.
   * - ``optics``
     - Optical windows, photon grid, polarization and populations.
   * - ``optics.Solver``
     - Optical accuracy, workspace and automatic-Fermi numerical controls.
   * - ``cache``, ``optics.cache``
     - Independent scalar and optical moment caches.

Select outputs with ``plot`` (default ``(dos)``):
``dos``, ``ldos``, ``spectral_function``, ``optical_transitions``,
``optical_absorption``, ``optical_gain``, ``spontaneous_emission``,
``atomic_population``, ``atomic_charge``, ``pdos``, ``thermodynamics``,
``ldos_statistics``, ``greens_function`` and ``local_greens_function``.
Blocks configure outputs; adding a block alone does not enable its output.

Solver
------

All entries are optional. Scalar settings apply to DOS, LDOS and spectral
functions. Optics has its own accuracy controls below.

.. list-table::
   :header-rows: 1
   :widths: 29 18 53

   * - Keyword
     - Default
     - Use
   * - ``num_moments``
     - ``1024``
     - Number of moments including order zero; integer >= 2.
   * - ``num_random_vectors``
     - ``8``
     - Random-phase probes per k/projector; integer >= 1.
   * - ``seed``
     - ``12345``
     - Positive random seed.
   * - ``backend``
     - ``cpu``
     - ``cpu`` or ``gpu``. GPU requires a CUDA-enabled installation.
   * - ``cpu_parallel``
     - ``auto``
     - Choose K/row/probe scheduling automatically; overrides: ``probe``, ``block``.
   * - ``gpu_sparse_format``
     - ``auto``
     - Try atom-aligned ETB BSR when eligible, otherwise CSR.
       Overrides: ``csr``, ``bsr``; explicit BSR requires GPU.
   * - ``gpu_devices``
     - ``auto``
     - Use eligible CUDA-visible devices for large scalar jobs.
       A positive integer caps the device count.
   * - ``gpu_overlap``
     - ``true``
     - Permit next-K assembly during GPU work when runtime conditions allow it.
   * - ``spectral_bounds``
     - ``gershgorin``
     - Safe enclosing bounds; optional ``lanczos`` pilot gives tighter estimates.
   * - ``lanczos_steps``
     - ``32``
     - Pilot limit with Lanczos bounds; integer >= 2.
   * - ``probe_mode``
     - ``random``
     - Optional ``colored`` uses complete Hadamard cycles for unprojected traces.

With half-bandwidth ``a`` and ``M`` moments, the central Jackson width is
approximately ``pi*a/M``. Increasing energy-grid points samples this
broadened spectrum more finely; it does not improve the resolution.
A narrow output window does not narrow the Hamiltonian rescaling interval.

Lanczos estimates can miss isolated eigenvalues. Detected moment-bound
violations trigger a retry with Gershgorin bounds and identical probes,
but this check cannot certify the Lanczos interval. Keep Gershgorin bounds
when weak tails or isolated states matter.

Colored probes round the requested count up to a complete cycle; that cost
can exceed the requested count. Unfolding retains its independent projected
random probes. LDOS uses orbital basis vectors, not stochastic local probes.

With one MPI rank, ``cpu_parallel = auto`` uses a shared CPU task pool for
DOS, spectral functions and unfolding. There are no fixed K compute groups.
A K controller prepares its operator and submits bounded row-tile/probe-pair
tasks. Workers claim small contiguous ranges of ready tiles: approximately
four claim waves per available CPU per batch. A claim runs its tiles without
queue locks or allocations between them. This amortizes scheduler traffic
while retaining multiple load-balancing opportunities per worker. Numeric
tile boundaries, SIMD groups and moment reduction order are unchanged.

Waiting K controllers help numeric work from other K jobs. All ready work
takes priority over starting a new K, with older resident K jobs served
first to finish their work and release storage. Launch decisions retain each
K's exposed parallelism across gaps between polynomial steps; a momentary
empty queue does not trigger uncontrolled K replication. One extra K can
cover controller/reduction gaps, and K jobs exposing fewer tasks allow more
concurrent K jobs. These are shared worker tasks, not fixed compute groups.
The producer prepares at most one queued lookahead K, subject to the same
RAM and resident-job limits. A controller never enters another K's Fortran
frame, preserving thread-local prepared state.

Tasks balance sparse entries, including implicit Hermitian neighbors, and
retain SIMD probe groups (pairs when the selected kernel supports pairing).
They do not split individual arithmetic operations into scheduler tasks.
Row-tile counts are based on sparse work rather than a fixed thread count.
Vector first-touch initialization and large unfolding-phase batches also
use the shared pool. One descriptor represents a complete batch; task claims
allocate no heap storage. Completion is joined per K and polynomial step,
with no barrier across all K jobs. Reduction order is independent of task
completion order.

The pool uses up to T-1 OpenMP workers for a caller budget of T threads.
The remaining thread builds Hamiltonians and handles provider/MPI/cache
operations; it also helps numeric tasks while waiting for queue space or
completion. OpenMP ``spread`` respects configured CPU places. Nested row
teams are disabled within the pool, and the caller's thread budget is
restored after the workers join. T=1 retains the existing single-K path;
other thread counts require no divisibility or power-of-two assumptions.

Admission bounds resident K jobs by the worker count and by the smaller of
8 GiB and one quarter of host memory headroom. Reservations include CSR
replay/symbolic storage, padded probe vectors, reduction buffers, phase and
moment batches, and optional packing. Small operators reserve their estimated
workspace rather than a fixed 512 MiB. A K exceeding this budget drains the
pool and retains the full-team reference path. Both numeric and symbolic
worker caches are released before returning each completed K reservation.

MPI thread support must be at least ``FUNNELED``. With multiple MPI ranks,
``cpu_parallel = block`` or ``probe``, the existing scheduling paths remain.
Probe seeds, projector normalization and cache/output ordering are preserved.
A later projector that changes a Lanczos interval replays all projectors of
that K using enclosing Gershgorin bounds. The summary distinguishes logical
numeric tiles from grouped scheduler claims, reporting peak concurrent K
jobs, queue wall time, producer backpressure and reserved memory.

Timing has three different scopes and must not be added across scopes:

* Worker elapsed sums separate H-row kernels (including layout trials),
  first-touch and phase kernels, explicit mutex acquisition, condition-variable
  sleep/wakeup and claim selection. Kernel time excludes queue lock acquisition.
  Sleep/wakeup includes condition-variable mutex reacquisition. Clocks run
  around claim groups, not individual tiles. These are summed elapsed intervals,
  including OS preemption, not hardware CPU-cycle or bandwidth measurements.
* Per-K stage elapsed sums separate probe initialization/first-touch,
  plan validation/tuning, moment reduction and batch accumulation. Pool work
  inside these stages includes helping other K jobs and waiting; it overlaps
  the worker/kernel figures above.
* Batch elapsed sums and K latency (min/max/sum) describe waiting/completion
  latency and can exceed queue wall time. Producer backpressure also includes
  useful helper work, which is reported separately as producer helper time.

Workers are joined before final timing publication, including their last
sleep intervals. Recurrence/packing times sum overlapping K tasks and are
not CPU utilization. Speed depends on available work, preparation, scheduler
traffic and memory bandwidth; CPU utilization alone is not useful throughput.

For large CPU scalar DOS/spectral/unfolding jobs (dimension >= 16384,
at least four probe/projector RHS and 128 moments), ``cpu_parallel = auto`` and ``block``
use separate real/imaginary vector planes with fixed 4/8-lane kernels.
An OpenMP row team advances all resident probe tiles at the same polynomial
order. It retains two recurrence vectors per RHS, updating the previous
vector in place; only the current vector supplies sparse neighbors.
Row and probe tiling share matrix data and avoid repeating a complete
moment loop and team synchronization for each small probe block.

Runtime CPU detection keeps AVX2/FMA as the base implementation on supported
x86 systems, with portable SIMD elsewhere. AVX-512F/FMA single, paired and
four-group kernels are additional candidates only when runtime feature
checks allow them.
They process all eight lanes in one register and retain paired dot/norm
accumulators in registers across sparse rows. Four-lane batches use masked
loads/stores without reading past their vector planes. AVX-512 is never
selected solely because the CPU supports it. No global native-architecture
build flag is needed. The recurrence budget is capped at 256 MiB and one quarter of
available host memory headroom; it includes padded vectors, moments,
seeds, probe-equivalence metadata and double-buffered row reductions.
A bounded optional CSR pack splits real/imaginary matrix values and materializes conjugate mirror rows,
avoiding indirect mirror-value gathers in every recurrence. For at least
512 moments, up to thirty first-step passes jointly compare direct, ordinary
packed and coefficient-classified layouts, one/two/four probe groups and
base/AVX-512 kernels in opposite-order rounds within the same team.
Four-group candidates require at least four resident SIMD blocks and AVX-512;
unsupported candidates and ineffective grouping are skipped. CPUs without
AVX-512 use at most twelve passes, including four classified-layout passes.
For the shared pool, each submitted batch accumulates its own numeric
worker elapsed time using the existing per-claim clocks. This is the score
for kernel selection; time spent waiting for or helping a different K is
excluded. The non-pool row-team path retains its elapsed score. The trials
remain short measurements, not a guarantee of sustained speedup.
The direct single-group kernel is the baseline; another plan must have at
least 3% measured gain and finite tile inner products/norms matching that
baseline within a scaled tolerance of 1e-10. The selected kernel is also
checked independently against the complex base reference before recurrence.
A failed guard disables the optimized ISA/pair functions for that plan.
Trials consume no RNG states and do not modify q0. The ordinary pack,
classified copy and row boundaries together are limited to 256 MiB and one
eighth of remaining host memory headroom after reserving the recurrence
workspace. Unavailable memory retains direct CSR/mirror kernels; recurrence allocation failure retains the
previous block/probe implementation.

The requested row team remains persistent through initialization and
recurrence. There is no separate row-team throughput pilot. Row tiles
own every resident probe group, so one call advances the tile's entire
probe batch. ISA and sparse layout dispatch are resolved once per operator.
When selected, paired AVX2/AVX-512 kernels advance two probe groups in the
same CSR traversal; the AVX-512 four-group candidate shares H/index loads
across four groups (up to 32 RHS with eight lanes). It reuses the same
recurrence/partial buffers and adds no workspace. Remaining blocks use the
pair and single kernels, so probe counts need not be multiples of four.
Kernel grouping and worker count are independent. If the wider candidate
fails the numerical guard or speed comparison, the existing candidates
remain available. Other supported CPUs retain portable kernels with the
same batch interface.

An exactly real prepared Hamiltonian uses real-H kernels for both real
and imaginary probe planes. This classification scans the actual values
once; no imaginary-value tolerance, material name or processor model is
used. A bounded four-row check compares the resolved kernels' dot/norm
partials with the original complex single-group implementation on q0.
It overwrites only the disposable previous buffer. Failed checks retain
the reference kernel. The requested probe streams and q0 remain intact.

Mixed-complex operators also admit an optional coefficient-classified pack.
Each row has separate purely real, purely imaginary and general complex
segments; exactly zero entries are skipped. Pure entries need two real
products per complex RHS instead of four. Classification uses exact zero
comparisons, without discarding small coefficients. A separately owned copy
preserves the original candidates' traversal order. It is omitted for
already-real operators, matrices without useful pure/zero entries, short
expansions or insufficient pack memory, and freed when another layout wins.
The same finite-value, numerical-error and measured-speed guards apply.

Within each resident CPU batch, initialized q0 vectors are fingerprinted and
then compared in full before sharing moments. Only exactly equal vectors
up to a global phase in {1, -1, i, -i} qualify: their quadratic Chebyshev
moments coincide. A hash match alone never qualifies. All original probe
streams are initialized; equivalent RHS are compacted only for recurrence,
and moment columns are expanded back to the original order and multiplicity
before accumulation. This preserves projector weights and stochastic sample
counts. It does not merge general linear dependencies, which require cross
moments, or probes from different K points/batches. The scan is skipped below
128 moments and retains the original RHS on optional allocation failure or
excessive fingerprint collisions; full-vector comparison work is bounded
linearly in the batch's vector storage.

Moment reductions accumulate all lanes together through contiguous partial
sums, shortening the serial master section while retaining tile order per
probe. The CPU summary reports real-H, paired-probe, quad-probe and actually
selected AVX-512/classified-H calls, guarded kernel fallbacks, the plan-scoring
metric and the reasons for rejecting optional CSR packing. Coefficient counts
sum stored off-diagonal CSR entries over prepared SoA calls, excluding implicit
mirrors and the extracted diagonal. Probe-reuse counters report input,
computed and reused RHS, with scan/compaction time included in probe init.
Quad-probe calls are a subset of paired-probe calls (grouping of at least two blocks), and are also
included in AVX-512 calls.

The shared CPU pool also compares two optional arithmetic layouts for at least
512 moments, using the selected ISA/group plan as its baseline. Narrow tails
handle only the active 4/2/1 RHS segments, rather than advancing zero-padded
lanes. A two-RHS tail packs real and imaginary components into one AVX2
register; a one-RHS tail uses a two-component SSE/FMA register. Portable tails
retain the same active-width semantics. All candidates preserve the original
probe order and stochastic weights.

Coefficient grouping factors exactly equal values, including opposite signs,
within each sparse row. For example, ``a*x + a*y`` becomes ``a*(x+y)``. Pure
real, pure imaginary and general complex groups remain separate; no tolerance
merges nearby coefficients. Only off-diagonal entries are grouped. Full row
dot/norm partials and sampled output components must match the ungrouped plan
within the scaled 1e-10 guard, and a candidate must show at least 3% numeric
worker-time gain. The forward/reverse comparison includes grouped/un-grouped
and narrow/padded combinations. Unused metadata is released. The classified
pack owns its row offsets, allowing the ordinary pack to be released after
selection. Selected matrix layouts and factor metadata share the optional
256 MiB/headroom cap. The log reports inspected full-row entries, coefficient
groups, eligible products saved per RHS-step and actually selected calls;
eligible savings are not a measured total FLOP reduction for the run.

A further optional plan pipelines two Chebyshev steps over an algebraic block
dependency graph. A second-step block is submitted only after all first-step
blocks supplying its neighbors have completed. Ready second-step work gets
priority within the batch; otherwise workers take first-step work or tasks
from other K points. No worker waits inside a numeric task, and no halo rows
are recomputed. Coarse nodes aggregate contiguous original row tiles using
the available worker/RHS counts; their leaf reductions retain the original
per-RHS tile order. This changes neither the requested polynomial order nor
the number of H-vector applications. The two-moment identities remain in use.

The pipeline adds one complex recurrence vector; that vector, graph and pilot
storage must fit the remaining CPU workspace budget. Allocation/graph-budget
failure retains the ordinary recurrence. A forward/reverse two-step pilot
checks all tile partials and sampled vector components, exercises nonzero
previous-vector terms and both vector strides, and preserves q0. Selection
requires at least 3% gain in both own numeric worker time and completion wall
time. The latter includes scheduling/helping and is an additional conservative
guard against dependency overhead. The pilot is not a sustained-speed guarantee.
An odd number of recurrence steps ends with one ordinary step. The approach
uses an internal graph scheduler, without adding a RACE dependency; see
Alappat et al., *Level-based Blocking for Sparse Matrices*,
`arXiv:2205.01598 <https://arxiv.org/abs/2205.01598>`_.

New CPU summaries distinguish useful/padded RHS slots, selected narrow tails,
coefficient factoring and temporal plans, including setup/pilot time and
speed/validation/memory rejections. Temporal scheduling nodes may contain
several original numeric leaf tiles; compare the reported leaf counts when
comparing work across scheduling variants. Row-team/probe fallback paths keep
their previous recurrence when the shared-pool candidates are unavailable.
For successive batches of the same prepared H and RHS width, selected options
and the dependency graph are reused. A changed RHS width is retuned; a new H
gets an independent plan. This does not reuse numerical moments across K.

``cpu_parallel = probe`` keeps the original independent-probe path.
Smaller jobs retain existing scheduling. Probe seeds, Hadamard cycles,
unfolding phases and trace normalization are unchanged. The two-moments
Chebyshev identities and Lanczos/Gershgorin retries are retained; FMA
and reduction changes can alter floating-point roundoff. One CPU summary
reports the selected ISA, tile/batch/team sizes, packed/direct call counts
and packing versus batch compute/init time.

Unfolding phase construction parallelizes large atom/projector batches on
the host, including one-projector batches. Small phase arrays stay serial.
Relaxed positions, phase sign, normalization and random streams are unchanged.

For multiple missing K points in a single-process CUDA DOS/spectral stage,
``gpu_devices = auto`` (or a cap greater than one) enables a bounded
whole-K queue when the matrices have dimension >= 16384 and at least 512
moments. The caller assembles H, prepares its scale and mirror indices
serially, then exports an independent snapshot. Compute-only GPU workers
never enter Fortran, the provider, MPI or cache I/O. Bounds preparation uses
the CPU, so the producer does not contend for a GPU computing an older K.
MPI, LDOS and optics retain their existing paths.

Each task keeps every projector of its K and the bounded projector batches.
A separate dispatcher feeds idle GPUs while the caller prepares H.
Larger ready K tasks go to fast GPUs; smaller ready tasks can fill a slow
GPU without creating a long tail. GPUs finishing a K can receive another
without a per-K barrier. Short
calibration is performed once per device per output stage, then actual
production timings update the completion-time model across different
projector counts. Device admission is limited by remaining work: slow GPUs
stop receiving K points when their predicted completion exceeds 80% of
the comparable fast devices' estimated remaining-work horizon. A cap is a maximum, not a
requirement to use every device. Slower auxiliary GPUs use the calibrated
CSR plan to avoid expensive repeated tuning; comparable fast GPUs retain
the existing full kernel/layout/graph tuner. Calibration is an estimate,
not a performance guarantee.

Queued/running task storage is capped at the smaller of 1 GiB and 25% of
host memory headroom, with at most twice the device cap in flight. One
oversized task is allowed alone. This budget includes conservative
allowances for raw/export copies and phase/moment temporaries; each GPU
still needs room for its complete H. A memory-pressure wait runs on the
producer, while GPU work continues. If a tight Lanczos interval fails,
every projector of that K is replayed with identical seeds on its saved
Gershgorin interval. Device failure drains/retries that K on a healthy
worker. Task captures and output records survive until workers finish,
also on exceptional exits. Cache writes and reconstruction occur on the
caller after the queue drains; final output ordering is unchanged.

Logs ``KPM multi-GPU K completed``, ``K worker`` and ``K queue summary``
report assignments, completed K counts, recurrence/reduction, tuning,
transfers, tail idle time, retries, peak host task storage and producer
backpressure. K-queue wall time includes serial production/preparation;
per-worker times overlap and must not be added as elapsed solve time.
Worker/queue summaries have a separate 64-line reserve so per-K detail
truncation cannot hide the final timing summary. A run may still choose
only A100 when K40 tasks cannot finish usefully.

For a single missing K, large single-process CUDA jobs (dimension >= 16384, at least 512 moments)
use a shared pull queue over the projector/probe domain. On first use of a
workload shape, short scratch CSR recurrences measure several widths and
kernels on each visible GPU. These measurements consume no production
random seeds. Trace and projected workloads retain separate profiles.
The first call for each profile uses the fastest measured device for
useful full production work with the existing tuner. Later calls compare
predicted queue time with this measured single-device reference, keeping
the optimized single-device and bounded CSR queue models separate.
A workload with only one such call therefore remains single-device.

The scheduler starts with the fastest measured device, then admits another
only when predicted wall time improves by at least 8% and a minimum task
can finish comfortably. Thus an A100 with two K40s may correctly select
only the A100. A positive ``gpu_devices`` value is a maximum count, not a
requirement to use slower GPUs; ``gpu_devices = 1`` retains the current
device and bypasses calibration and scheduling. CUDA_VISIBLE_DEVICES must
expose every intended device; ``gpu_devices`` cannot reveal masked devices.

Each worker pulls another tile after finishing. Tile size follows measured
throughput, prefers complete projector probe streams, and adapts using
production recurrence/reduction times. Slow workers stop claiming work
near the tail when the fastest remaining worker is predicted to finish
sooner. Tiles use the calibrated CSR configuration, avoiding repeated
expensive layout/graph searches for changing task shapes. Preferred
single-device execution retains the existing full kernel/layout tuner.
Calibration is cached by device, dimension, nonzeros, moment count, block
request and trace/projected mode. Production feedback excludes tuning
startup from the per-task overhead estimate.

Tiles cover disjoint contiguous ranges of the original probe streams.
Seeds, global probe offsets, colored cycles and exact local-basis offsets
are retained. The merger checks complete coverage and combines results
in probe-offset order using probe-count weights and long-double sums.
Task boundaries can change roundoff. Additional host moment-result storage
has a conservative 256 MiB budget; insufficient granularity retains
single-device execution.

Each GPU still stores the full Hamiltonian. This does not combine GPU
memory capacities. Hamiltonian preparation and K advancement remain on
the caller thread. This per-K fallback queue does not run different K
points concurrently; the whole-K queue above handles multi-K stages.
MPI ranks retain their explicitly assigned single device.

Reports separate calibration, policy/device admission, per-device tasks,
RHS count, recurrence/reduction, H2D/D2H, selection and final idle time,
plus queue wall time and merging. Worker and calibration times overlap
and must not be added as total wall time. These diagnostics have a
separate 512-line storage cap. Failed execution drains all workers,
discards partial results and retries the complete original job on a
healthy device; if needed, the caller's original single-device fallback
remains available.

One optional symbolic mirror cache (up to 64 MiB/process) and one CUDA
symbolic plan (up to 64 MiB/device) retain indices, not Hamiltonian values.
Exact compacted CSR comparisons guard reuse across K. Compatible CUDA
plans reuse BSR structure, row scheduling and uploaded indices, while
values and the shifted diagonal are updated. Changed patterns rebuild the
plan; larger index sets use the uncached path.

For large streamed CUDA jobs with at least 512 moments, a bounded joint
search compares RHS widths, kernels, grids and eligible layouts. The
candidates include the original CSR, full CSR for triangular inputs, and
BSR blocks dividing the atom basis. A separate 64-RHS kernel handles two
RHS per physical warp lane; the original kernels remain limited to 32.
Alternate operator conversion/buffers are guarded by a conservative
512 MiB / free-memory budget. Alignment, padding and allocation failures
retain the original CSR path.

Trials execute 16 recurrence steps with previous-vector reads and moment
reduction on deterministic scratch vectors. They do not consume stochastic
probe streams or alter accumulated production moments. A one-RHS reference
checks scratch quadratic moments before accepting a layout/kernel candidate.
The search refines competitive widths per layout, includes conversion
cost in the task estimate, and retains bounded performance choices.
Task estimates count complete batches and the actual final partial batch
separately. A short tail gets its own width/kernel/grid plan before any
production moment is accumulated; it does not retain a padded 64-RHS layout
for only 16 active vectors. The report includes a tail-selection line.

Measured chunk costs are reused across matching CSR patterns, layouts,
active-RHS counts and launch configurations. The reduction mode (one or
multiple projectors) is part of the key; cost estimates may be shared
between different multi-projector counts. Production timing updates these
performance estimates. At most 512 chunk samples/device are retained, and
an actual CSR pattern change invalidates both samples and plan choices.
The selected-plan line reports reused versus newly measured chunks.
Packed 20/80-RHS candidates process five RHS per physical lane (4/16
physical lanes per row). These compact widths are trial-selected alongside
the power-of-two widths and retain independent per-RHS moment reductions.
RNG streams, projector ordering and moment normalization are unchanged.
The 80-RHS candidate obeys the same scratch-memory budget.

Each width is screened at grid 512 and an SM-scaled grid before pruning.
The two leaders and a third candidate within 8% are refined further.
This avoids excluding a packed width solely because it performed poorly
at grid 512. The compact kernels use the existing scratch-moment
validation and ordinary-launch/graph fallbacks.

These estimates are not full independent spectral benchmarks.

CUDA Graph trials compare ordinary and captured 16-step chunks, verify
scratch moments, and account for graph creation cost. Only an observed
gain above the selection threshold enables captured recurrence chunks.
The first Chebyshev step, moment reductions and short tails stay outside
the graph. Capture failure keeps ordinary launches. Both accepted and rejected graph
decisions are cached with the selected plan, so ordinary execution does not
trigger another graph trial at every K.

The timing report prints per-layout best trial time (chunk16+reduce_ms),
preparation cost, estimated task time, selected width/kernel/grid/layout,
graph comparison and per-production-batch recurrence/reduction seconds.
Aggregate GPU trial, layout preparation, validation and graph-build costs
are separate from production recurrence/reduction counters. CUDA task/wall totals
include tuning. The stream kernel total covers production segments;
GPU trial chunks (including warmup) are reported separately. Overlapping
host/device timers must not be added together. Diagnostic storage is capped at 256
lines per run, with an explicit omission count. Scalar Jackson DOS and spectral output additionally report reconstruction
compute, text formatting/write/close, and band-edge analysis separately.
Tetrahedron post-processing retains its separate existing timer.
No input syntax changes
are required; send the complete timing report for comparison.

Scalar cache discovery inspects metadata; payload reads and checksum
validation occur in the active output stage. Invalid entries fall back to
the alternate cache or computation, with the decision shared across MPI
ranks. This avoids reading every payload twice or preloading other stages.

K-space sampling
----------------

Use ``k-sampling`` for integration, independently of the spectral path.

.. list-table::
   :header-rows: 1
   :widths: 29 19 52

   * - Keyword
     - Default
     - Use
   * - ``method``
     - ``wedge``
     - TiberCAD irreducible-wedge mesh, or ``gmp`` periodic generalized
       Monkhorst--Pack grid [KPMGmp]_. ``iai`` selects adaptive optical photon
       integration; other observables and automatic Fermi retain a fixed grid.
   * - ``atomistic_structure``
     - Inferred
     - Provider structure, or the sole device structure if the provider has none.
   * - ``number_of_elements``
     - ``(4, 4, 4)``
     - Positive subdivisions for wedge sampling. Nonperiodic axes are ignored.
       Isolated structures use Gamma; continuum 1D/2D uses the last entries.
   * - ``write_k_mesh``
     - ``false``
     - Export integration points/mesh in Cartesian nm^-1 coordinates.
   * - ``min_distance``
     - ``0``
     - GMP: minimum real-space sampling-superlattice distance, in angstrom.
   * - ``min_total_kpoints``
     - ``1``
     - GMP: minimum full-grid point count before symmetry reduction.
       Supply this or ``min_distance``.
   * - ``shift``
     - ``gamma``
     - GMP: include Gamma, or ``auto`` to consider half-grid shifts.
   * - ``symmetry``
     - ``none``
     - GMP: ``none``, ``time_reversal``, ``crystal`` or
       ``crystal_and_time_reversal``.
   * - ``symmetry_tolerance``
     - ``1e-5``
     - GMP structural-symmetry distance tolerance, in angstrom.

GMP requires a fully periodic 3D Atomistic structure; do not combine it
with ``number_of_elements``. Select only symmetries valid for the
Hamiltonian, including applied fields. The code cannot infer this from
atomic geometry alone. Lattice and orientation options retain the provider's
Kspace conventions; ``k_space_dimension`` is inferred for Atomistic structures.
Example::

  k-sampling
  {
    method = gmp
    min_total_kpoints = 64
    symmetry = crystal_and_time_reversal
  }

LDOS uses its own full-cell quadrature without spatial symmetry reduction.
Optics also disables spatial reduction because a fixed polarization is
not a scalar. Explicitly requested GMP time reversal is retained in both
cases and must be physically valid. Neither output changes the DOS mesh.

DOS and LDOS
------------

``DOS`` sets a common energy grid for DOS and LDOS, even for an LDOS-only
run. All settings are optional.

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Keyword
     - Default
     - Use
   * - ``energy_window``
     - Full spectrum
     - ``(lower, upper)`` output limits, increasing finite energies.
   * - ``num_energy_points``
     - ``1001``
     - Equally spaced bin edges including endpoints; integer >= 2.
   * - ``tetrahedron``
     - ``false``
     - Add experimental spectral-quantile tetrahedron DOS/LDOS in 3D.
   * - ``tetrahedron_quantiles``
     - Automatic
     - Four per Hamiltonian state, bounded to 128--1024; override >= 2.
   * - ``tetrahedron_gap_energy``
     - Automatic search
     - A candidate split energy inside a gap. It must pass an IDOS check.

Tetrahedra interpolate equal-spectral-weight quantile energies, not explicit
eigenstate bands. The method conserves spectral weight but needs convergence
checks near crossings, curved edges and features with weak weight.
Increasing quantiles cannot compensate for unresolved Jackson broadening.

Select LDOS atoms separately::

  plot = (dos, ldos)

  DOS
  {
    energy_window = (-2, 4)
  }

  LDOS
  {
    atom_list = (Ga, N, 25:40, 100)
  }

``LDOS.atom_list`` defaults to ``all``. It accepts element symbols,
original 1-based indices and inclusive ranges, in any combination.
Duplicates are removed; invalid/missing atoms produce warnings. An empty
selection skips LDOS. All atoms can be expensive: each selected orbital
needs a recurrence.

LDOS requires unpassivated ``empirical_tb`` with the same consecutive
spin-orbital basis on every atom. It gives atomic, orbital-summed spectral
weights. The sum over all atoms approaches DOS as the two quadratures
and stochastic/quantile estimates converge; finite-grid results can differ.

Additional electronic observables
---------------------------------

These outputs reuse scalar or atomic moments. They add no Hamiltonian
products when the corresponding DOS/LDOS moments are already being computed.
Selecting all atoms still costs one local recurrence per basis orbital;
a grouped PDOS run currently has the same local-probe cost as LDOS for the
selected atoms. It is not a stochastic grouped-trace shortcut.

Population and atomic charge
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For example, for an orthogonal GaAs ETB basis::

  plot = (atomic_population, atomic_charge)

  LDOS
  {
    atom_list = (1:20, 35)
  }

  Occupation
  {
    fermi_energy = 0.0
    temperature = (0, 300)
  }

  Charge
  {
    Reference Ga { electrons = 3 }
    Reference As { electrons = 5 }
  }

The reference counts are examples for the represented valence basis, not
nuclear charges. Choose them consistently with the Hamiltonian model.
Every selected species needs a Reference when atomic_charge is requested.
Population alone needs no reference counts. The existing LDOS restrictions
(unpassivated ETB, common consecutive basis on all atoms) still apply.
Atomic sums and the stochastic thermodynamic N approach one another as their
quadratures and trace estimates converge; finite-grid results can differ.

For each selected atom, N is the sum of occupied basis-orbital weights;
the reported charge is q/e = reference_electrons - N. Each represented
spin-orbital is counted once. This basis population is not a Bader charge
and does not feed back into H or Poisson automatically.

Occupation is shared by population/charge and thermodynamics, and is separate
from optical occupations. fermi_energy is required and accepts one finite
value or a list (eV); temperature defaults to 300 K and accepts a nonnegative
scalar or list. All temperature/Fermi combinations are evaluated, with
temperature outermost. These are prescribed chemical potentials; the existing
optics auto-Fermi solver remains independent.

The moment functional integrates the full Jackson spectral measure, before
the batch moments are discarded. DOS.energy_window, its number of points,
and tetrahedron reconstruction do not truncate or alter the populations.
No atomic moment cache is introduced.

All these integrals retain finite Jackson resolution: broadening is not
physical temperature and can create artificial in-gap response. In particular,
do not use tiny population differences or intrinsic carrier tails without
moment-order convergence; the existing projected optical carrier quadrature
is the appropriate separate route for tiny thermal n/p. At zero temperature,
the occupation coefficients are analytic; at finite temperature, bounded
cosine quadrature is refined until the retained coefficients agree.

Thermodynamics and quantum capacitance
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use plot = (thermodynamics) with the same Occupation block. This computes

* N = Tr[f(H)], electron count per simulation cell.
* U_band = Tr[H f(H)], band energy in eV.
* S = -k_B Tr[f log(f) + (1-f) log(1-f)], in eV/K.
* F = U_band - T*S and Omega = F - mu*N, in eV.
* chi = dN/dmu at fixed H, in 1/eV.
* Cq = e^2*chi/(joules per eV), in farads per simulation cell.

They use the DOS integration grid and scalar moment cache, without writing
a DOS file unless dos is also requested. Each k-point retains its own scaling
when constructing the integration coefficients. No extra spin factor is used.

U_band, F and Omega omit ionic, repulsive and double-counting energies;
they are not total material energies. F corresponds to the computed N at
each prescribed (mu,T); a temperature sweep does not hold N fixed.
Cq excludes geometric capacitance and electrostatic screening; divide by
the appropriate area/volume only when such a normalization is intended.

The maximum central Jackson width is recorded in the output. At T=0, chi
is the broadened DOS at mu, not an exact level count or a sharp-gap response.
A chemical potential exactly on a scaling endpoint is rejected for the
zero-temperature response. Finite-temperature quadrature has a bounded
workspace and rejects unresolved thermal scales rather than returning an
unchecked integral. The retained coefficient bank is capped at 64 MiB,
the occupation sweep at 256 combinations, and moment integrals at 65536
moments. Temporary FFT workspace is additional. These numerical limits do
not replace convergence in moment count, probes and k-grid.

Grouped PDOS and local statistics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For element groups, no PDOS block is needed::

  plot = (pdos, ldos_statistics)
  LDOS { atom_list = all }

PDOS.group_by defaults to element; region and all are alternatives.
To specify layers, interfaces or custom atom sets, use named groups instead::

  PDOS
  {
    Group well { regions = QuantumWell }
    Group interface { atom_list = (25:40, 100) }
    Group Ga_in_well
    {
      regions = QuantumWell
      atom_list = Ga
    }
  }

Named groups may overlap; atom_list and regions within a group are intersected.
All groups are also intersected with the common LDOS.atom_list selection.
Empty groups and invalid explicit group selectors are errors. Do not combine
group_by with Group blocks. Region assignment uses each atom's owning mesh
element. PDOS is summed over atoms and all their orbitals, in states/eV;
an element/region partition sums back to the selected-atom LDOS. Overlapping
groups deliberately count shared atoms more than once. Orbital/spin-resolved
PDOS is not part of this extension.

Statistics are computed from each atom's k-integrated, bin-averaged LDOS:
arithmetic mean, population standard deviation (divisor n_atoms), geometric
mean (typical DOS), log of that mean, zero fraction, minimum and maximum.
The log uses the density unit 1 state/eV/atom. Exact zeros give typical=0
and log_typical=-inf; no arbitrary positive floor is inserted. Log output
retains information when exponentiation would underflow.

Compare equivalent groups and vary system size, spectral resolution and
disorder realizations before interpreting localization. A typical DOS from
one finite sample is a diagnostic, not an eigenstate IPR or a proof of an
Anderson transition. Group statistics do not average different disorder
realizations automatically.

Green functions from the same moments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use plot = (greens_function, local_greens_function) and::

  GreenFunction
  {
    eta = 0.1
    tolerance = 1e-6
  }

eta is required, finite and positive, in eV. The global output is the trace
per simulation cell of (E+i*eta-H)^-1; the local output is its trace over
all basis orbitals of each atom selected by LDOS.atom_list. Neither is the
full matrix of orbital-to-orbital Green-function elements. These are closed
Hamiltonian resolvents, without contact self-energies.

Both use DOS.energy_window/num_energy_points as energy nodes (not bin
averages), and require Gershgorin spectral bounds. Coefficients are evaluated
directly at complex energy, without Jackson damping. Thus -Im(G)/pi is a
Lorentz-broadened density, not the Jackson LDOS with a renamed kernel.
The global output reuses scalar cache records; local moments are consumed
in their existing batch and are not cached.

A geometric-series remainder bounds Chebyshev truncation. tolerance
(default 1e-6, strictly between 0 and 1) bounds eta*tail_bound/mu_0, relative
to the norm upper bound mu_0/eta, not pointwise relative error in G.
Insufficient moments cause an explicit error: increase Solver.num_moments
or eta. The reported bound excludes stochastic trace, floating-point,
finite-size and Hamiltonian-model errors.

kpm_greens_function.dat contains E_eV, ReG_per_eV, ImG_per_eV,
rho_states_per_eV, tail_bound_per_eV. kpm_local_greens_function.dat adds the
original atom index after energy. Local reconstruction uses bounded
coefficient vectors and a temporary mapped accumulator, rather than storing
moments for the entire atom/energy grid.

New output files
~~~~~~~~~~~~~~~~

* kpm_atomic_population.dat: mu_eV, T_K, original 1-based atom index, N,
  followed by q/e when atomic_charge is requested. Atom/species/geometry
  and reference counts are given in comments. Both population plot names
  share this single table.
* kpm_thermodynamics.dat: mu_eV, T_K, N, U_band_eV, S_eV_per_K, F_eV,
  Omega_eV, chi_per_eV, Cq_F.
* kpm_pdos.dat: energy midpoint, group ID, method ID, summed PDOS.
* kpm_ldos_statistics.dat: energy midpoint, group ID, method ID, atom count,
  mean, standard deviation, typical DOS, log_typical, zero fraction, min, max.

Group definitions are in file comments; method 1 is Jackson and method 2
is tetrahedron (only when enabled). PDOS/statistics use the DOS/LDOS output
bins and may have both methods. Population/thermodynamics always use the
full-spectrum Jackson moment functional. Local-only outputs do not write
kpm_ldos.dat or its viewer unless ldos is explicitly requested.

Spectral function and unfolding
-------------------------------

Set ``plot = (spectral_function)`` and add a module-level path block::

  Dispersion
  {
    k-path = G-X-L-G
    number_of_nodes = 100
    energy_window = (-2, 4)
    num_energy_points = 1501
    unfold_to = Quantum
  }

Omit ``unfold_to`` for the simulation-cell spectrum. With unfolding,
``Quantum`` names a region supplying the reference material. As in ETB,
a named ``unfold_to`` material sub-block is also accepted.

.. list-table::
   :header-rows: 1
   :widths: 31 19 50

   * - Keyword
     - Default
     - Use
   * - ``k-path``
     - Required
     - Named symmetry points, with at least two distinct consecutive points.
   * - ``number_of_nodes``
     - ``20``
     - Scalar distributed by path length, or a tuple of counts per segment.
       Every segment retains both endpoints.
   * - ``number_of_nodes_per_segment``
     - Unset
     - Uniform count per segment; each count must be >= 2.
   * - ``unfold_to``
     - Unset
     - Reference region/material for ETB unfolding.
   * - ``optimize_unfolding_nodes``
     - ``false``
     - Adjust counts to a nearby mesh that reuses folded Hamiltonians.
   * - ``energy_window``
     - Full spectrum
     - Output limits for the path, independent of ``DOS.energy_window``.
   * - ``num_energy_points``
     - ``1001``
     - Energy nodes per path point; integer >= 2.
   * - ``guess_midgap_energy``
     - Unset
     - Enable a peak-based band-edge/gap estimate around this energy.
   * - ``band_edge_peak_threshold``
     - ``0.01``
     - Minimum peak contrast relative to the local spectral maximum; [0,1).
   * - ``write_PC_mesh``, ``write_SC_mesh``
     - Unset
     - Reference/supercell mesh export, with the same arguments as ETB.
   * - ``write_k_points``
     - Unset
     - ETB-compatible path-point export filename.

Unfolding uses actual atomic positions, the ETB strain transformation and
one H per folded supercell K. It requires an unpassivated ETB supercell
with a common ordered spin-orbital basis. Reference projectors keep
independent seeds and moments while sharing H and bounded batches.
For nonmagnetic ETB, representative grouping also uses time reversal.

Node optimization checks folded branch endpoints as well as Hamiltonian
reuse. Leave it disabled when exact user-specified path sampling is needed.
The gap report identifies spectral-peak candidates on the sampled path;
Jackson tails, weak weights and missing k-points can affect the result.
It is not a guaranteed fundamental or optical gap.

Optical response
----------------

Optics currently requires a fully periodic 3D ``empirical_tb`` provider.
For absorption::

  plot = (optical_absorption)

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

The numbers are examples, not material-independent windows or converged
settings. Windows must be ordered and disjoint. Place the interval between
the upper VB and lower CB limits inside an empty physical gap. Emission
and auto Fermi require a positive separation. With touching windows the
trace uses a Jackson approximation to a sharp band projector.

Physical and output settings in ``optics``:

.. list-table::
   :header-rows: 1
   :widths: 34 19 47

   * - Keyword
     - Default
     - Use
   * - ``valence_window``, ``conduction_window``
     - Required
     - Initial/final electron-energy ranges.
   * - ``photon_energy_window``
     - Required
     - Positive, increasing photon-energy limits.
   * - ``refractive_index``
     - Required for rates
     - Positive real background index; not required for transition density alone.
   * - ``polarization``
     - ``isotropic``
     - Average x/y/z, or a normalized real three-vector.
   * - ``temperature``
     - ``300``
     - Temperature in kelvin, >= 0.
   * - ``fermi_energy``
     - Unset
     - Equilibrium chemical potential, or ``auto`` for charge neutrality.
   * - ``electron_quasi_fermi_energy``,
       ``valence_quasi_fermi_energy``
     - Unset
     - Supply both for injected carriers; mutually exclusive with ``fermi_energy``.
   * - ``ionized_doping``
     - ``0``
     - Signed ionized donor-minus-acceptor density in cm^-3; auto Fermi only.
   * - ``num_photon_energy_points``
     - ``501``
     - Photon grid including endpoints; integer >= 2.
   * - ``num_energy_bins``
     - ``(2*M, 2*M)``
     - Initial/final reconstruction bins. One integer uses the same count
       on both axes; each >= 2. M is the optical moment count.
       FastCheb derives a common step as the smaller requested bin width;
       the wider window may therefore use more bins than requested. Unused by TBPM.

The default ``optics.Solver.method = auto`` selects FastCheb for photon
spectra (absorption, gain and spontaneous emission), and ``two_energy``
when the full ``optical_transitions`` map is requested. Explicit
``method = two_energy`` retains the general two-energy benchmark;
``method = fastcheb`` requests the photon-only path. ``method = tbpm`` selects
Chebyshev time propagation and Fourier reconstruction on CPU or CUDA.
The finite-frequency
FastCheb extension still requires the convergence checks below.

Numerical settings in ``optics.Solver``:

.. list-table::
   :header-rows: 1
   :widths: 34 19 47

   * - Keyword
     - Default
     - Use
   * - ``method``
     - ``auto``
     - Select by requested outputs, or explicitly ``two_energy`` / ``fastcheb`` / ``tbpm``.
   * - ``num_moments``
     - ``256``
     - Optical order, 2--46340; independent of scalar KPM order.
   * - ``tbpm_broadening_eV``
     - ``0`` (automatic)
     - TBPM Gaussian energy standard deviation sigma; 0 uses pi*half_width/M.
   * - ``tbpm_time_step_fs``
     - ``0`` (automatic)
     - TBPM time step in fs; 0 selects a Nyquist-safe step. Explicit values
       must satisfy the shared spectral-bound and Gaussian-tail limit.
   * - ``num_random_vectors``
     - ``8``
     - Optical probes per k/channel; integer >= 1.
   * - ``seed``
     - Scalar seed
     - Positive seed; inherits ``Solver.seed``.
   * - ``workspace_mb``
     - ``auto``
     - Automatic RAM/VRAM budget, or a positive explicit budget in MiB.
   * - ``block_size``
     - ``auto``
     - Automatic recurrence/contraction tile, or a positive explicit maximum.
   * - ``fermi_num_random_vectors``
     - Optical probes
     - Auto-Fermi trace probes; small matrices can use the complete basis.
   * - ``fermi_max_lanczos_steps``
     - ``512``
     - Adaptive quadrature limit, 16--4096.
   * - ``fermi_tolerance``
     - ``1e-6``
     - Positive Fermi-energy convergence tolerance, in eV.
   * - ``fermi_density_tolerance``
     - ``1e-3``
     - Relative density convergence tolerance, strictly between 0 and 1.

Ordinary inputs can omit ``workspace_mb`` and ``block_size``, or set both
to ``auto``. Numeric values remain explicit overrides. Automatic workspace
selection uses available host RAM and Linux job/container memory limits,
reserves the unavoidable two-energy/output arrays, then takes a conservative
fraction of the remaining headroom (up to 8 GiB). GPU runs also limit this
budget to half the currently free VRAM. Unknown host limits use a 512 MiB
fallback. Tile sizes are derived from the selected budget and vector size;
there is no expensive run of both algorithms to select a tile.
These are resource heuristics, not a guarantee of globally optimal timing.
The budget excludes CSR operators, mapped histories and mandatory outputs;
it is not a bound on total RSS. Explicit very small budgets can still
require spill storage or fail if even the live vectors do not fit.

With no occupation setting, VB is filled and CB empty: absorption needs
no carrier prepass, emission is zero, and gain is minus absorption.
Both quasi-Fermi energies describe electron occupations, including the VB;
holes are missing VB electrons.

With ``fermi_energy = auto``, stochastic Lanczos quadrature [KPMSLQ]_
solves ``n - p = ionized_doping``. It counts the full represented
Hamiltonian spectrum, not just the outer optical windows, and introduces
no extra spin factor. Doping is a physical input, not inferred from species.
At zero temperature and zero doping, the gap midpoint is a convention and
no density prepass is needed. Nonzero doping requires positive temperature.
Auto Fermi describes equilibrium, not photoexcited carrier populations.

The prepass adaptively refines quadrature order, but its tolerances do not
bound stochastic error. Check the reported Fermi sampling uncertainty.
Unresolved band separation or carrier precision produces an explicit failure.
Carrier quadratures are recomputed even when optical moments are cached.

Optical moments have two energy indices. For a VB state v and a CB state c,
let f_v and f_c be their electron occupations. The forward transition
carries f_v (1 - f_c) and the reverse transition carries f_c (1 - f_v).
Net absorption uses their difference f_v - f_c. Spontaneous emission
reuses the reverse weight with its own photon prefactor. Both weights
act on H before Jackson broadening. The photon integral uses the resulting
density directly. The transition-density file contains interband matrix
elements without carrier occupations. At zero temperature a Fermi step
outside a band's support needs no additional Jackson damping. An unresolved
positive-temperature filter produces an error instead of a silent zero table.

One enclosing spectral interval across k permits a single reconstruction
for each weight. With absorption/gain alone, the code subtracts the reverse
moment table first and reconstructs just the net density. The common interval
can give a larger Jackson width than local per-k bounds at fixed order.
For multiple k points an initial H sweep provides the bounds. The automatic
Fermi prepass then uses one band filter across the mesh. Finite-probe
estimates can be negative and are reported without clipping.

The background-index approximation excludes excitons, phonon-assisted
transitions, cavities, extraction and local-field corrections.
This is an independent-particle interband spectrum, not a full PL model.

Adaptive optical k integration (experimental)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Photon spectra can use nested iterated adaptive integration (IAI), following
the integration strategy of [KPMIAI]_. Enable it inside the optics block::

  optics
  {
    # Keep the existing windows, occupations and Solver settings.
    k-sampling
    {
      method = iai
      refinement_target = band_edge  # automatic absorption-onset priority (default with absorption/gain)
      relative_tolerance = 0.02
      max_k_points = 4096
      max_depth = 12
    }
  }

The same IAI settings may instead be placed in the module-level
``k-sampling`` block, alongside ``optics``. There, ``method = iai``
selects adaptive optics and retains the fixed wedge/periodic grid for other
observables and automatic Fermi. It requires a requested optical photon
output. Explicit ``optics.k-sampling`` entries take precedence over the
module-level IAI settings, including an explicit ``method = fixed``.
To retain GMP for the independent fixed-grid work, keep ``method = gmp``
at module scope and select IAI inside ``optics.k-sampling``.

The optical default is ``method = fixed``, which retains the module's
configured integration grid. Optical IAI does not change DOS, spectral
functions or unfolding. IAI supports photon absorption, gain and spontaneous
emission with either optical solver on CPU or CUDA. The full
``optical_transitions`` energy-energy map currently requires fixed sampling.

IAI integrates the full primitive reciprocal parallelepiped in fractional
coordinates, with unit normalized measure and no spatial symmetry reduction.
It nests adaptive one-dimensional Gauss(3)/Kronrod(7) rules in the three
coordinates. Every sampled k evaluates all requested photon energies and
polarizations together; all photon outputs share that adaptive computation.
The first complete rule uses 343 k points. A persistent tree retains every
accepted nested one-dimensional rule. Refinement is scheduled by its
contribution to the global error per estimated new k evaluation, across all
three coordinates. An inner slice is not forced to converge before other
parts of the BZ can improve. A completed interval split updates all ancestor
marginals immediately; a work limit therefore returns the current committed
3D rule rather than reverting to the initial 343-point tensor rule.

A small fixed bounds prepass is additional work. IAI can cost more than an
intentionally coarse uniform grid; compare at the same converged accuracy.

``refinement_target = band_edge`` is the default when absorption or gain
is requested. It automatically estimates an optical onset from the current
net absorption, then concentrates the quadrature error norm on the edge.
No photon sub-window or guessed gap is required:

* Each complete rule updates the onset estimate. The detector smooths only
  a private, positive-part copy of net absorption, using a resolution scale
  equal to the largest of the photon spacing, energy-bin widths and twice
  the approximate Jackson width per energy axis.
* It selects the first feature reaching 0.1% of the largest smoothed signal
  and followed by a 20% decline; a monotone response uses its largest signal.
  The onset proxy is the interpolated rising crossing of 1% of that feature.
  These thresholds suppress small tails but do not define a fundamental gap.
* The edge interval extends from the lower photon boundary through onset
  plus max(8 resolution widths, 20% of the onset energy). Keeping the lower
  part in the error norm guards against discovery of a lower onset.
  The primary norm includes the 1/photon-energy absorption prefactor;
  larger peaks outside the current interval cannot set its error scale.
* Both primary and broadened auxiliary edge errors must pass their
  tolerances. The onset must stay within one resolution width, and the
  maximum change of the unsmoothed edge spectrum must stay below
  ``relative_tolerance`` of its edge maximum for three accepted refinements.
  Comparisons use the same reference spectrum until it changes significantly,
  rather than allowing repeated small changes to accumulate unnoticed.
* After the edge stabilizes, successive photon-energy bands are added
  above it, with independent error scales. Previously covered bands stay
  controlled. A significant onset/edge-spectrum change returns priority
  to the edge. All requested channels must pass the full-range criterion
  before the entire calculation reports convergence.

Every sampled k still evaluates the full requested photon range; this
strategy changes which k-interval is refined next, not the physical
integrand or the output range. It does not choose k points from band
eigenvalues or explicitly construct an isoenergy surface. If positive
absorption is absent or the estimated onset reaches the lower photon
boundary, the onset is reported as unresolved and refinement uses the
whole range. Gain-dominated spectra, weak/disorder tails and very weak
allowed transitions can make this heuristic unsuitable: inspect the live
spectrum and converge moments, probes and energy bins separately.

Use ``refinement_target = all`` for the whole-spectrum criterion. This is
also the default for emission-only runs; ``band_edge`` requires an absorption
or gain output. The option is inherited/overridden in the same way as other
IAI settings at module and optics scope.

``relative_tolerance`` defaults to 0.02 and must lie in [1e-8,1). Each active
spectrum/window uses a maximum norm relative to its own maximum absolute
integrated value. This does not guarantee relative accuracy in each weak
bin. With ``all``, these norms use photon-transition densities before optical
prefactors. Net absorption and emission have independent full-range scales;
both are checked before full convergence. Inner errors are propagated
through the outer rules.

``max_k_points`` defaults to 4096 (range 343--10000000) and bounds attempted
optical sample evaluations, including recomputation after cache eviction or
spectral-bound expansion. ``max_depth`` defaults to 12 (range 1--24) per
one-dimensional interval. A split is started only if its complete replacement
rules fit the remaining work and quadrature-memory budgets. Exhaustion
retains the current committed covering quadrature and explicitly reports
``QUADRATURE NOT CONVERGED``; output
headers then contain ``k_quadrature_converged: false``. An insufficient
budget to complete a new spectral-scale restart produces an error.

A second, broader response guides refinement to reduce the risk of missing
narrow transitions between nodes. It uses Jackson order min(M,64), at most
64 bins per energy axis, 17 photon nodes, and the same population filters
and probes. Its independent relative quadrature tolerance is max(0.05,
relative_tolerance). CPU FastCheb/exact-grid batches and uncached small-H CUDA FastCheb project
the already computed histories for this guide, with no second recurrence.
CUDA retains separate main/guide FFT plans. Full two-energy tables supply
their low-order moment block, without repeating the recurrence or large
moment contraction. The remaining streaming/cache paths use a short CPU
guide recurrence after the main record or batch completes. This is a KPM
adaptation of auxiliary integration, not the paper's Green-function
auxiliary or a rigorous peak-exclusion guarantee.

Random probes are identical across k for a given seed/polarization, making
the finite-probe integrand smooth enough for adaptive quadrature. Converge
probe count separately and vary seeds to assess stochastic uncertainty.
IAI's quadrature error excludes probe noise, occupation-filter error,
Jackson broadening and energy-bin discretization. The published small-
broadening performance estimates for Green-function integrands do not
establish a KPM speedup.

Spectral bounds are checked at every new k. If the enclosing interval needs
expansion, all scale-dependent quadrature values, plans, filters and staged
cache records are discarded and the calculation restarts on the enlarged
common interval. At most eight expansions are allowed, and they share the
same work budget. This avoids mixing different finite-M kernels across k.
Automatic Fermi neutrality, when requested, still uses the independently
configured fixed module k grid and needs its own k-convergence check.

The persistent quadrature tree and in-memory LRU share a budget of the
smaller of 128 MiB and 2% of the optical workspace. Active spectra are held
by the tree and shared with cache entries; cache eviction cannot discard an
accepted quadrature leaf. Marginals and temporary replacement rules are
also budgeted. If a replacement cannot fit, IAI tries smaller eligible
refinements or stops with ``quadrature workspace limit``. The initial tree
needs storage for 343 spectra, its marginals and scratch buffers.
IAI disk records have their own common-probe signature and
files ``kpm_optics_iai_fastcheb_cache.bin`` or ``kpm_optics_iai_cache.bin``.
Fixed-grid cache files retain their existing formats. Per-record disk
caching retains the existing moment/history fallback rules, which can be
slower than the uncached CPU grouped/grid path.

IAI writes a complete live snapshot after the initial 343-point rule and
after every committed interval refinement. Requested outputs use
``kpm_optical_absorption_live.dat``, ``kpm_optical_gain_live.dat`` and
``kpm_spontaneous_emission_live.dat``. Columns and normalization match the
final spectra; negative finite-probe values are preserved. Each file is
written to a temporary path and atomically renamed, so a plotting process
does not read a half-written spectrum. Standard output files are still
written at completion.

``kpm_optics_iai_progress.dat`` is truncated at run start and appended/closed
after all live files for each frame have been replaced. It records frame,
restart, refinement/evaluation/active counts, elapsed time, estimated onset,
resolution, onset shift, unsmoothed edge-spectrum change, primary/auxiliary
edge errors, target-error/tolerance ratio, edge stability, current frontier
and completion flags. A target ratio <=1 passes the current active error
norms; edge stability additionally requires the three refinement checks.
The same diagnostics are logged after each refinement. File headers carry
the frame number and convergence state. A spectral-bound restart resets the
onset/stability controller; the preceding live frame remains readable until
the new scale has a complete rule. Compare frames within the same restart.

To finish early while preserving normal final output and provider cleanup,
create ``kpm_optics_iai.stop`` in the output directory. It is checked at
complete-rule boundaries. A requested stop returns the current rule with
full convergence false. Remove the stop file before the next run. Merely
finding a stable edge does not imply convergence of higher energies or of
emission; check ``band_edge_stable`` separately from ``converged``.

``kpm_optics_k_quadrature.dat`` reports the convergence flag, evaluated and
active quadrature k-point counts, committed refinements per coordinate,
cache hits, onset/stability/frontier metadata and estimated full-range
relative errors for each primary/auxiliary spectrum. Evaluated points include rejected/replaced rules and spectral
restarts; active points describe the covering rule actually used in the
output. Per-photon absolute errors are reported for bare, net and reverse
transition densities. Units are (m/s)^2/(m^3 eV). The bare column controls
filled-VB absorption; a zero unused column carries no convergence claim.
For an analytically empty response, no quadrature is needed and the
ordinary output is zero. Compare IAI against a converged fixed-grid run,
then tighten tolerance and check probes/moments/energy bins independently.

FastCheb photon contraction
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The FastCheb paper [FastCheb2024]_ establishes a vector-first Fourier-Chebyshev
contraction for DC response. The finite-frequency implementation here extends
that idea; it is not the DC formula used with a photon argument substituted.
For each stochastic probe the same recurrence and population filters produce
``L_m = P T_m(H) sqrt(w_i(H)) r`` and
``R_n = T_n(H) w_f(H) P sqrt(w_i(H)) r``.
The ordinary implementation first forms ``Re(L_m^dagger R_n)``.
FastCheb instead transforms each vector sequence to energy space before
contracting it. Jackson factors, band projectors, probe phases, forward and
reverse occupations, polarization averaging and cell normalization agree
between the methods. Neither method diagonalizes H.

An oversampled angular FFT evaluates the sine antiderivative of the retained
Jackson series. A 24-point local interpolation at energy-bin boundaries gives
bin integrals; the angular FFT has at least 16 samples per retained order.
CPU FFT plans cache bit reversal and stage twiddles across rows and records,
with vectorizable butterflies and no trigonometric calls in the hot loop.
For orders at least 64 and at most 4096 total initial/final bins, CPU runs
instead use BLAS vector-to-bin projection when the precomputed bases and
projected vectors fit within 40 percent of the transform budget. These bases
are the analytic integrals of the same Jackson polynomials over each bin,
including partial last bins. This removes the oversampled angular FFTs,
retains the bin-average quadrature, and forms no two-energy moment table.
The log reports ``projection = BLAS bin integrals`` or ``planned FFT``.
GPU runs can use the same analytic bases with cuBLAS and pack projected
columns into rows for the energy cuFFT. If the device basis budget is too
small or optional basis allocation fails, the angular cuFFT path is kept.
The runtime report counts actual cuBLAS and angular-cuFFT projection rows,
including partial batches; the initial log describes the requested plan.
cuBLAS projection batches can grow up to 1024 rows when workspace permits,
while angular FFT batches retain the smaller limit. GPU projected vectors
are batched on device rather than allocated for all orbital/probe rows on host.
This is a numerical implementation choice, not Hamiltonian diagonalization.
The implementation represents each energy-space vector by its constant bin
average. Zero-padded energy FFTs then evaluate its cross-correlation with the
other vector. Exact interval overlaps handle off-grid photon energies and
partial bins at window boundaries, without circular wrap-around.

This energy quadrature differs from ``two_energy``'s bilinear interpolation
of the reconstructed two-energy density. At finite bin width the spectra are
not expected to agree to roundoff. At fixed moments and probes, refine
``num_energy_bins`` in both methods until the spectra agree to the desired
accuracy. Next check moment and probe convergence separately. With an energy
grid proportional to M, vector transforms and correlation take
O(D R M log M) work for the FFT path, besides population filtering and sparse
recurrences. The optional BLAS path costs O(D R M N_E) and is intended for
moderate energy grids; its energy correlation still uses zero-padded FFTs.
There is no M-by-M moment table or two-dimensional energy map in FastCheb.

CPU FFTs run across orbital/probe rows with OpenMP. GPU runs use cuBLAS and
cuFFT, which are linked with the CUDA core. Small-H fused batches feed their
resident histories directly to the chosen projection. Large histories use reclaimable host backing
and bounded GPU upload/FFT batches. GPU plans, factors and work buffers are
reused across compatible records. ``workspace_mb`` bounds FFT worker/tile
storage; CSR data, mapped histories and output vectors remain separate.
The final inverse correlation FFT and interval-overlap evaluation are on CPU.
Timings report the combined projection/FFT/correlation work, including the
separate CPU BLAS projection subtime when applicable, included in optical time
and, for GPU runs, CUDA time; do not add these times together.

The finite-frequency extension requires independent numerical and
performance validation for the intended system. A smaller output/cache
does not by itself imply a measured speedup. Algorithm selection does not
replace moment, bin, probe or k-grid convergence checks.
For a first comparison use the same k-grid, moments, probes, seed, windows,
occupations and polarization, with separate output directories and caches.
Include CPU/GPU agreement, absorption with and without emission output,
ground-state zero emission, equilibrium and inverted populations, unequal
window widths, photon endpoints, and cold/warm cache runs. These are a
validation protocol, not a claim that those runs have been performed.

.. [FastCheb2024] S. Gimenez de Castro et al.,
   *Fast Fourier-Chebyshev Approach to Real-Space Simulations of the Kubo Formula*,
   Phys. Rev. Lett. **132**, 076302 (2024), doi:10.1103/PhysRevLett.132.076302.

TBPM time propagation
---------------------

Set ``optics.Solver.method = tbpm`` to compute absorption, gain and
spontaneous emission by time propagation, following the general TBPM/Kubo
approach of [TBPM2010]_. This implementation supports CPU OpenMP and CUDA.
It uses the same Hamiltonian/velocity providers, occupations, normalized
k/polarization weights and physical optical prefactors as the other solvers.
The full ``optical_transitions`` energy-energy map is unavailable.
Use fixed optical k-sampling; combining TBPM with IAI is currently rejected.

For each occupation weight, let A and B be the initial/final polynomial
amplitudes, including band separation, square-root occupation and interval
window filters. For a random phase probe r, form a=A r and b=B^2 v a, then
propagate both with U(tau)=exp(-i H tau), where tau=t/hbar. The sampled
correlation is <a(tau)|v|b(tau)>. Both positive and negative time directions
are evaluated and combined to retain real stochastic spectral weights.
This avoids assuming that an individual finite-probe correlation already
has exact trace symmetry. The positive trace mass is ||B v A r||^2.

A Chebyshev/Bessel expansion applies each time step. A factorial majorant
bounds its omitted coefficient tail with a total-run budget of 1e-13;
the polynomial degree is independent of ``num_moments``. Common-center
phases cancel in the correlation. Endpoint norms are checked against the
initial propagated-vector norms (relative threshold 1e-7), without
renormalizing the vectors. A failed check is an error.

The Fourier integral uses a Gaussian time window exp[-(sigma*tau)^2/2].
Consequently sigma is an energy standard deviation, with Gaussian FWHM
2*sqrt(2*ln(2))*sigma. Automatic sigma=pi*half_width/M is a resolution
heuristic, not a match to a finite-M two-energy Jackson kernel.
Automatic time sampling places Nyquist above
1.1*max(2*half_width+8*sigma, maximum_requested_photon_energy).
The time range extends to at least 8/sigma; a radix-2 FFT grid of at least
eight times the positive-time sample count is linearly interpolated onto the
requested photon grid. Both backends use the same dt/(2*pi*R)
normalization in tau units. Increasing photon output points alone does
not increase time/Fourier resolution.

``num_moments`` sets the Jackson interval-window filters, controls sharp
occupation steps as before, and determines automatic sigma. Interval
amplitudes W_M(H) occur on both trace legs, giving window weights W_M(H)^2.
This approaches the declared sharp windows as M increases; at finite M
it differs from the energy-bin integration in two_energy/FastCheb.
Occupation amplitudes are the existing filters and enter squared exactly
once per side of a transition. Gaussian and polynomial-window tails are
preserved, including outside nominal window differences.
``num_energy_bins`` and ``block_size`` do not control TBPM propagation.
No diagonalization, moment-table contraction or vector-history disk
backing is used.

CPU work uses independent probe workers for small H and a persistent
OpenMP row team for large H. CUDA keeps operator/vector workspaces and
cuFFT plans resident across compatible records: small H uses one fused
CTA per probe, while large H captures the fixed step in a CUDA Graph.
Only scalar time correlations, not orbital-vector histories, are stored.
Probe batching is bounded by the workspace, giving O(N*B+B*N_t+N_FFT)
working storage plus operators and FFT-plan overhead. The CUDA workspace
check also accounts for the resident CSR operators. Additional probes
are accumulated before a single Fourier transform per record.

TBPM retains the normal output filenames/columns and writes sigma, time
step/sample count, FFT size and propagation order into headers and logs.
Dedicated compute timings separate filter/propagation/correlation from
window/FFT time. Its cache is ``kpm_optics_tbpm_cache.bin``, with a separate
method signature containing moments, photon grid, both windows and time
settings. It cannot consume two_energy/FastCheb records as TBPM records.

Minimal change to an existing optical input::

  optics
  {
    # Keep windows, refractive index and occupations.
    Solver
    {
      method = tbpm
      num_moments = 10000
      num_random_vectors = 10
      # Optional: tbpm_broadening_eV = 0.02
      # Optional: tbpm_time_step_fs = 0   # automatic
    }
    k-sampling { method = fixed }
  }

For a benchmark, use identical fixed k grids, probes, seed, occupations,
windows and polarization, separate output directories and no cache reads.
First compare CPU/CUDA results, including forward-minus-reverse absorption,
zero ground-state emission, finite-temperature emission and window edges.
Include n<=64, 65<=n<1024, n>=1024 and a workspace-limited multi-batch run
to exercise fused CUDA, graph CUDA and both CPU threading modes.
Then compare with converged two_energy/FastCheb reference spectra at a
common effective broadening; equal M does not imply equal broadening.
At fixed explicit sigma, converge window order and reduce the time step
independently. Compare integrated weights as well as near-edge shapes.
These are validation instructions, not a claim that benchmarks/tests have
been executed. No speedup is assumed merely from lower memory use.

.. [TBPM2010] S. Yuan, H. De Raedt and M. I. Katsnelson,
   *Modeling electronic structure and transport properties of graphene with
   resonant scattering centers*, Phys. Rev. B **82**, 115448 (2010),
   doi:10.1103/PhysRevB.82.115448.

Cache and reproducibility
-------------------------

Both ``cache`` and ``optics.cache`` accept:

.. list-table::
   :header-rows: 1
   :widths: 28 18 54

   * - Keyword
     - Default
     - Use
   * - ``save_cache``
     - ``none``
     - ``none``, ``overwrite`` or ``append`` in the output directory.
   * - ``load_cache_from``
     - Empty
     - Additional input-cache filename.

Scalar storage is ``kpm_cache.bin``. Append preserves compatible old
records and adds missing k/projector entries; incompatible output caches
remain intact. The append target takes precedence over an additional source.
Provider/structure metadata and a sampled Hamiltonian fingerprint are checked.
Output energy grids and k-point sets can change without invalidating matching
moments. A changed moment/probe count, seed or relevant algorithm settings
requires recomputation. Scalar LDOS itself is not cached.

Optics uses ``kpm_optics_cache.bin``. The cache stores separate bare,
forward and reverse moment tables. All require matching bounds and band
separator. Forward and reverse records also require matching temperature
and chemical potentials. An incompatible append target is preserved.
Use ``save_cache = overwrite`` to replace it explicitly.

FastCheb uses the separate ``kpm_optics_fastcheb_cache.bin``. Each record holds
one trace-mass diagnostic and the photon-integrated spectrum for one
k/channel/occupation, before physical-volume normalization. Its signature
also includes M, the energy windows/bin counts and photon grid. Changing
those settings invalidates FastCheb records; two-energy moment caches cannot
be used as FastCheb caches. No conversion or silent overwrite is performed.

Execution and memory
--------------------

Use ``Solver { backend = gpu }`` to request GPUs; otherwise CPU is used.
The CPU/GPU choice is explicit because availability alone does not determine
which is faster. Threads come from ``OMP_NUM_THREADS``, or the native
executable's ``SLURM_CPUS_PER_TASK`` default. GPU visibility and MPI/task
binding belong to the scheduler or ``CUDA_VISIBLE_DEVICES``.

For MPI GPU runs, prefer one task per allocated GPU. DOS and spectral
moments are divided across independent probes/projectors; each worker
holds H. Duplicate host/GPU identities are excluded from moment work.
MPI does not combine device memory to store a larger single Hamiltonian.
LDOS and optics remain on the provider root rank. In single-process scalar
runs, ``gpu_devices = auto`` uses measured device admission and workload/memory guards;
optics uses one GPU. Overlap activates only for suitable single-rank jobs.

Automatic sparse layout is a structural eligibility choice, not a promise
that BSR is faster for every matrix. Explicit ``csr`` remains available.
Runtime summaries report actual kernels, devices, reuse and overlap.

For matrices of dimension at most 64, CUDA can keep a probe's recurrence
vectors in shared memory. One block processes each probe with the same
Chebyshev polynomials and random stream. When the histories fit, real
matrix products sum all probes for one k, polarization and weight. If the
full M-by-M result exceeds the remaining workspace, only its output columns
are tiled and downloaded in order; the fused recurrence is retained. The
full moment table still exists on the host. This avoids switching to
per-order CUDA launches solely because the result table is too large.
The timing summary reports batches with tiled output and actual DGEMM counts.
Optical diagnostics report the filter and Chebyshev H/P-vector application
counts separately from application kernel launches and cuBLAS DGEMM calls.
Fused probe kernels perform many polynomial applications per launch. Optical
DGEMM counts include both two-energy contraction and FastCheb bin projection;
neither entails Hamiltonian diagonalization. The scalar sparse-format counters do not include optics. For this reason zero
scalar CSR counts do not imply that optical CSR kernels were unused.

Weighted CUDA moments are normalized inside DGEMM and checked for finite
values on device before download. The Fortran wrapper does not zero, divide
or rescan the entire M-by-M host table after each CUDA record. This matters
when many k/channel records would otherwise incur repeated host memory
passes. Unweighted legacy moments retain their symmetrization convention.

For resident two-energy runs without per-record cache
reading/writing, sufficient VRAM enables accumulation of weighted moments
over k and polarization on device. Only the final tables are downloaded,
one per required physical weight. The positive trace mass replaces mu_00
before accumulation, as on the per-record path. The aggregate tables use at
most half of the configured workspace and one quarter of currently free
VRAM; this allocation is subtracted from the remaining recurrence budget.
Insufficient memory or an unavailable resident path retains per-record host
accumulation. Final downloads combine any host fallback records with device
totals. The log reports device-accumulated records and downloaded total
tables. Saving/loading cache records retains the ordinary per-record path.

Small-H optical runs without per-record cache reading/writing can batch
independent k/polarization/population records in one CUDA recurrence launch.
The planner queries the recurrence kernel's resident CTAs per SM for the
actual thread-block size and selected CSR cache specialization, and queues two
resident waves of independent
probe CTAs, then bounds the batch by 64 records, the requested record count,
BLAS index limits, free VRAM and workspace. Residency limits simultaneous
work, not the total number of CTAs in an ordinary launch. Queuing more than
one wave helps amortize partially filled waves and differing filter lengths.
This is a scheduling heuristic, not a measured utilization or speed guarantee.
The separate general CSR cooperative kernels retain their resident-grid
limit because their synchronization requires all CTAs to be resident.
For the shared-memory recurrence, the per-lane H cache holds exactly
ceil(maximum CSR row length / eight sparse lanes) entries, from one to eight.
The batch rechecks the maximum over every H row of every queued record before
launch. No nonzero is omitted to fit a smaller cache. Single-record resident
runs use the same structural dispatch. The initial occupancy plan uses the
first assembled H; later batches can select a larger safe cache if k-dependent
cancellations change the sparsity. Logs report maximum registers/thread,
maximum resident CTAs/SM and batches using a smaller-than-eight cache.
This specialization leaves the general multi-block CSR path unchanged.

Histories and flattened CSR slots are reused; two-energy
uses this path only when device totals are active. FastCheb keeps its
projection/correlation plan inside the workspace remaining after histories.
Each record keeps its original random seed and filter. FastCheb contraction
and callbacks remain in input order. Two-energy batches stably group records
by physical weight and store their histories as contiguous rows within each
order column. A larger GEMM contracts all rows of one group: this is the sum
of each record's contraction, without cross-record products. Its weighted
positive trace mass replaces mu_00. Weight factors are applied exactly once;
unequal weights are folded into one history leg relative to the largest
batch weight. Equal weights require no history scaling pass. Grouping changes
FP64 reduction order, so compare with a numerical tolerance rather than
bitwise equality. Trace-mass diagnostics retain unweighted per-record norms.

Assembly and all MPI calls stay on the provider/root thread. The queue owns
copies of H/P until its synchronous flush completes; GPU callbacks contain
no provider or MPI calls. Setup/allocation failures request serial replay
before any recurrence/contraction or callback; errors after launch abort
rather than replay partially accumulated records. A short final batch is
flushed before reconstruction. Other runs use the resident or tiled general
CSR path described below. Counters report batches, records and peak probe
CTAs per launch; application-launch counters now count one multi-record
recurrence launch instead of one launch per record.

For general matrix dimensions, CUDA uses probe-block CSR SpMM. Sparse
entries are shared across probe lanes and live vectors are probe-contiguous;
histories retain the layout used by BLAS. With CUDA 11 or newer, devices
supporting cooperative launch without a kernel watchdog can advance many
polynomial orders in one launch. The grid is bounded by the kernel's measured
occupancy and the device's visible SM count, with grid-stride row work.
Unsupported cooperative launches retain ordinary block SpMM launches.
This is separate from the shared-memory specialization for dimension <= 64;
the general CSR path has no such dimension restriction. Insufficient history
memory retains tiled recurrences and contractions, including mapped spill
space when required.

FastCheb CUDA can instead project Chebyshev order tiles directly into exact
bin integrals and retain bin vectors, avoiding the full pair of D*R*M
histories. Probe and order tiles are bounded by workspace and free VRAM.
This path requires analytic bin bases and enough space for at least one pair
of projected probe vectors; it is selected only when those vectors reduce
history storage. Otherwise the history-backed path remains available.
The same initial filter, two final sqrt-occupation applications, positive
trace norm, FP64 arithmetic and random stream are used. A partial final probe
block and a partial final order tile use their actual widths. Streaming
setup may fall back before recurrence starts; post-launch errors are fatal.
Logs report general CSR block records, cooperative launches and streaming
records separately.

Without per-record cache reading/writing, CPU runs can also queue independent
k/polarization/population records. The record/probe tasks share one OpenMP team,
bounded by allocated runtime threads and available tasks. Each record retains
its own random stream. Worker threads access copied CSR descriptors only;
provider/MPI work and result callbacks stay on the root thread. FFT and BLAS
run after the recurrence team has joined, avoiding nested numerical teams.

The CPU batch size follows the thread/probe ratio, workspace and BLAS index
limits. FastCheb CPU sizes each resident batch using
two times the number of records needed to cover the CPU probe team, capped by
workspace and BLAS index limits. The exact two-energy grid path additionally
prefers a smaller batch when it avoids an underfilled final CPU wave.
For explicit moment-table contractions,
the geometry target considers the requested weights and GEMM reduction rows.
These heuristics remain bounded by workspace; they do not guarantee the fastest
batch size for every BLAS library.
The CPU batch is not restricted to small Hamiltonian dimensions. Large row work
retains a full row-parallel CSR probe-block team for each staged record;
smaller rows use the cross-record probe team. History pages are initialized
by the CPU team and reused across batches. Two-energy groups records by weight and
contracts directly into host totals. FastCheb CPU histories also interleave
record rows within order columns. When analytic bin bases and projected-vector
memory permit, two projection GEMM groups process the entire batch. Each
record then uses its own row slice for FFT/correlation, partial-bin overlaps
and positive trace normalization; no correlation mixes different records.
If batch projection cannot fit or allocate its buffers, record views use
strided projection or the angular FFT path instead. The extra bin vectors
share the existing FFT/projection budget; transient old+new vector allocations
are avoided. A partial batch uses its actual record count and leading dimension.
The log counts grouped CPU projection batches and projection GEMM groups.

Queued CSR copies are bounded separately within a fraction of workspace.
CPU FastCheb history storage leaves room for its existing FFT/projection plan.
Setup failures fall back before any aggregate is changed; recurrence,
contraction or callback failures abort instead of replaying partial work.
Logs report CPU batches, records, requested recurrence team and contraction
groups, and CUDA occupancy estimates and grouped GEMM calls.

On CPU, sufficiently large row work uses a persistent row-parallel OpenMP
team with SIMD across probe-contiguous work vectors. This reuses each CSR
entry across the probe block and exposes row parallelism when there are fewer
probes than CPU threads. Smaller work retains independent probe workers to
avoid per-order team barriers. Both optical methods share this recurrence.
The log reports CPU block calls and the largest probe block.

The automatic Fermi calculation also batches the band-projected Lanczos
probes on device. On CPU, whole probe histories are processed in parallel
in batches sized to fit memory, including a partial final probe batch.
Exceeding the memory needed for all probes no longer forces a switch to
per-order threaded filtering when a smaller whole-probe batch still fits.
Clenshaw filters and whole-history Chebyshev recurrences reuse one OpenMP
team over their polynomial orders; inner row teams are disabled inside a
probe team. Small/serial probe recurrences bypass OpenMP regions and
work-sharing directives entirely, avoiding runtime barriers at each order.
Probe-private CSR filters and recurrences retain native complex FP64
accumulation rather than forcing SIMD reductions over indirect sparse
columns. The row-parallel block path instead vectorizes contiguous probe
lanes. Neither path changes polynomial/filter degrees or the estimator;
compare spectra with a numerical tolerance.
Normalization/validation and large moment accumulation use parallel passes without large temporary
logical arrays. For a known single-thread OpenBLAS/MKL configuration,
independent GEMM column tiles can use an outer OpenMP team; already threaded
or unknown BLAS libraries retain their own thread policy and receive one
full batched contraction instead of repeated narrow calls when block sizing
is automatic. Explicit CPU block sizes retain their contraction tile limit.
Weighted CPU batched moments are normalized in DGEMM, avoiding a separate
division pass.
Both optical methods use one shared driver and CPU batch implementation.
Filtering and probe recurrences use probe-private workspace; larger systems
retain row-parallel block recurrences. CPU batching reuses history storage
and groups moment-table contractions by weight. Exact two-energy grid
contraction and bounded-memory streaming are implemented in
OpticalKpmTwoEnergy.f90 and avoid forming the full moment table when eligible.

FastCheb retains grouped analytic-bin projection, strided record views when
needed, reusable FFT plans and finite checks during FFT input preparation.
Its validation time is included in projection/FFT/correlation; a zero
separate validation subtime does not mean checks are disabled. Original
occupation factors, random probes, positive trace norms and physical
normalization apply to all execution paths.

The two-energy CPU paths retain a separate contiguous OpenMP SIMD scan before
projection or contraction. On IEEE binary64 it classifies exponent bits through
alias-safe byte copies, without floating-point arithmetic, changes to values,
or fast-math flags. Other double representations use the standard finite
classifier. The scan detects all NaNs and infinities; it does not sample orders
or omit small carrier weights. Its wall time is reported separately as
validation, and the log counts complex values checked.
Numerical validation failures abort without replaying records.
The CPU model and available BLAS thread-query API remain in the log to help
compare runs on different cluster nodes.
Uncached moment totals receive one final validation per weight rather than a
full M*M scan after every grouped GEMM; cache-producing record tables keep
their validation.
Additional timing separates probe vectors, GEMM, validation and exact two-energy
bin projection. BLAS thread counts are reported when the library exposes a
known query API.

Without per-record cache reading/writing, CPU two-energy runs first consider
an exact change in contraction order:
``Ai^T Re(L^dagger R) Af = Re[(L Ai)^dagger (R Af)]``.
Here Ai and Af are the same integrated Jackson bases used by the moment-table
reconstruction. The planner selects this path only when its operation estimate
is lower and the bases, projected vectors and one bin grid fit workspace.
It retains the original two-energy energy grid, finite-M quadrature, occupation
filters, random streams and physical normalization. This is not a switch to
FastCheb's photon correlation quadrature. Rounding can differ because products
are summed in a different order.

Each record contracts only its own projected rows. The positive mu_00
replacement is retained by adding
``(positive_mass - Re(L0^dagger R0)) / R * Ai(0,i) * Af(0,j)``
to its bin integrals before applying the k/polarization weight. If a batch
projection does not fit, records use strided projection. If complete histories
do not fit or batch allocation is unavailable, the CPU generates one probe's
recurrence in tiles and projects each tile immediately, avoiding N*M resident
or mapped histories. The denominator remains the total R for every streamed
probe. This path has no restriction to small Hamiltonian dimensions.

The log announces ``exact CPU two-energy contraction on energy bins`` and
counts projected records and streamed probes. The output method remains
``two_energy``. Per-record cache reading/writing preserves the full moment-table
path and cache format, as does a geometry for which projection is more expensive
or cannot fit. No new input keywords are required.

For the remaining uncached moment-table path, CPU runs can accumulate DGEMM
results directly in the k/polarization totals when all probes fit one batch.
This avoids a working M-by-M record and the separate host addition pass.
The positive per-record trace mass is still returned for diagnostics and
replaces the corresponding contribution to mu_00. Failure to allocate or
generate the complete batch falls back before changing the aggregate table;
partial probe batches retain the per-record path. The log counts direct
CPU accumulation records and separately times any host table addition.
CUDA kernel timing separates fused probe vectors, moment contraction with
validation/accumulation, and cuBLAS bin projection. These subphases remain
included in the existing total GPU-kernel time and must not be added again.

These CPU batches allocate their own storage and do not request an extra
caller-owned history. Fixed-shape CUDA batch buffers are reused across k
points and populations, then released when the timing run finishes. Compatible
occupation filters remain on device for reuse across the same k mesh.
Larger matrices and batches that exceed the workspace use tiled contractions.

An optical probe history takes about ``16 * D * M`` bytes for Hamiltonian
dimension D and optical order M. GPU-resident histories need no temporary
file. CPU and spill buffers use spare workspace or a reclaimable mapped file.
Reserve output-directory space for large histories. Optical moment tables
use order ``M*M`` storage and contractions cost ``O(R*D*M*M)``. The optional
exact CPU grid contraction instead costs
``O(R*D*(M*(N_i+N_f)+N_i*N_f))`` and stores bin grids rather than moment tables.
``workspace_mb`` limits work buffers and excludes CSR, mapped history and
output grids.

Output reference
----------------

Only requested plots write their corresponding spectra. DOS and LDOS are
bin averages; the spectral function and Green functions use energy nodes.
Population, PDOS, thermodynamic, statistics and Green-function files are
described under Additional electronic observables above.

.. list-table::
   :header-rows: 1
   :widths: 36 64

   * - File
     - Columns / normalization
   * - ``kpm_dos.dat``
     - Energy midpoint, Jackson DOS (states/eV).
       With tetrahedra: tetrahedron DOS and upper-edge IDOS (states).
   * - ``kpm_ldos.dat``
     - Energy midpoint, all selected atomic Jackson columns, then optional
       tetrahedron columns; states/eV/atom. Original 1-based indices,
       geometry comments in angstrom.
   * - ``kpm_A(k,E).dat``
     - Path distance (nm^-1), energy, A (states/eV), kx, ky, kz (nm^-1).
       Blank lines separate path points.
   * - ``kpm_optical_transitions.dat``
     - Initial energy, final energy, photon energy, Phi.
       Phi units: (m/s)^2 / (m^3 eV^2); final energy varies fastest.
   * - ``kpm_optical_absorption.dat``
     - Photon energy, sigma1 (S/m), epsilon2, net alpha (cm^-1).
   * - ``kpm_optical_gain.dat``
     - Photon energy, gain (cm^-1); positive means amplification.
   * - ``kpm_spontaneous_emission.dat``
     - Photon energy, rate, power. Isotropic: photons/(s cm^3 eV),
       W/(cm^3 eV); a single polarization is additionally per steradian.
   * - ``kpm_optics_carriers.dat``
     - Auto-Fermi energy, n and p (cm^-3), with uncertainties in comments.
   * - ``kpm_k_mesh.msh``
     - Requested DOS mesh/points; separate ``kpm_ldos_k_mesh.msh``
       and ``kpm_optics_k_mesh.msh`` describe their own quadratures.
   * - ``kpm_ldos.spt``
     - Jmol script using the LDOS table; edit ``ldosEnergy`` and
       ``ldosMethod``, then run ``jmol -s kpm_ldos.spt``.

Quadrature weights sum to one; full DOS integrates to the Hamiltonian
dimension. Unfolding uses the ETB primitive-cell translation normalization.
Isotropic emission is integrated over direction and polarization; a
single-polarization rate is differential, as labelled in its header.

For a spectral map in gnuplot::

  set pm3d map
  splot 'kpm_A(k,E).dat' using 1:2:3 with pm3d

The simulation log contains final summaries, warnings, cache compatibility,
band edges and carrier results. Per-k progress goes to stdout, including
the scheduler's stdout file. GPU stream/task timers can overlap and must
not be added to wall times.

Convergence in practice
-----------------------

1. Increase ``Solver.num_moments`` to resolve narrower spectral features.
2. Increase ``num_random_vectors`` to check stochastic error.
3. Refine ``k-sampling`` and/or ``Dispersion`` nodes independently.
4. For tetrahedra, also check quantiles. For optics, use its own moments,
   probes and energy bins. For FastCheb also compare against the converged
   two-energy result before relying on its performance.
5. For alloys, vary disorder realizations separately.

Energy/photon grid refinement alone cannot remove Jackson tails. Fermi-root
tolerances do not remove probe noise. No default parameter set guarantees
a converged band gap or optical onset.

Experimental optical IAI supplies an optional k-convergence diagnostic;
fixed-grid and stochastic convergence checks remain necessary.

Existing inputs
---------------

Flat inputs remain supported. New block values override their corresponding
old values. Regrouping alone, with the same effective settings, does not
change moment-cache metadata.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Old location
     - Preferred location
   * - Module numerical/backend keywords
     - ``Solver``, with the same keyword names.
   * - Module ``energy_window``, ``num_energy_points``
     - ``DOS`` and/or ``Dispersion``; old common values still feed both.
   * - Module tetrahedron controls; ``k-sampling.tetrahedron``
     - ``DOS``; its explicit flag takes precedence over the old sampling flag.
   * - Module ``ldos_atom_list``
     - ``LDOS.atom_list``.
   * - Module gap-estimate keywords
     - ``Dispersion.guess_midgap_energy``, ``Dispersion.band_edge_peak_threshold``.
   * - ``k-sampling.Dispersion``
     - Module-level ``Dispersion``, which takes precedence.
   * - Module integration-cell/subdivision keywords
     - ``k-sampling``, which retains precedence over flat values.
   * - Module cache keywords
     - ``cache``.
   * - Optical numerical/cache keywords
     - ``optics.Solver`` / ``optics.cache``.

``k_path`` remains an alias for ``k-path``;
``tetrahedron_window`` still opts into tetrahedra but does not set output
limits. Use ``energy_window`` for those limits; ``energy_min`` and
``energy_max`` are rejected. Integration uses ``k-sampling``, not
``k_points_file`` or ``k_grid_density``.
The GPU defaults are now ``gpu_devices = auto`` and
``gpu_sparse_format = auto``; set ``1`` and ``csr`` explicitly to
retain the former execution choices.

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
