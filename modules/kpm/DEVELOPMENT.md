# KPM source and dependency map

This guide is for developers entering the module or returning to it after a
break. Start with the [user manual](manual/KPM.rst) for the physical quantities,
input syntax and convergence controls. This file explains where those
calculations live and which boundaries a change must respect.

## Reading route

1. Read [Kpm.h](Kpm.h) for module state and [Kpm.cpp](Kpm.cpp) for initialization,
   provider access and the scalar solve.
2. Follow [ChebyshevKpm.f90](ChebyshevKpm.f90) into
   [KpmScalarCpu.cpp](KpmScalarCpu.cpp) for CPU moments, or
   [ChebyshevKpmCuda.cu](ChebyshevKpmCuda.cu) for CUDA.
3. Read [KpmObservables.cpp](KpmObservables.cpp) for quantities reconstructed
   from scalar or local moments.
4. Read [KpmOptics.cpp](KpmOptics.cpp) before changing any optical backend:
   it coordinates windows, occupations, methods, normalization and caches.
5. Check the build and execution boundaries below before moving code.

## Runtime flow

Arrows show data/control flow, not literal C++ includes. The Hamiltonian
provider remains responsible for the electronic model. KPM owns sampling,
moments and observable reconstruction.

```mermaid
flowchart TD
    accTitle: KPM runtime flow
    accDescr: The controller requests provider Hamiltonians and sends them to scalar or optical calculations before reconstruction.
    A["Kpm.cpp: options and sampling"] --> B["Provider: Hamiltonian export"]
    B --> C["Scalar moments: ChebyshevKpm"]
    B --> D["Optics: KpmOptics"]
    C --> E["DOS, spectral and local observables"]
    D --> F["Optical spectra and integration"]
```

The provider interface is
[EigenvalueProblem.h](../../include/tibercad/physics/schroedinger/EigenvalueProblem.h).
Its virtual assemble_k_point() method provides ordinary set-k-point,
reinitialization and assembly by default. ETB overrides it to reuse initialized
structure and fields during a caller-declared fixed-environment sweep.
Other providers inherit the default path without adding an override. This
changes the EigenvalueProblem ABI: rebuild the core and all provider modules
with matching headers. The API/release version transition is coordinated with
the maintainer before release.
The tight-binding implementation is
[EmpiricalTightBinding.cpp](../etb/EmpiricalTightBinding.cpp). Provider export
prepares a complete Hamiltonian, not an eigensystem. Scalar calculations
rescale against the full spectrum even when the displayed energy window is
small. Unfolding groups requests sharing a folded supercell wave vector.

### Scalar calculation and derived observables

| Files | Role and direct collaborators |
| --- | --- |
| [Kpm.cpp](Kpm.cpp), [Kpm.h](Kpm.h) | Module entry point, configuration, provider requests, wave-vector grids/paths, scalar caches, DOS, unfolding and LDOS workflow. Delegates optical and derived-observable work to the files below. |
| [GmpKGrid.cpp](GmpKGrid.cpp), [GmpKGrid.h](GmpKGrid.h) | Generalized Monkhorst-Pack grid construction and symmetry handling; called by the controller. |
| [KpmOptions.h](KpmOptions.h) | Option-block lookup, merging and validation shared by controllers. |
| [ChebyshevKpm.f90](ChebyshevKpm.f90) | Scalar Fortran entry points, bounds, prepared Hamiltonian state, moment recurrence and CPU/CUDA dispatch. Uses [KpmTiming.fh](KpmTiming.fh). |
| [KpmScalarCpu.cpp](KpmScalarCpu.cpp), [KpmScalarCpu.h](KpmScalarCpu.h) | CPU numeric kernels, runtime instruction-set dispatch, recurrence storage and C entry points. Uses the shared CPU queue and memory allowance. |
| [KpmScalarCpuPlans.h](KpmScalarCpuPlans.h) | Internal plan preparation, validation and tuning; included only by KpmScalarCpu.cpp. Not an independent public interface. |
| [ChebyshevKpmCuda.cu](ChebyshevKpmCuda.cu) | Scalar CUDA operations, device workspaces and prepared snapshots; uses CUDA timing and compute-only workers. |
| [KpmParallelMoments.h](KpmParallelMoments.h) | Scalar C/Fortran interface and process-level distribution of moment work; keeps provider and MPI operations on the controlling thread. |
| [KpmLdos.h](KpmLdos.h) | File-backed accumulation and streaming of atomic spectra, including temporary-file lifetime management. |
| [KpmObservables.cpp](KpmObservables.cpp) | Module workflows for populations, atomic charge, thermodynamics, grouped PDOS, local statistics and Green functions. |
| [KpmObservables.h](KpmObservables.h) | Spectral functional coefficients and reconstruction helpers; uses occupation functions. |
| [KpmMomentFile.h](KpmMomentFile.h) | Shared record/configuration types, writer lock and temporary-file ownership; includes the current storage implementation. |
| [KpmCacheStorage.h](KpmCacheStorage.h) | Shared release journal reader/writer, recoverable record framing, persistent index, synchronization and checkpoint policy for scalar and optical caches. |
| [KpmCacheCodec.h](KpmCacheCodec.h) | Dependency-free, bit-preserving byte-plane/XOR and zero-run codec with a compression pilot and raw fallback. |

### Optical calculation

[KpmOptics.cpp](KpmOptics.cpp) is the common entry point for all optical
methods. Method selection must not bypass occupation factors, electronic
window checks, cell-volume normalization or output conventions.

| Files | Role and direct collaborators |
| --- | --- |
| [KpmOptics.cpp](KpmOptics.cpp), [KpmOptics.h](KpmOptics.h) | Optical configuration and types; provider velocity/Hamiltonian exports, occupations, integration, method dispatch, caching and physical outputs. |
| [KpmOccupation.h](KpmOccupation.h) | Stable Fermi functions and occupation/filter coefficients shared by optics and derived observables. |
| [KpmFermi.h](KpmFermi.h) | Automatic equilibrium chemical potential from a separate stochastic Lanczos charge-neutrality calculation. |
| [OpticalKpm.f90](OpticalKpm.f90) | Filtered optical recurrences, two-energy moment generation and CPU/CUDA dispatch; also provides numeric operations for the occupation prepass. |
| [OpticalKpmBatch.cpp](OpticalKpmBatch.cpp), [KpmOpticalBatch.h](KpmOpticalBatch.h) | Batched CPU optical recurrences and shared state/callback descriptors across language boundaries. |
| [OpticalKpmTwoEnergy.f90](OpticalKpmTwoEnergy.f90) | CPU two-energy bin contraction and streaming reconstruction from moments. |
| [KpmFastCheb.h](KpmFastCheb.h), [KpmFastChebData.h](KpmFastChebData.h) | Host energy projection, FFT/correlation and finite-frequency photon contraction; shared plan/data descriptors for Fortran and CUDA. |
| [OpticalKpmCuda.cu](OpticalKpmCuda.cu) | CUDA optical recurrences, histories, transforms, cuFFT and TBPM support; consumes shared optical descriptors. |
| [KpmAdaptiveK.h](KpmAdaptiveK.h) | Adaptive vector-valued reciprocal-space quadrature. KpmOptics supplies the Hamiltonian/response evaluator; the engine does not own the provider. |
| [KpmTbpm.h](KpmTbpm.h) | Host TBPM orchestration, correlation and Fourier reconstruction. |
| [KpmTbpmCore.h](KpmTbpmCore.h) | Shared CPU/CUDA TBPM operator ordering and propagation logic. |
| [KpmTbpmData.h](KpmTbpmData.h) | TBPM configuration and data contracts, using the optical batch descriptors. |
| [OpticalKpmTbpm.cpp](OpticalKpmTbpm.cpp) | CPU bridge into the shared TBPM core and profiling. |

Two-energy KPM reconstructs a response depending on initial and final
electronic energies. FastCheb contracts directly to photon energy, avoiding
storage of a full two-energy table. Their finite-discretization results need
not agree to roundoff; compare converged physical spectra. Preserve
FastCheb's finite-frequency contraction when changing transforms.
TBPM uses time propagation and Fourier reconstruction with its own broadening.
The shared TBPM core preserves operator order across CPU and CUDA.

The row-parallel optical Fortran kernel keeps four split-complex work slots
with contiguous probe lanes. Its CSR row helper uses explicit nonoverlapping
source/destination arrays and real arithmetic for SIMD. Velocity projection
reuses the next-state row as scratch; complex histories retain their external
(orbital, probe, order) layout and are written once per row/order.

Adaptive integration changes the optical quadrature, not the moment
resolution or probe error. It is separate from the fixed-grid neutrality
prepass. A bounded or user-stopped adaptive run must retain a complete-domain
quadrature and report incomplete convergence.

### Execution, memory and diagnostics

| Files | Role and direct collaborators |
| --- | --- |
| [KpmCpuKQueue.h](KpmCpuKQueue.h) | Shared CPU worker pool, grouped claims and demand-based overlap between wave-vector jobs. Prioritizes ready work from older jobs. |
| [KpmKQueue.h](KpmKQueue.h) | Bounded whole-wave-vector GPU work queue, snapshots and compute workers. |
| [KpmMpiTasks.h](KpmMpiTasks.h) | Main-thread MPI command service, bounded point-to-point packets, dynamic rank admission, worker ownership and scalar K task execution. Used by Kpm.cpp and KpmOptics.cpp. |
| [KpmTaskWorker.h](KpmTaskWorker.h) | Compute-only worker abstraction; does not make provider or MPI calls. |
| [KpmSnapshot.h](KpmSnapshot.h) | Opaque prepared-Hamiltonian snapshot ownership and C interface. |
| [KpmMemory.h](KpmMemory.h) | Host/process/job memory allowance helpers used for admission and workspaces. |
| [KpmTiming.h](KpmTiming.h), [KpmTiming.fh](KpmTiming.fh) | Matching C++ and Fortran profiling indices and interfaces. Update both sides together. |
| [KpmTiming.cpp](KpmTiming.cpp) | Shared numeric-core counters, snapshot wrappers and reporting. Linked once into the numeric core. |
| [KpmCudaTiming.h](KpmCudaTiming.h) | CUDA event timing helpers feeding the common counters. |
| [KpmLogging.h](KpmLogging.h) | Root-process progress output separate from persistent application messages. |

### Distributed K and optical record tasks

KpmMpiTasks.h duplicates the provider communicator for its command service.
All ranks enter root_operation together; root can issue Submit, Poll and
Drain commands while non-root main threads service them. Each selected rank
owns one persistent TaskWorker. Only its main thread communicates; the
numeric worker cannot access the provider or cache. Worker exceptions and
producer/callback failures propagate through collective guards before the
service ends. Destruction joins local work and performs no queue collectives.

Packets use typed integer, seed, real and complex vectors. Length/allocation
guards precede transfers; point-to-point chunks bound staging memory and MPI
counts. Full Hamiltonians travel only to the assigned rank, not every rank.
One admitted task per rank bounds outstanding matrix storage. Startup checks
worker initialization collectively; device identities select distinct GPU
workers, including across nodes.

The scalar controller chooses this queue when there are enough independent K
groups; otherwise KpmParallelMoments.h retains its projector/probe algorithm.
The standalone scalar worker reproduces seeds, coloring, relaxed-position
phases and complete-K bounds replay before publishing a result. Its root
callback fills existing samples/records, enabling the usual cache writer and
reconstruction paths. Large projector groups are submitted first to reduce
the final scheduling tail.

MpiOpticalWorker in KpmOptics.cpp retains rank-local transform/history plans.
Root computes occupations and sends the exact filter coefficients, scaling
and record seed. Results are unweighted moments or photon vectors; root
applies quadrature/polarization factors once and owns the shared cache.
Scratch mappings use unlinked unique files in the worker's local temporary
directory; shared output storage is not needed for numerical scratch.
Automatic workspace accounts for selected worker ranks on the same host.

Fixed optical grids overlap independent K/channel/weight jobs. Adaptive
integration drains before reconstructing/resetting each sample and preserves
the existing refinement/bounds-restart boundary. Cached adaptive photon
records can request only their auxiliary guide from the queue. Automatic
Fermi prepasses and LDOS moments are not distributed by this service.

OpenMP numeric workers reserve the caller's main thread from their thread
allowance. Draining restores full producer teams for reconstruction. The
single-rank CPU/GPU queues remain available, and MPI_THREAD_SINGLE cannot
enable this threaded MPI service. Cross-node matrix domain decomposition is
outside this task model; each selected worker still needs a complete H.

Provider calls and MPI communication belong to the controlling thread.
Workers receive prepared numeric data. Fortran prepared state and C++ numeric
contexts have thread-local ownership; do not assume one prepared Hamiltonian
is a process-global singleton or move a context between workers without
following the snapshot contract. Temporary vectors and outstanding jobs must
remain within the memory allowance and live until their tasks finish.

CPU work is divided across rows and probe groups with reuse of a shared
Hamiltonian. Splitting work more finely is not automatically faster: every
claim, synchronization boundary and additional Hamiltonian traversal costs
time. Preserve bounded task admission and allow free workers to help ready
work instead of assigning fixed thread groups to individual wave vectors.

The scalar CPU plans exploit exactly real, imaginary and general complex
coefficients separately. Exact probe reuse compares initialized vectors up
to supported phase equivalences; it must preserve random-number consumption,
weights and requested trace normalization. Coefficient grouping first screens
for useful reuse before paying for a full scan. SIMD, probe grouping and
tail choices are validated against a reference and scored on their own numeric
work, excluding unrelated helping/wait time. Keep preparation and pilot costs
in any performance assessment.

Timing categories have different meanings. Wall times measure user-visible
elapsed time; sums over overlapping wave-vector jobs or workers can exceed
wall time. Helping/wait elapsed is not arithmetic work. Do not infer FLOP
counts or hardware utilization directly from these sums.

## Parallel runtime compatibility boundary

Core startup preserves the main-branch libMesh initialization: it passes the
current OpenMP limit to LibMeshInit and leaves the resulting runtime policy
in place. In a serial libMesh build this may lower the limit to one, just as
before KPM. Core records pre/post limits without modifying them;
TiberCad::openmp_thread_budget() exposes a budget for explicitly scoped
module workers. No other module consumes that snapshot.

KpmThreadScope.h applies that budget only inside Kpm::do_solve(), including
scalar, local and optical stages. It owns the calling task's first thread
limit and dynamic-team setting, and restores both on return or exception.
The scope precedes every worker owner, so CPU/GPU/MPI workers are drained
before restoration. Worker-thread ICV changes are local to those workers.
Nested thread-list entries and maximum active levels are not rewritten.
The standalone regression source is tests/thread_scope.cpp.

| Existing setting or execution path | Compatibility behavior |
| --- | --- |
| Non-KPM continuum/ETB/NEGF solve | Same core/libMesh thread policy as main; no KPM thread policy runs |
| OMP_NUM_THREADS, including nested lists | KPM uses the budget without rewriting the environment; restores the caller's first limit |
| OMP_DYNAMIC explicitly configured | Preserved inside KPM and on exit |
| OMP_DYNAMIC unset | KPM temporarily disables dynamic teams; caller setting restored |
| SLURM_CPUS_PER_TASK without OMP_NUM_THREADS | Inferred only inside KPM; other modules keep their previous defaults |
| OMP_THREAD_LIMIT | Caps KPM's temporary budget |
| CPU binding/places and MPI pinning | Launcher settings retained; no implicit unbinding or environment rewrite |
| MPI_THREAD_SINGLE, including embedded MPI_Init clients | Legacy modules still initialize; KPM uses one OpenMP thread, disables asynchronous task/device queues |
| MPI_THREAD_FUNNELED or higher | KPM compute workers never call MPI; main-thread/provider collectives remain on the controlling thread |
| CUDA ordering | Launcher choice preserved; optional pre-MPI preparation must be requested explicitly |

The executable still requests MPI_THREAD_FUNNELED and checks MPI initialization
failure without rejecting legacy modules when a lower level is provided.
Kpm::do_init() owns the KPM-specific low-support diagnostic; the executable
does not print KPM messages when another module is used. KPM queries actual
support collectively again at solve time, including for embedded clients, and
its independent-task eligibility also checks query success. No communicator
split, rank numbering, solver communicator, or MPI finalization order was
changed for older modules in this compatibility fix. MpiTasks continues to
duplicate the provider communicator and confines queue traffic to that copy.

CUDA_VISIBLE_DEVICES is not rewritten. CUDA_DEVICE_ORDER is no longer set
implicitly at startup or inside device selection: numeric PCI/NVML mask
ordering, when needed, belongs in the launcher environment before MPI_Init.
The explicit preparation API remains available for library clients.
Existing ETB eigensolvers no longer enter the shared GPU-selection adapter:
their external-library device policy and solver collectives remain unchanged.
The optional LegacyDeviceScope API remains available for explicit callers.

This boundary preserves scheduling defaults; it is not a claim that every
external numerical library has been tested. The regression matrix and
manual commands in tests/README.md must be run on matching main/feature
builds before release. Relevant cases include another module after KPM,
exception unwinding, serial and threaded libMesh, MPI-only and hybrid jobs,
and explicit nested/dynamic/binding settings.

## Build and external dependencies

There are two artifacts: the module's C++ controller and a separate numeric
core. This split matters for symbol ownership and incremental dependencies.

```mermaid
flowchart TD
    accTitle: KPM build dependencies
    accDescr: Module sources form the controller while Fortran and numeric C++ plus optional CUDA form the numeric core.
    A["module.conf: controller sources"] --> B["KPM module"]
    C["Fortran and numeric C++"] --> D["libtckpm_core"]
    E["Optional CUDA sources"] --> D
    B --> D
```

Here the final arrow means that the module links against the numeric core.

| Files | Build role |
| --- | --- |
| [module.conf](module.conf) | Declares Kpm.cpp, GmpKGrid.cpp, KpmOptics.cpp and KpmObservables.cpp as module sources, and the tckpm_core dependency. |
| [Makefile](Makefile) | Builds and installs the numeric shared library, links it with the Fortran driver, and invalidates controller objects after shared local-header changes. |
| [Make.cuda](../../Make.cuda) | Common CUDA compiler, architecture and build rules outside this module. |
| [cuda_archs.sh](../../tools/cuda_archs.sh) | Queries compiler architecture capabilities for CUDA configuration. |
| [CudaRuntime.h](../../include/tibercad/utils/CudaRuntime.h), [CudaRuntime.cpp](../../src/utils/CudaRuntime.cpp) | Shared tiberCAD CUDA runtime/configuration support outside the KPM module. |

The numeric core contains KpmScalarCpu.cpp, KpmTiming.cpp,
ChebyshevKpm.f90, OpticalKpm.f90, OpticalKpmBatch.cpp,
OpticalKpmTwoEnergy.f90 and OpticalKpmTbpm.cpp. CUDA-enabled builds add
ChebyshevKpmCuda.cu and OpticalKpmCuda.cu. Host controllers depend on the
tiberCAD model/provider interfaces and libMesh. Numeric code uses OpenMP;
CUDA paths additionally use the CUDA runtime, sparse/dense GPU operations and
cuFFT as declared in the build files.

Cross-language interfaces use C linkage and interoperable Fortran types.
A descriptor change may require coordinated edits in a C++ header, Fortran
declarations, CPU implementation and CUDA implementation. Check the explicit
Makefile prerequisites as well as C++ includes.

### ETB provider and legacy build boundary

The ETB Makefile, UPTight wrapper template and ETB manual match main.
The existing configured local wrapper was synchronized with the template
without running configure. UPTight's own repository is unchanged.
KPM's shared CUDA flags and host-compiler selection do not feed into that
wrapper. Main's original error handling is also restored, including ignored
recursive-build/copy errors; this is workflow compatibility, not evidence that
a failed CUDA compilation now succeeds.

The only ETB source extensions retained are the fixed-environment
assemble_k_point() override, its scoped field-reuse flag, and automatic
ownership of the optical format buffer. The override is called through the
EigenvalueProblem API by KPM; ordinary ETB assembly retains its existing field
updates. Removing the override would force the base implementation to
reinitialize the provider at each K and lose the assembly-reuse optimization.

### CUDA host compiler and system headers

The shared CUDA rules explicitly pass -ccbin using tiberCAD's configured CC,
including an SDK/MPI wrapper when one is configured. CUDA_HOST_COMPILER can
select a different toolkit-compatible compiler executable or directory.
An explicit -ccbin or --compiler-bindir in NVCCFLAGS or CUDA_COMPILE_OPTIONS
takes priority, including the separated-argument forms; the default is not
added a second time. Use a single executable/directory path, or a wrapper
script when the host compiler needs additional command-line arguments.
The effective flags, including host selection, are recorded in the existing
CUDA build stamp, so a change invalidates the CUDA objects. These defaults
apply only to modules declaring CUDA_SOURCES; UPTight retains its own rules.

A matching host compiler is necessary but does not guarantee that an old CUDA
toolkit supports the machine's glibc headers. For example, CUDA 11.4 errors
about argument-taking __malloc__ attributes or conflicting sinpi/cospi
exception specifications point to a toolkit/host-header compatibility problem.
The UPTight log reporting these errors already contains -ccbin, and its
lanczos_cuda.cu uses ordinary standard/CUDA includes. /usr/include is a normal
source of glibc headers even for a compiler installed elsewhere; a compiler
installation does not necessarily supply its own glibc/sysroot.

Before changing includes, obtain the exact nvcc version, the compiler behind
the SDK/MPI wrapper, its include search path/sysroot and the glibc header
version on the failing machine. Select a mutually supported toolkit, host
compiler and OS/sysroot. Do not mix individual libc headers from different
installations or hide the conflict with attribute/function macros.
The CUDA 11.4 support matrix and compiler options are documented at:
https://docs.nvidia.com/cuda/archive/11.4.0/cuda-installation-guide-linux/index.html
https://docs.nvidia.com/cuda/archive/11.4.0/cuda-compiler-driver-nvcc/index.html

## Caches and numerical invariants

### Storage contracts

KpmMomentFile.h includes KpmCacheStorage.h after defining the shared types,
file utilities. Do not include KpmCacheStorage.h directly.
The release header includes a generation identifier; the optional atomic .idx
sidecar is bound to this generation, configuration and a prefix extent.
Readers load the index and scan only an unindexed tail. A missing, stale or
damaged sidecar falls back to scanning record headers/commit footers without
loading unrelated payloads. Requested payloads are checked after decoding.

Each record contains key, operator fingerprint, scaling, coordinates,
stored byte count, codec, raw-payload checksum and header checksum. A matching
commit footer follows its payload. Incomplete trailing frames are ignored;
invalid complete frames are rejected. Append trims an incomplete tail and
extends the existing file under the caller-held writer lock. Duplicate keys
are not rewritten, so append creates no obsolete record versions to compact.
Overwrite publishes its new generation at its first checkpoint.

Spectral workers publish a release/acquire completion flag after all projectors
of a K have succeeded, including any scaling replay. The producer saves ready
groups between submissions and drains the remainder after joining queues.
Only this producer performs cache I/O; flags/record buffers outlive queue
destructors even on exceptions.

New journals publish their first complete record immediately. Later appends
checkpoint at record boundaries after five seconds or 64 MiB of added frames;
finalization forces a checkpoint. Data is flushed and fsynced before index
publication, and renamed files have their parent directory synchronized.
Durability depends on filesystem support. Index publication failures are
nonfatal because committed records remain self-indexing. Geometric/4096-entry
index refreshes avoid rewriting the full metadata index for every record.
Concurrent readers see their original index snapshot and validate payloads;
the index is an acceleration structure, never the source of truth.

Codec 1 transposes binary64 bytes into eight planes, XOR-predicts consecutive
values in each plane, and encodes zero runs/literals. It performs no numeric
conversion. Small photon vectors use a single bounded trial; larger records
use a three-region pilot to skip unsuitable data. Payloads below 2 KiB or
above the 64 MiB codec-memory cap stay raw; compression must save
more than one eighth and allocation failure falls back to raw storage. Decode
bounds and the original-byte checksum are validated before using moments.
No external codec library or lossy precision reduction is involved.

Optical batches retain per-record cache keys/operator metadata. CPU mode 3
returns validated strided histories and contracts unweighted tables per
record. Small-H CUDA batches can return one host table at a time through
OpticalBatchRecord.table; its storage lasts through the synchronous callback.
FastCheb callbacks save the unweighted photon vector. Weighting is applied
exactly once to output sums, after cache persistence. Aggregate-only grid or
device-sum paths remain for runs that do not need individual cached records.
Cache hits and newly batched records use the same normalization.


Scalar moments, atomic data and optical responses have different lifetimes
and reuse rules. [KpmMomentFile.h](KpmMomentFile.h) owns the scalar file format;
optical records and compatibility checks are managed by KpmOptics.cpp and
the method-specific helpers. Validate signatures and checksums before reuse.
Changing physical inputs or numeric contracts must not silently reuse an
older record. Preserve format/version handling when changing serialized data.

Keep these invariants during maintenance:

- Spectral bounds enclose the complete Hamiltonian spectrum; a plotting
  window is not a scaling interval.
- Full-spectrum state counts include exactly the spin/basis states exported
  by the provider, without an extra spin factor.
- Atomic selections retain original atom identities; overlapping PDOS groups
  need not partition the total DOS.
- Unfolding retains projector weights and reference-cell normalization.
- Optical occupation factors use electron occupations on both sides;
  emission requires a conduction electron and a valence hole.
- Optical volume, polarization and energy-bin factors must survive batching,
  process reduction, caching and method changes.
- Kernel speedups must preserve moment normalization and stability checks.
  Fewer scheduler tiles alone do not prove fewer Hamiltonian products.

## Where to make changes

| Change | Read or update together |
| --- | --- |
| Input or new plot | Kpm.h, Kpm.cpp, KpmOptions.h, the relevant observable controller and manual/KPM.rst. Check output activation separately from block parsing. |
| Scalar recurrence/kernel | ChebyshevKpm.f90, KpmScalarCpu.h/.cpp, KpmScalarCpuPlans.h and ChebyshevKpmCuda.cu; preserve fallback and comparison paths. |
| Scheduling/memory | KpmCpuKQueue.h or KpmKQueue.h, KpmTaskWorker.h, KpmSnapshot.h, KpmMemory.h and controller admission logic. |
| New atomic observable | KpmObservables.cpp/.h and KpmLdos.h; check selection, streaming and normalization rather than retaining every atomic spectrum in memory. |
| Optical physics or methods | KpmOptics.cpp/.h, KpmOccupation.h and the method-specific host/Fortran/CUDA implementations. Check cache signatures and physical units. |
| Timing | KpmTiming.h, KpmTiming.fh, KpmTiming.cpp and call sites; distinguish elapsed time from numeric worker sums. |
| New source or shared header | module.conf and Makefile prerequisites, this source map, and the license header described below. |

Every new source file must start with the full project license notice in the
style of neighboring files. KPM module files use GPL-3.0-or-later; shared
core CudaRuntime files retain LGPL-3.0-or-later. Keep a script's shebang first.
Do not invent copyright owners or change an existing file's license while
adding a header.

This document describes source structure, not a benchmark guarantee.
The user manual remains the reference for supported physical inputs and
limitations. Keep both documents synchronized when capabilities change.

## Compatibility audit outside KPM

See [COMPATIBILITY.md](COMPATIBILITY.md) for the comparison baseline, shared
API/layout changes, k-space defaults, ETB build/runtime boundaries and SDK
packaging checks. These are source-review findings, not executed regressions.

## Internal validation and examples

The registered module test is test/test.conf, using the existing
inputfile/outputdir/referencedir/check convention and testsuite/run_tests.
The root run_tests target selects all legacy tests plus ../modules/kpm/test
through the same CLI. No custom Python/Perl driver or new discovery mechanism
is used. The tests/ directory remains for developer-only C++ sources.

The module test compares LAPACK eigenvalues, DOS and LDOS output columns.
Numerical references were generated by an authorized GaAs run and checked
against LAPACK and state-count identities. Their provenance and runtime
diagnostics are recorded in test/reference/README.md.

The GaSb:N example is under examples/GaSbN, with the original mesh and
parameter files, input, plotting and provenance notes. It runs separately.
