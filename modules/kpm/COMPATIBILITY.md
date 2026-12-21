# Compatibility boundaries outside KPM

The audit compares feature/kpm with its common ancestor with main:
d5775afcad59e5b6af74de806999179c47a3758d. Comparing directly with the
current main tip also shows newer, independent DEC, particle-generation
and ASCII-output commits that are not KPM changes. They were not reverted
or copied by this cleanup.

## Shared runtime and API

| Area | Finding and compatibility boundary |
| --- | --- |
| EigenvalueProblem | assemble_k_point is a virtual method with a default set-k-point/reinit/assemble implementation. Existing providers need no override, but the base vtable changes: the core and provider modules must be rebuilt together. |
| ETB provider | ETB overrides the base assembly method directly. Reuse is enabled only for a caller-declared fixed-environment sweep; ordinary ETB assembly still clears/updates fields. The reuse flag is restored on exceptions. |
| Kspace layout | New data fields shifted the original public class layout. Sampling policy is now computed from the existing ModelOptions; generated periodic counts are stored in those options. No new instance fields or virtual methods remain. |
| Kspace copies | The existing ModelOptions copy carries generated periodic metadata. Canonicalization reads raw metadata without modifying the options-used set. |
| Legacy k integration | Legacy wedge topology, refinement formula and 1D auxiliary-basis convention are retained. New periodic/directional meshes require explicit modes. |
| KPM k integration | KPM explicitly selects its sampling mode and stable reciprocal basis, including spectral-path construction. Periodic endpoint folding applies only to meshes carrying generated periodic counts. |
| QGAUSS | The density calculation still uses its original direct quadrature branch. The removed point map was consumed only by QTRAP. |
| Messages | The filter is a thread-local, opt-in scope. Without a filter, info output follows the original path; warning/error functions are not filtered. |
| Utils | The cstdint/cstdlib include adjustment has no numerical or runtime effect. |
| Parallel startup | The earlier thread-policy cleanup retains legacy libMesh settings and scopes KPM's temporary budget. See DEVELOPMENT.md and tests/README.md. |
| Shared CUDA API | Additive, SDK-independent interface. Automatic device-order environment mutation is disabled. Existing ETB eigensolvers no longer call the shared device selector or its added MPI guard. |
| ETB optical matrix | The fixed-width format buffer now has automatic storage ownership; valid format strings and padding are unchanged. This removes the old per-call allocation leak. |

Source-level fallback and the existing module workflows are preserved; binary
compatibility with previously compiled EigenvalueProblem providers is not.
The assembly operation is integrated directly into the base API, as requested
during review, instead of using a second provider interface to preserve the old
vtable. Rebuild the core and all modules with matching headers, compilers and
dependencies. Do not load old provider binaries with the changed core.
The maintainer must coordinate the API/major-release version transition before
release, including the corresponding public-header version annotations.

## Build and SDK

| Area | Compatibility boundary |
| --- | --- |
| Make.common.in | Does not load Make.cuda globally, so CUDA_ARCHS/default-flag variables do not change legacy modules. Older SDKs without the helper can still build their old modules. |
| Make.rules | New CUDA rules require an explicit CUDA_SOURCES consumer; missing helper errors are restricted to that path and skipped for cleaning. Existing C/C++/Fortran rules are unchanged. |
| src/utils/Makefile | The added CudaRuntime dependency now follows Make.rules, so all remains the default goal; a clean utility build must not stop after one object. |
| ETB/UPTight | The wrapper uses UPTight's own architecture defaults and existing configure arguments. It no longer calls tc_cuda_init, passes KPM architecture flags, or forces configuration-stamp clean rebuilds. |
| build_module dependency parser | Collects every prerequisite token instead of discarding lines with two or more than three entries, preventing stale module objects after shared-header changes. |
| Build errors | Dependency failures remain visible. Successful legacy builds do not need a new variable. Intentionally reusing artifacts after a failed dependency build is not treated as a supported compatibility guarantee. |
| Cleaning | The ETB wrapper does not copy/install libuptight.so during cleanup goals. |
| Direct ETB builds | In a configured source tree the wrapper Makefile is regenerated from its template when needed, even without a top-level make. SDK trees without config.status retain their existing wrapper. |
| SDK | Packaging includes Make.cuda and its compiler-query helper. Header collection exports the current include/tibercad tree, while retaining the historical manifest path for older layouts. |
| Module registration | KPM is added to the normal module build list. No existing module is removed or renamed. |
| Ignore files/submodules | The extra ignore rule covers a generated build stamp. Existing child-repository commit pointers were not changed by this cleanup. |

The header collector's historical hardcoded external-library versions are
a pre-existing packaging limitation; this cleanup does not claim to validate
SDK generation against every local dependency layout.

## Verification status and required runtime checks

Only source/diff checks were performed in this audit. No compiler, build,
module test, Git commit or external-library update was executed.

Before release, compare matching baseline/feature builds for:

* ETB dispersion and density with legacy 1D, 2D and 3D sampling, including
  non-axis-aligned 1D periodic directions and both Gaussian/trapezoidal rules.
* EFA and other old EigenvalueProblem providers, including assembly fallback.
* NEGF k integration and independent continuum modules.
* ETB GPU eigenvalue solvers using their original launch environment.
* KPM fixed-structure reuse, spectral/unfolding and optical matrix assembly.
* Kspace copies and new periodic/directional modes; confirm weights sum to
  the same domain measure and endpoint folding conserves total weight.
* CPU/CUDA builds, module-specific builds and clean/distclean; SDK/external
  module compilation with old/new helper availability.
* The thread-policy and mixed-module sequence cases listed in tests/README.md.

Numerical regression outputs must come from matching physical inputs and
parameter files. Do not copy KPM-produced spectra into the independent
validation reference to conceal a mismatch.
