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
     - ``Dispersion.k-path``; optical windows; optical refractive index
     - A path for spectral output; VB/CB/photon windows for optics;
       refractive index for absorption, gain and emission.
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
     - Atom selection.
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
``optical_absorption``, ``optical_gain``, ``spontaneous_emission``.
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
     - Choose row/probe blocking automatically; overrides: ``probe``, ``block``.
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
       Monkhorst--Pack grid [KPMGmp]_.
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
settings. Windows must be ordered and disjoint. Emission and auto Fermi
also require a positive VB/CB separation lying inside an empty physical gap.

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

Numerical settings in ``optics.Solver``:

.. list-table::
   :header-rows: 1
   :widths: 34 19 47

   * - Keyword
     - Default
     - Use
   * - ``num_moments``
     - ``256``
     - Optical order, 2--46340; independent of scalar KPM order.
   * - ``num_random_vectors``
     - ``8``
     - Optical probes per k/channel; integer >= 1.
   * - ``seed``
     - Scalar seed
     - Positive seed; inherits ``Solver.seed``.
   * - ``workspace_mb``
     - ``512``
     - Positive tile-workspace budget, excluding H, mapped history and output arrays.
   * - ``block_size``
     - ``32``
     - Positive maximum contraction tile; reduced automatically to fit workspace.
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

Optical moments have two energy indices and cannot reuse scalar moments.
Absorption/gain apply occupation differences after reconstruction; emission
includes electron/hole populations before Jackson broadening. This avoids
populating broadened in-gap tails artificially. Finite-probe optical
estimates may be negative; the code reports them without clipping.

The background-index approximation excludes excitons, phonon-assisted
transitions, cavities, extraction and local-field corrections.
This is an independent-particle interband spectrum, not a full PL model.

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

Optical storage is separate: ``kpm_optics_cache.bin``. Unweighted optical
moments can be reused for new photon grids and occupations; population-weighted
emission records require matching temperature and chemical potentials.
For emission, the VB/CB separator must also match. Optical moments are not
extended from a shorter recurrence. See the log for rejection reasons.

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
runs, ``gpu_devices = auto`` uses the existing workload/memory guards;
optics uses one GPU. Overlap activates only for suitable single-rank jobs.

Automatic sparse layout is a structural eligibility choice, not a promise
that BSR is faster for every matrix. Explicit ``csr`` remains available.
Runtime summaries report actual kernels, devices, reuse and overlap.

Optics retains one probe history of about ``16 * D * M`` bytes in a
temporary file mapping, where D is Hamiltonian dimension and M the optical
order. It also needs moment tables of order ``M*M``; contractions scale
as ``O(R*D*M*M)``. Ensure sufficient output-directory disk space.
``workspace_mb`` is not a total-RSS limit. Device history caches and
tiles are bounded; mapped storage is removed after the solve.

Output reference
----------------

Only requested plots write their corresponding spectra. DOS and LDOS are
bin averages; the spectral function is evaluated at energy nodes.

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
   probes and two-energy bins.
5. For alloys, vary disorder realizations separately.

Energy/photon grid refinement alone cannot remove Jackson tails. Fermi-root
tolerances do not remove probe noise. No default parameter set guarantees
a converged band gap or optical onset.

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