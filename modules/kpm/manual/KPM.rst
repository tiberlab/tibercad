.. _KPMTheory:

Kernel Polynomial Method
========================

The ``kpm`` module calculates the density of states (DOS) and integrated
density of states (IDOS) of a sparse Hamiltonian. It can also calculate
its momentum-resolved spectral function, atom-resolved local density
of states (LDOS), and interband optical response. Total traces use stochastic
Chebyshev moments and Jackson damping. The calculation uses matrix–vector
products and requires no eigenvalues or eigenvectors. See [KPMWeisse]_
for the expansion and the Jackson kernel.

Incremental builds
------------------

Use ``make -C modules/kpm`` from the repository root, or the normal top-level
build. The module Makefile invalidates its C++ objects together when local
headers change, preventing different class layouts from being linked into
one library. This works around the current ``build_module`` dependency parser,
which can miss local headers grouped on one compiler-generated dependency line.
Direct ``build_module`` calls bypass this module-local invalidation. An object
size check at optical initialization reports stale mixed objects explicitly.

CUDA builds use TiberCAD's shared configuration (see the README CUDA
section). The default ``CUDA_ARCHS=auto`` builds native images for every
generic architecture supported by the configured compiler, plus PTX for
the newest selected architecture. No GPU is needed on the build/login
node. Optional ``CUDA_ARCHS`` and ``NVCCFLAGS`` overrides apply consistently
to KPM and to the TiberCAD build wrapper for ETB's independent uptight
library. Explicit architecture options in ``NVCCFLAGS`` take precedence.

Changing the toolkit or effective flags invalidates existing CUDA objects.
After updating the shared runtime/API, run the normal top-level
``make`` once; a module-only build cannot update the core library.
Subsequent KPM-only source changes can use ``make -C modules/kpm``.

With ``backend=gpu``, KPM uses the shared runtime's device selection and
logs the GPU name, visible ordinal, compute capability and memory.
The shared startup sets ``CUDA_DEVICE_ORDER=PCI_BUS_ID`` for SLURM GPU
jobs before MPI initialization, unless the user already selected an order.
The device log includes the effective mask and ordering.
The scheduler's ``CUDA_VISIBLE_DEVICES`` is respected; no
``CUDA_SELECT_GPU`` export is normally needed. KPM uses one GPU on its
solver root. It checks its kernel image before k sampling or Hamiltonian
assembly and reports incompatible binaries early. A toolkit that no
longer supports an old GPU cannot generate native code for it.

Hamiltonian provider
--------------------

Set ``hamiltonian`` to the simulation name of a module that provides a
Hamiltonian through the standard TiberCAD matrix assembly and CSR export
interface. The provider can be an ``empirical_tb`` simulation or another
module implementing that interface. KPM reads the lattice vectors and the
effective periodic directions directly from the device's Atomistic
structure, including periodic directions set implicitly for 1D and 2D
meshes. The DOS is integrated using the selected k-sampling method.
KPM requests a Hamiltonian at each representative point. Run simulations that supply
inputs such as strain or electrostatic potential before running KPM.

The provider must supply a complete Hermitian matrix in an orthogonal
basis. CSR can be full or include only the upper or lower triangle.
Both zero-based and one-based CSR are supported. Under MPI, assembly and
CSR export follow the provider's communicator rules and KPM evaluates the
moments on its root rank. The provider must make the complete CSR
available there.

Use a dedicated provider instance if the same input also uses the
provider's eigenstate results. The KPM calculation reinitializes the
provider when it changes k-point.

Example
-------

The following example uses a fully periodic 3D Atomistic structure
named ``bulk`` and a region named ``Quantum``. The simulation named
``tb_for_dos`` supplies the matrix to ``spectrum``. ::

  Module empirical_tb
  {
    name = tb_for_dos
    regions = Quantum
    atomistic_structure = bulk
  }

  Module kpm
  {
    name = spectrum
    hamiltonian = tb_for_dos
    energy_window = (-2.0, 4.0)
    num_energy_points = 1501
    num_moments = 2048
    num_random_vectors = 8

    k-sampling
    {
      atomistic_structure = bulk
      method = wedge
      number_of_elements = (8, 8, 8)
    }
  }

  Simulation
  {
    solve = (spectrum)
    resultpath = output
  }


Optical response
----------------

Add optical outputs to the module-level ``plot`` list and put all optical
settings in an ``optics`` block. For example, for bulk GaAs with a gap
approximately between -0.8 and 0.6 eV ::

  Module kpm
  {
    name = optical_spectrum
    hamiltonian = tb_for_dos
    plot = (optical_absorption, optical_transitions)
    backend = cpu

    k-sampling
    {
      atomistic_structure = bulk
      method = wedge
      number_of_elements = (4, 4, 4)
    }

    optics
    {
      valence_window = (-5.0, -0.1)
      conduction_window = (0.1, 5.0)
      photon_energy_window = (0.5, 4.0)
      polarization = isotropic
      num_moments = 256
      num_random_vectors = 8
      num_energy_bins = (512, 512)
      num_photon_energy_points = 701
      temperature = 300
      # No Fermi option: filled VB / empty CB (default absorption).
      refractive_index = 3.5
      workspace_mb = 512
      block_size = 32
      save_cache = overwrite
    }
  }

These are example discretizations, not converged parameters. Increase
moments, probes and k-grid density separately to establish convergence.
A smaller photon-energy step only samples the resulting curve more finely;
it does not improve the Jackson energy resolution.

The first version supports a fully periodic 3D ``empirical_tb`` Hamiltonian
in an orthogonal basis. It calculates independent-electron, vertical
(q approximately zero), interband transitions. Alloy disorder and relaxation
enter through the Hamiltonian and optical operator. Excitons, phonon-assisted
transitions, Drude/intraband response and photon transport are not included.
Emission is the intrinsic spontaneous-emission rate, not a measured PL signal.
With one equilibrium Fermi level and no injected carriers, the thermal rate
can be extremely small even when absorption is strong. Use two physical
quasi-Fermi levels to model carrier injection, not to hide numerical errors.
The two energy windows define the initial valence and final conduction
subspaces; they must not overlap. The code does not infer a band partition
from DOS peaks. Include every initial/final state relevant to the requested
photon range; truncated windows omit transitions and oscillator strength.

The optical matrix is assembled using the same ``P_matrix``/``poldir``
interface as ``opticstb``. Its eV angstrom matrix elements are converted to
velocity, ``v = P / hbar``, with explicit eV-to-joule and angstrom-to-metre
factors. This inherits the provider's tight-binding optical convention,
including any intra-atomic contributions it does or does not implement.
No eigenstates, finite-difference derivative or bare position difference
between periodic images is introduced by KPM. The provider's H buffer is
restored after P-matrix use. The volume is the determinant of its actual
Atomistic lattice, not a reference primitive-cell volume. No extra spin
multiplicity is applied: the trace counts the represented Hamiltonian basis.

``optics`` options
^^^^^^^^^^^^^^^^^^

All energies and chemical potentials below are in eV on the Hamiltonian's
energy reference.

===============================  ====================  ====================================================
Option                           Default               Meaning
===============================  ====================  ====================================================
``valence_window``               required              Initial electron energies, two increasing limits.
``conduction_window``            required              Final electron energies, two increasing limits.
``photon_energy_window``         required              Two increasing, strictly positive photon energies.
``polarization``                 ``isotropic``         Average xx, yy, zz, or a real vector ``(ex,ey,ez)``.
``num_moments``                  256                   Chebyshev orders along each energy axis.
``num_random_vectors``           8                     Trace probes for each polarization channel.
``seed``                         module ``seed``       Positive random seed.
``num_energy_bins``              ``(2*M,2*M)``         Initial/final energy bins; one integer sets both.
``num_photon_energy_points``     501                   Number of points in each one-dimensional output.
``block_size``                   32                    Maximum contraction tile width; reduced to fit.
``workspace_mb``                 512                   Recurrence-tile budget in MiB; see storage below.
``temperature``                  300                   Carrier temperature in kelvin, including zero.
``fermi_energy``                 unset                 Number, or auto for charge-neutral equilibrium.
``electron_quasi_fermi_energy``  unset                 Electron chemical potential for final CB states.
``valence_quasi_fermi_energy``   unset                 Electron chemical potential for initial VB states.
``refractive_index``             required for spectra  Prescribed positive, real background index.
``save_cache``                   ``none``              ``none``, ``overwrite`` or ``append``.
``load_cache_from``              empty                 Optical moment-cache filename.
===============================  ====================  ====================================================

Here ``M`` is ``optics.num_moments``. The module-level DOS/LDOS energy
window, moment count, probe count and tetrahedron setting do not control
optical reconstruction. The existing module ``backend`` selects CPU or GPU;
``cpu_parallel``, colored probes and ``gpu_sparse_format`` currently apply to
the existing DOS/spectral kernels. The optical GPU kernel uses full CSR.

A supplied real polarization vector is normalized automatically; complex
circular polarizations are not supported. The isotropic result is the mean
of three independently estimated Cartesian channels. Optical sampling uses
the existing ``k-sampling`` settings but disables crystal symmetry reduction:
a response at fixed polarization is not a scalar under arbitrary rotations.
Wedge sampling therefore uses the full periodic reciprocal cell. GMP retains
explicitly requested time reversal, whose validity remains the user's
responsibility. DOS and LDOS sampling are unchanged. Optical integration is
weighted k-point quadrature with Jackson broadening; the existing scalar
KPM-quantile tetrahedron approximation is not applied to optical matrix
correlations. ``write_k_mesh`` also writes ``kpm_optics_k_mesh.msh``.

With no Fermi or quasi-Fermi option, occupation defaults to **filled VB and
empty CB**. Absorption therefore needs no Fermi energy and no carrier-density
prepass. Ground-state gain is minus absorption; spontaneous emission is exactly
zero because there are no electron/hole pairs. A ground-state emission-only run
skips the optical recurrences and moment cache.

Set ``fermi_energy`` to a number for specified equilibrium occupation, or to
``auto`` for the charge-neutrality solve described below. Alternatively, set
**both** quasi-Fermi energies for injected carriers; these choices are mutually
exclusive. Both quasi-Fermi energies describe **electron** occupations, also
in the VB. For example ::

  electron_quasi_fermi_energy = 0.65
  valence_quasi_fermi_energy = -0.85

The missing VB electron probability is the hole occupation; there is no
sign reversal of the VB chemical potential. Transition density alone needs
neither a chemical potential nor a refractive index. Absorption, gain and
emission use a prescribed, frequency-independent real refractive index;
they do not reconstruct the dispersive real dielectric function from a
truncated Kramers--Kronig integral.

Automatic equilibrium Fermi energy
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To include equilibrium thermal occupation without guessing Fermi energy,
add to the ``optics`` block ::

  fermi_energy = auto
  temperature = 300
  ionized_doping = 0

The default ``ionized_doping = 0`` assumes an intrinsic, neutral semiconductor
and solves ``n = p``. For doped material this parameter is the **signed net
ionized** donor-minus-acceptor density, in cm^-3, and the equation is
``n - p = ionized_doping``. A positive value means n-type. It is not the total
chemical dopant concentration: partial ionization, charged defects, electrostatics
and dopant-level occupations must be supplied by an appropriate physical model.
The code does not infer a charge state from the species labels alone.

The limits ``valence_window[1]`` and ``conduction_window[0]`` must have a
positive separation **inside an empty physical gap**. They define the VB/CB
partition, not a Fermi search bracket. Carrier counting includes the full
Hamiltonian bands, including states outside the outer optical energy-window
limits. It counts only the represented basis, with no extra spin factor.

The prepass evaluates matrix-function traces directly:

.. math::

   n(F,T)=\frac{1}{V}\operatorname{Tr}[P_C f(H;F,T)],\qquad
   p(F,T)=\frac{1}{V}\operatorname{Tr}[P_V(1-f(H;F,T))].

Smooth Chebyshev band-amplitude filters are flat within the VB and CB, and
change only inside the declared empty separator. One filter supplies both
projected probes, using ``S_C = I-S_V``. Band-projected stochastic Lanczos
quadrature [KPMSLQ]_ then supplies positive weights for the Fermi functions.
Only the small Lanczos tridiagonal is diagonalized; the full Hamiltonian's
eigenstates are not solved. No DOS curve, energy histogram or Jackson-broadened
DOS is built or integrated. The density solve is independent of
``num_energy_bins``, ``num_photon_energy_points`` and ``tetrahedron``.

The scalar root solve reuses quadrature nodes and weights for every trial
Fermi energy; it performs no further H products. Electron and hole traces
are accumulated separately in logarithmic form, avoiding subtraction of
nearly equal total electron counts and underflow of tiny thermal populations.
Two complete Lanczos reorthogonalization passes prevent ghost eigenvalues.
The basis uses a temporary, automatically removed file mapping; CUDA uses
bounded device tiles. The prepass follows the existing CPU/GPU ``backend``.
The Fortran core also links LAPACK for the small tridiagonal eigensolve.

Numerical controls, all inside ``optics``:

* ``fermi_tolerance = 1e-6``: energy convergence tolerance in eV.
* ``fermi_density_tolerance = 1e-3``: relative density/root-balance tolerance.
* ``fermi_max_lanczos_steps = 512``: maximum quadrature order, from 16 to 4096.
* ``fermi_num_random_vectors``: probe count, normally inherited from
  ``optics.num_random_vectors``. Without an explicit value, H dimensions up
  to 64 use all unit basis vectors, removing trace sampling noise. A supplied
  count at least as large as the dimension also uses the complete basis.

Lanczos starts at up to 64 steps. Nested quadratures must agree on both
Fermi energy and densities; otherwise the order doubles up to the configured
limit. Refinement repeats the band-projection/H assembly pass, with identical
probes. Only the small quadratures survive between root evaluations, not all
Hamiltonians or Lanczos vectors across the k-grid. Each pass assembles H once
per k-point; it does not assemble P. Optical processing assembles H/P afterwards.
This setup has a real cost and is skipped for default occupation. It does not
alter DOS or LDOS sampling.

The numerical convergence checks are distinct from stochastic sampling error.
The log reports an estimated standard error in Fermi energy for random probes;
increase ``fermi_num_random_vectors`` if it is too large. The root tolerance
is not an accuracy guarantee for a finite probe count. The code rejects an
unresolved band projection, a nonempty declared separator, or carrier densities
below a conservative projected-Krylov precision scale; it does not invent an
intrinsic Fermi level from in-gap tails. Tightening quadrature tolerances does
not replace convergence in k-grid, probes and band-filter precision.

At exactly zero temperature and zero ionized doping, any Fermi energy inside
the gap has the same occupation. Auto uses the midpoint of the declared
separator as a convention and returns ``n=p=0`` without a density prepass.
Automatic Fermi with nonzero ionized doping requires positive temperature.

The prepass writes ``kpm_optics_carriers.dat`` with columns
``Fermi_eV n_cm^-3 p_cm^-3``. Its comments give temperature, ionized doping,
logarithmic densities and the estimated sampling error. Optical output headers
also record the chosen occupation mode and carrier data. Densities below the
floating-point output range appear as zero, while their logarithms remain
available.

The carrier quadratures are transient and are recomputed for each auto run,
even with an optical moment cache. Unweighted optical cache records still
reuse normally. Emission cache records require the solved temperature/Fermi
levels to match; changing k-sampling can change the automatically solved Fermi
level and therefore require new weighted emission moments. Manual Fermi and
quasi-Fermi options keep their existing behavior. Auto Fermi describes thermal
equilibrium and does not infer laser-generated carriers or a PL pump level.

Calculation and normalization
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Following the two-energy expansion of [KPMWeisse]_, define

.. math::

   \Phi(E_i,E_f) = \frac{1}{V}
     \operatorname{Tr}\!\left[\delta(E_i-H)\,v^\dagger\,
                              \delta(E_f-H)\,v\right].

The optical moments are
``Tr[T_m(H_scaled) v^dagger T_n(H_scaled) v]``. Per-k Gershgorin bounds
safely scale H, and integrated Jackson basis functions reconstruct masses
on a common physical-energy grid. Moments at different k-points are not
averaged before converting their different energy scalings. The resulting
``Phi`` is occupation independent. Absorption/gain use
``f_v - f_c`` in post-processing. Spontaneous emission instead computes a
separate population-weighted table **before** Jackson broadening. Applying
``f_c * (1-f_v)`` to the already broadened, unweighted density is incorrect
at finite resolution: small in-gap Jackson tails can overwhelm exponentially
weak near-gap thermal emission and produce a spurious low-energy peak.

The exact Jackson-broadened density is nonnegative. Its finite-probe
stochastic trace estimate need not be nonnegative pointwise. Negative bins
are retained and reported with their minimum and relative absolute weight;
there is no clipping or promise of positivity at finite probe count.
Check convergence before interpreting weak absorption or gain. Jackson
broadening also produces tails near band edges: the photon/energy grid
spacing is not the physical resolution. The log reports an approximate
Jackson width ``pi * half_width / M`` on each energy axis. This is a
broadening scale, not a guaranteed onset-energy error.

For photon energy ``W`` in eV and ``omega = W * eV_to_J / hbar``, the
implementation integrates

.. math::

   I_{net}(W)&=\int \Phi(E,E+W)[f_v(E)-f_c(E+W)]\,dE,\\
   I_{em}(W)&=\int \Phi_{em}(E,E+W)\,dE.

Here the exact, unbroadened emission density is

.. math::

   \Phi_{em}(E_i,E_f)=\frac{1}{V}\operatorname{Tr}
     [h_v(H)\delta(E_i-H)v^\dagger f_c(H)\delta(E_f-H)v],
   \qquad h_v(H)=1-f_v(H).

The implementation uses Chebyshev amplitude filters for VB holes and CB
electrons. Their band partition is constant in the selected windows and
smoothly changes only in the interval between them. For emission this
separation must be positive and lie inside the physical gap; it is not an
inferred band gap or a photon-energy cutoff. No GaAs gap value is hardcoded.
Fermi-operator Chebyshev expansion follows the same functional-calculus idea
as [KPMYuan]_ (the population-specific two-energy contraction is given below).
Finite-temperature filter order is chosen independently of the output
moment count, using an oversampled polynomial-approximation check. The
log summarizes the range of chosen orders; per-k-point orders appear only
on stdout. Filters that cannot resolve the requested occupation functions
fail explicitly. At zero temperature, partially filled
bands use a separate Jackson occupation filter and its convergence must also
be checked. An empty electron or hole window gives exactly zero emission.

For each probe, start with ``u = sqrt(h_v(H)) r``, store
``v T_m(H) u``, and contract against ``T_n(H) f_c(H) v u``. Electron filtering
applies the square-root amplitude filter twice, improving accuracy for tiny
populations. The weighted moment table is not symmetrized between initial
and final energies. Occupation is not applied a second time to its reconstructed
density. Jackson broadening is applied to those weighted moments during
reconstruction. This ordering preserves weak thermal populations instead of
exponentially amplifying in-gap tails. If the total thermal carrier weight
is at the numerical filter floor, a log warning and the output header flag
that the emission spectrum and its peak may be unresolved.

Photon integration uses the bin-density interpolant. The unweighted net
response is split at energy-grid and Fermi transitions; the emission density
already contains its populations and needs only the energy-grid crossings. With
``q = 1.602176634e-19 J/eV``, SI constants give

.. math::

   \sigma_1(\omega)&=\frac{\pi e^2}{\omega q}I_{net}(W),\\
   \epsilon_2(\omega)&=\frac{\sigma_1}{\epsilon_0\omega},\\
   \alpha(\omega)&=\frac{\sigma_1}{\epsilon_0 n_r c}.

``alpha`` in this expression is in inverse metres; the file converts it
to inverse centimetres. It is the net coefficient including stimulated
emission, and ``gain = -alpha``. The optical relation uses the prescribed
real index, appropriate as a background-index approximation.

For isotropic ``Phi = (Phi_xx+Phi_yy+Phi_zz)/3``, the **total**, direction-
and polarization-integrated spontaneous rate per volume per eV is

.. math::

   R(W)=\frac{n_r e^2\omega}{\pi\epsilon_0\hbar c^3}I_{em}(W).

For a single real polarization it is instead the **differential** rate
``dR/dOmega = n_r e^2 omega I_em / (8 pi^2 epsilon0 hbar c^3)`` per selected
transverse polarization and solid angle; choose a propagation direction
perpendicular to that vector. A single-polarization result is not labelled
as angular-integrated emission. These rates assume a homogeneous optical
background; cavity, extraction and local-field corrections are absent.

Output files
^^^^^^^^^^^^

Only requested ``plot`` entries write files:

* ``optical_transitions``: ``kpm_optical_transitions.dat`` has columns
  ``E_initial E_final E_photon Phi``, with energy in eV and ``Phi`` in
  ``(m/s)^2 / (m^3 eV^2)``. A blank line separates initial-energy rows;
  final energy varies fastest. For example ::

    set pm3d map
    splot 'kpm_optical_transitions.dat' using 1:2:4 with pm3d

* ``optical_absorption``: ``kpm_optical_absorption.dat`` has columns
  ``E_photon sigma1 epsilon2 alpha``, in eV, S/m, dimensionless and cm^-1.
* ``optical_gain``: ``kpm_optical_gain.dat`` has columns
  ``E_photon gain``, in eV and cm^-1. Positive gain means amplification.
* ``spontaneous_emission``: ``kpm_spontaneous_emission.dat`` has columns
  ``E_photon rate power``. For isotropic output the units are eV,
  photons/(s cm^3 eV), and W/(cm^3 eV). For single-polarization output,
  rate and power are additionally per steradian, as stated in the header.

Storage, performance and optical cache
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

At each integration k-point, H is built once and reused across the
polarization channels. P matrices are assembled only for the required
Cartesian components; a general linear direction combines the matrices
before evaluating moments. The isotropic channels are averaged at the moment
level for each k-point, so each table is reconstructed only once. Transition
density, absorption and gain share unweighted moments. Emission requires
its own weighted recurrences and contractions, while reusing H, P and
the temporary history. An emission-only run skips unweighted moments.
Amplitude filtering adds sparse products per probe; requesting both absorption
and emission therefore costs more than absorption alone.
The optical trace contains two operators and two energy indices, and its
moments cannot be obtained from scalar DOS/LDOS moments. It therefore has
its own stage and cannot reuse a scalar DOS cache.

The CPU kernel uses OpenMP CSR matrix-vector products and BLAS tile
contractions. With a CUDA build, the GPU kernel uses sparse products and
cuBLAS contractions, reducing its tile width when device memory is limited.
Increasing M is more expensive than in ordinary DOS KPM: contractions scale
as ``O(R * D * M^2)`` in addition to the sparse recurrences. Isotropic output
requires three channels. No speedup factor over eigenstate calculations is
assumed for small systems.

Only one probe's ``v T_m(H) r`` history (with a population-filtered source
for emission) is retained, in a reclaimable file
mapping of approximately ``16 * D * M`` bytes (complex doubles). The mapping
is reused across probes, channels and k-points, then removed automatically;
there must be enough free disk space in the output directory. This is a
CPU/GPU memory tradeoff, not zero storage cost. ``workspace_mb`` bounds the
explicit recurrence/contraction tiles, excluding CSR matrices, moment and
energy arrays, BLAS internals and reclaimable mapped pages. It is not a
hard limit on total process RSS. RAM also holds a few ``M*M`` moment tables, one two-energy grid per requested
moment family, and the BLAS reconstruction workspace. The log reports the
history size and chosen tile width. No eigenvector or probe history is saved
in the persistent cache.

``optics.save_cache`` controls the separate ``kpm_optics_cache.bin``.
It stores averaged M-by-M moments for each k-point and polarization channel,
their scaling bounds, dimension, coordinates and compact fingerprints of H
and the optical matrix. Storage is approximately ``8*M*M`` bytes per record,
plus small headers: at M=256, about 0.5 MiB per k-point per channel. A large
k-grid or isotropic run can still produce a large cache. It is opt-in.

``overwrite`` writes the current grid; ``append`` preserves compatible old
records and adds missing ones; ``none`` saves nothing. Set
``optics.load_cache_from`` explicitly to reuse another optical cache.
Append automatically reads its existing output cache. Both modes use a
lock and atomic replacement. An incompatible append leaves the old file
unchanged and logs why saving was disabled.

Before saving, the log reports the number of records, estimated temporary
cache size and available disk space. Atomic replacement requires room for
the entire new cache in addition to the existing file; append has this
same staging cost. The recurrence history described above also needs disk
space. For example, M=1000, 64 k-points, three polarizations and both
unweighted/emission tables need about 2.86 GiB for the new cache alone.
If free space is insufficient, saving is disabled before moment evaluation.
Cache I/O failures during saving also disable it, report the system error
when available and remove the incomplete temporary cache. The existing
cache is preserved, compatible records remain readable, and computation and
spectrum output continue. Free-space checks cannot predict concurrent disk
usage or all filesystem quotas. To reuse a cache without staging a new one,
set ``optics.save_cache = none`` and specify ``optics.load_cache_from``.

Compatibility includes the algorithm version, polarization definition,
atomic species/positions/lattice, dimension, optical moment/probe count,
seed and backend. One seeded cached point is checked by rebuilding H and
P. Every reused requested record also checks its H/P fingerprints and
scaling. This does not store either matrix or their entries. Matrix assembly
is still needed on cache hits; the expensive recurrences/contractions are
skipped. Unweighted records remain compatible when changing k-grid, energy binning,
energy windows, photon grid, temperature, occupations or refractive index.
Emission records have a separate key containing temperature, both chemical
potentials, band-partition limits and the population-filter algorithm version.
Their populations are already included: old unweighted records cannot supply
emission, and changing those carrier parameters requires new weighted moments.
Existing absorption cache records remain usable. A change to outer energy
limits or photon grids can still reuse compatible emission records if the
band-partition limits are unchanged. Cache append can retain records for
several populations. Each additional weighted table costs another
``8*M*M`` bytes per k-point/channel. A changed moment count, probe count, seed,
polarization, structure or Hamiltonian requires recomputation, with a reason
in the log. Optical moments are not extended from a previous shorter recurrence.

Atom-resolved LDOS
------------------

For example, add these module-level options to the example above ::

  plot = (dos, ldos)
  ldos_atom_list = (Ga, N, 25:40, 100)
  tetrahedron = true

The initial implementation supports ``empirical_tb`` with an identical,
consecutive spin-orbital basis on every atom, without hydrogen passivation.
LDOS sums all basis-orbital spectral measures of each selected atom.
Jackson damping and IDOS differences give nonnegative bin-averaged LDOS,
up to numerical roundoff. Selecting every atom costs one recurrence per
Hamiltonian basis orbital and can be more expensive than stochastic DOS.
Select only the atoms needed when working with large cells.

Atomic LDOS is not generally invariant under spatial symmetries that
permute atoms. LDOS therefore uses its own quadrature: for wedge sampling,
it covers the full periodic reciprocal cell with the requested subdivisions;
for GMP, it disables spatial symmetry reduction while retaining explicitly
requested time reversal (which must be valid for the Hamiltonian).
Enabling LDOS does not change the DOS grid, shift, weights or symmetry options.
The log reports DOS and LDOS integration point counts separately. LDOS may
need more points than DOS; these points never enter the DOS quadrature.

LDOS tetrahedron integration evaluates a total-spectrum reference on its
own mesh vertices. All selected atoms share that reference's quantile
energies and gap splits; local CDF differences give the mass of each atom
in those common intervals. DOS and LDOS retain their own tetrahedra and
integration weights. The atomic projection is interpolated
linearly at the tetrahedron vertices, using positive barycentric weights.
This remains a KPM spectral-quantile approximation, not an eigenstate-resolved
PDOS. Increase both ``num_moments`` and ``tetrahedron_quantiles`` to check
its energy convergence, as well as refining the k-grid.

LDOS is not saved in the moment cache. Its auxiliary total-spectrum moments
can reuse matching total/spectral moments from the current run or the cache.
Each reference k-point is computed only once even when outputs overlap.
Each LDOS pass builds H(k) once for all selected atoms; a separate total-trace
reference pass can be needed beforehand. Jackson-only LDOS skips that reference pass when
``energy_window`` is explicit or the requested DOS already supplies the
energy grid. With both DOS and LDOS requested, their output energy bins
match; automatic limits are obtained from DOS without changing its sampling.
The recurrence workspace and atom moment batches are bounded. Large output
accumulators use automatically removed temporary disk storage, so sufficient
free disk space is needed. No Chebyshev vectors are retained between batches.

``kpm_ldos.dat`` contains geometry in comment records followed by one wide
numeric table. Energy bins match ``kpm_dos.dat``. For selected atoms 1 (Ga)
and 35 (N), the column header with tetrahedra enabled is ::

  # columns: E_eV Ga1(J) N35(J) Ga1(T) N35(T)

``J`` means Jackson and ``T`` means tetrahedron. All Jackson columns precede
all tetrahedron columns. Atom indices retain their original 1-based values;
geometry coordinates are in angstrom and LDOS is in states/eV/atom.
DOS remains in ``kpm_dos.dat`` and always uses its original total-trace
estimator and quadrature. LDOS never overwrites that file, even when all
atoms are selected. The sum of all atomic LDOS approaches DOS as the two
quadratures converge and trace/quantile errors decrease; their finite-grid
results need not agree exactly. Selecting only some atoms gives a partial
rather than total density of states.

Gnuplot ignores the geometry comments, for example ::

  plot 'kpm_ldos.dat' using 1:2 with lines title 'Ga1(J)'

The generated ``kpm_ldos.spt`` reads this same data file in Jmol, reconstructs
the selected atoms, and colors them by ``property_ldos`` at the nearest
energy bin. Edit ``ldosEnergy`` and ``ldosMethod`` (``J`` or ``T``) at the top,
then run from the output directory ::

  jmol -s kpm_ldos.spt

The property ``property_original_index`` preserves the input atom indices.
The viewer shows atomic values, not a continuous real-space orbital density.

Options
-------

``plot``
   List of outputs. The default is ``(dos)``. Select
   ``(spectral_function)`` for a k-path spectrum or
   ``(dos, spectral_function)`` for both. Add ``ldos`` for atom-resolved spectra,
   for example ``plot = (dos, ldos)``. Optical values are
   ``optical_transitions``, ``optical_absorption``, ``optical_gain`` and
   ``spontaneous_emission``, configured in the ``optics`` block above.
   DOS and LDOS use the Brillouin-zone
   integration mesh and the ``tetrahedron`` option.

``ldos_atom_list``
   Module-level atom selection, default ``all``. Accepts chemical elements
   such as ``(Ga, N)``, 1-based original atom indices such as ``(1, 25, 100)``,
   or inclusive ranges such as ``(1:10, 13:19, 99)``. These forms may be mixed.
   Repeated selections are deduplicated and sorted by original atom index.
   Absent elements and out-of-range indices are ignored with warnings;
   valid indices within a partially out-of-range interval are retained.
   An empty selection skips LDOS. Ignored unless ``plot`` includes ``ldos``.

``hamiltonian``
   Required name of the Hamiltonian provider simulation.

``save_cache``
   Controls writing ``kpm_cache.bin`` in the output directory.

   * ``none`` (default) does not write a cache.
   * ``overwrite`` writes a cache for the k-points used in the current run.
   * ``append`` creates the cache if it is missing. Otherwise it loads
     the existing output cache and adds only new k-point and projection
     entries after checking compatibility. An incompatible cache is
     left intact and the log explains why append was skipped.

``load_cache_from``
   String, default empty. Path to an additional input cache. Matching
   k-points reuse their moments. When both an append target and an
   additional input cache have a point, the append target takes precedence.

KPM compares metadata for the Hamiltonian provider, structure, spectral
bounds and probe settings, moment and probe counts, and backend. It
assembles the Hamiltonian at one randomly selected k-point per input
cache and verifies its dimension and matrix fingerprint. Output energy
settings and k-grids can change independently. Older caches remain
readable with matching settings. For older files a shared k-point helps
recover the original validation coordinates.


DOS and the unprojected spectral function share moments at matching
k-points. Unfolded projections use their own moment sets. KPM writes
whichever output needs the fewest outstanding moment sets first.

``energy_window``
   Pair of lower and upper limits of the output grid, in eV, given as
   ``(E_min, E_max)``. By default, the output grid spans the padded
   spectral bounds across all k-points. KPM uses the full Hamiltonian spectrum for its
   Chebyshev rescaling even when the output window is narrow.

``backend``
   Moment expansion backend. Default ``cpu``. Set ``backend = gpu`` to use
   an NVIDIA GPU with a TiberCAD build configured with
   ``--with-cuda=DIR``. Each MPI worker selects a GPU within its visible allocation. Use
   ``CUDA_VISIBLE_DEVICES`` to restrict the devices. KPM reports an error if the requested CUDA backend is unavailable.

``cpu_parallel``
   Selects the CPU Chebyshev kernel. ``probe`` assigns independent matrix–vector
   products to OpenMP workers. ``block`` applies the matrix to several probes
   together when the workspace permits. ``auto`` (default) selects blocks when
   enough work can be distributed across matrix rows to use at least as many
   workers as the independent products. The option applies to grouped unfolding
   and to single points. CUDA uses its own scheduling.

``num_energy_points``
   Number of equally spaced energy nodes, including both endpoints.
   Default ``1001``. The spectral function uses these nodes. DOS and LDOS
   use the bins between adjacent nodes. Finer sampling does not increase
   energy resolution.

``num_moments``
   Number of Chebyshev moments, including order zero. Default ``1024``.
   With ``M`` moments and rescaled half-bandwidth ``a``, the Jackson
   broadening near the center of the spectrum is approximately
   :math:`\pi a/M`. Increase the moment count to resolve narrower features.

``num_random_vectors``
   Number of random-phase vectors for the stochastic trace per k-point.
   Default ``8``. Increase it to reduce trace sampling error. LDOS uses each
   selected atom's orbital basis vectors, independently of this count.
   A stochastic total trace can still be needed to set the common energy
   range and tetrahedron quantiles.

``spectral_bounds``
   ``gershgorin`` (default) or ``lanczos``. Lanczos runs a short
   pilot for each Hamiltonian (GPU for large matrices with a CUDA backend,
   otherwise CPU, parallel for sufficiently large n/nnz) and uses padded Ritz estimates if they
   tighten the Gershgorin interval. It uses the same Chebyshev–Jackson
   reconstruction. The Ritz interval can miss eigenvalues. If the
   moments are non-finite or exceed the bound implied by
   :math:`|T_m(x)| \leq 1` (up to numerical tolerance), the expansion
   repeats with the Gershgorin interval and the same random probes.
   The moment check cannot certify the interval. Use Gershgorin when
   weak spectral tails or isolated states are important.

``lanczos_steps``
   Maximum pilot iterations with ``spectral_bounds = lanczos``. Default
   ``32``, minimum ``2``.

``probe_mode``
   ``random`` (default) or ``colored``. Colored probing greedily
   assigns different colors to directly coupled orbitals at each k-point.
   It multiplies one random phase vector per cycle by orthogonal
   Hadamard sign patterns. A full cycle cancels cross-color terms in
   the trace estimator. Its length is the next power of two greater
   than or equal to the number of colors. KPM rounds
   ``num_random_vectors`` up to a whole number of cycles, so the cost
   can increase. Unfolded spectra retain the projected random probes.

``gpu_overlap``
   Boolean, default ``true``. For sufficiently large scalar-moment jobs,
   overlap CPU assembly/export of the next K with GPU computation of the
   current K in single-rank runs. Multi-rank runs use distributed moments
   instead of this prefetch pipeline. MPI/provider calls remain on the main thread. A persistent
   compute thread owns the GPU buffers. At most one extra exported CSR is
   prefetched; small jobs stay synchronous. Worker startup/resource failure
   disables overlap for that solve and retains synchronous computation.
   The native executable requests MPI_THREAD_FUNNELED. If an embedding
   application supplies only MPI_THREAD_SINGLE, overlap is disabled.

``gpu_devices``
   Positive integer (default ``1``) or ``auto``. Caps the number of CUDA-visible
   GPUs used for large scalar moment jobs (DOS, LDOS and unfolding).
   ``auto`` uses the visible allocation, subject to workload and memory limits.
   Each GPU holds H and computes a disjoint range of the original probe
   indices. Exact RNG jumps preserve colored cycles and projected/basis
   probes; the total probe count is unchanged. Hardware bandwidth seeds the
   workload split, then measured rates adjust it. Additional host moment
   tables are capped at 256 MiB. A secondary-device failure retries the
   complete probe set on the primary GPU and disables multi-GPU for that solve.
   Request the GPUs through SLURM or CUDA_VISIBLE_DEVICES; physical GPU IDs
   are never interpreted as visible ordinals. This is single-node replicated-H
   parallelism, not distributed storage of H. In multi-rank DOS/spectral runs,
   each active MPI worker uses its selected GPU instead of this intra-process
   pool. Duplicate GPU identities on the same host are excluded from moment
   work. Optics currently uses one GPU.

``gpu_sparse_format``
   ``csr`` (default) or ``bsr`` with ``backend = gpu``. The BSR path
   groups consecutive ETB rows into orbital blocks using the matrix
   dimension and atom count. If the dimensions do not give an integer
   block size greater than one or the packed blocks would contain more
   than twice as many entries as the full CSR, KPM uses CSR. Large-matrix
   BSR batches use a shared-memory neighbor/probe tile when device limits
   permit. This keeps independent probes and double-complex arithmetic.
   The final log reports actual CSR/BSR calls, layout/padding fallbacks,
   tiled/cooperative batches and the packed/full-CSR entry ratio. Long
   streamed expansions automatically select baseline, cooperative CSR or
   tiled BSR kernels using a bounded setup benchmark. Trials overwrite
   first-step scratch without changing probes or accumulating moments.
   Choices are cached for at most eight workload shapes per device workspace.
   No extra user tuning is required.

``seed``
   Random seed, a positive integer.
   Default ``12345``.

K-space sampling
----------------

Use the ``k-sampling`` block inside ``Module kpm``. Existing module-level
sampling options and ``Dispersion`` blocks are still accepted. Values
in the nested block take precedence.

``method``
   ``wedge`` (default) or ``gmp``. Wedge sampling uses TiberCAD's
   k-space integration over the irreducible wedge. GMP generates a
   periodic generalized Monkhorst–Pack grid for the Jackson DOS of a
   fully periodic 3D Atomistic structure.

``atomistic_structure``
   Name of the structure used for the sampling cell. KPM defaults to the
   provider's structure, or the sole Atomistic structure in the device
   when the provider has none. With no Atomistic structure, the wedge
   method uses the continuum k-space setup.

``number_of_elements``
   Three positive integers for ``method = wedge``. Default ``(4, 4, 4)``.
   They divide the reciprocal-coordinate extents of the wedge along
   each axis. Nonperiodic axes of an Atomistic structure are ignored.
   Continuum calculations use the last one or two entries in 1D and
   2D. Isolated structures use Gamma. The wedge mesh retains boundary
   samples, and ``(1, 1, 1)`` uses the original wedge vertices.

``write_k_mesh``
   Boolean, default ``false``. Writes ``kpm_k_mesh.msh`` in the KPM
   output directory with Cartesian reciprocal coordinates (nm\ :sup:`-1`).
   The wedge method exports the mesh. GMP exports the full periodic
   point set with the integration weight on each representative.
   Export also works when ``dos`` is omitted from ``plot``. With LDOS enabled,
   ``kpm_ldos_k_mesh.msh`` additionally records its separate quadrature mesh;
   ``kpm_k_mesh.msh`` retains the requested DOS sampling.

``tetrahedron``
   Boolean. Set to ``true`` to add the tetrahedron DOS with either
   ``method = wedge`` or ``method = gmp`` in 3D.

Generalized Monkhorst–Pack grids
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For example, for a nonmagnetic bulk crystal with the same spatial
symmetry in its Hamiltonian and Atomistic structure ::

  k-sampling
  {
    method = gmp
    min_distance = 15.0
    min_total_kpoints = 64
    shift = gamma
    symmetry = crystal_and_time_reversal
    tetrahedron = true
    write_k_mesh = true
  }

The example distance is a starting point for a convergence study.
GMP follows Wang et al. [KPMWang]_ and selects a grid locally. It
minimizes the number of symmetry representatives, subject to the
minimum point count and periodic distance.

``min_distance``
   Nonnegative lower bound on the shortest vector of the corresponding
   real-space sampling superlattice, in angstroms. Default ``0``.

``min_total_kpoints``
   Positive lower bound on the number of points in the full periodic
   grid, before symmetry reduction. Default ``1``. Specify at least one
   of this option and ``min_distance``.

``shift``
   ``gamma`` (default) includes Gamma. ``auto`` also considers
   symmetry-preserving half-grid shifts.

``symmetry``
   ``none`` (default) uses all grid points. ``time_reversal`` identifies
   opposite k-points. ``crystal`` finds spatial symmetries of the
   decorated periodic atomic structure, respecting species, site type,
   label and region. ``crystal_and_time_reversal`` enables both.
   Select only symmetries of the Hamiltonian, including applied fields
   and other inputs to the Hamiltonian.

``symmetry_tolerance``
   Positive Cartesian distance tolerance for detecting structural
   symmetries, in angstroms. Default ``1e-5``.


Experimental tetrahedron DOS
----------------------------

Set ``tetrahedron = true`` to integrate the full KPM spectrum on a
3D tetrahedral mesh. The wedge method uses its existing irreducible
mesh. GMP splits each periodic grid cell into six tetrahedra along its
shortest body diagonal. The full reciprocal cell is integrated using
the spectrum of the symmetry representative at each vertex. Both DOS
columns use the same Hamiltonians and moments.

KPM reconstructs the integrated DOS at each vertex and samples its
inverse at equal spectral-weight intervals. The energies at the same
quantile are interpolated linearly across each tetrahedron. The
tetrahedron volume and the associated spectral weight determine its
contribution to each energy bin. This accounts for dispersion inside
the tetrahedron and preserves the total number of states.

``energy_window`` sets the output limits. KPM searches the full
spectrum at a resolution based on ``num_moments``. It uses all moments
to locate and verify intervals where the IDOS is nearly constant at
every vertex. The spectral groups on either side are interpolated
independently, with quantiles outside the verified interval and weights
from the original IDOS. Increase ``num_moments`` if Jackson broadening
still covers a narrow gap. Increase ``num_energy_points`` if the gap
is smaller than an output bin. If the gap is known,
``tetrahedron_gap_energy`` can supply a single candidate in eV in place
of the automatic search. It still has to pass the full-moment check.

The former ``tetrahedron_window`` option enables tetrahedron
integration for compatibility. Use ``tetrahedron = true`` in new
inputs. Energy limits for plotting are supplied only through
``energy_window``.

``tetrahedron_quantiles`` controls the number of equal-weight samples
per spectral interval. The default is four per Hamiltonian state,
bounded between 128 and 1024. For a very large Hamiltonian, check
convergence in this parameter when resolving features with small
spectral weight.

With tetrahedron integration, the header of ``kpm_dos.dat`` reports the
number of integrated tetrahedra, the split energies, the verified gap
intervals and the total spectral weight before applying the energy window.

Matching by spectral rank approximates how bands evolve between grid
points. Grid convergence is particularly important at curved band
edges or crossings. Flat bands can retain narrow peaks.

Output
------

The simulation log retains KPM backend/CPU affinity settings, sampling
counts and unfolding endpoint coverage, warnings and cache compatibility
reasons, final band edges/gap and Fermi/carrier results, output paths and
stage wall times. Repeated cache-entry failures are summarized by source
and reason. Optical filter orders are summarized as a range.

Per-k-point progress, optical channel/cache-hit messages, intermediate
cache checkpoints, unfolding representative tables and Fermi refinement
progress are printed only to stdout, on the Hamiltonian provider's root
rank. They bypass the TiberCAD simulation logger. Under SLURM, stdout is
still captured by ``#SBATCH --output``; it is separate from the simulation
``.log`` file. No additional keyword is needed.

Displayed k coordinates are fractional reciprocal-lattice components,
in cell-vector order for an Atomistic structure, with zeros in nonperiodic
directions. The provider prints its setup information during initialization.
Its raw stdout during repeated Hamiltonian assembly is suppressed in
noninteractive runs. While KPM calls its provider, a scoped info filter
suppresses only the exact messages ``Assign Virtual Species`` and
``Printing upg file``. It restores normal logging on exit, including
exceptions; warnings/errors and standalone ETB logging are unaffected.

The DOS file ``kpm_dos.dat`` contains the energy bin midpoint in eV
and the bin-averaged DOS in states/eV. With ``tetrahedron = true``,
column 2 is the Jackson DOS, column 3 is the tetrahedron DOS,
and column 4 is the tetrahedron IDOS at the upper bin edge in states.
With ``tetrahedron = false``, column 2 is the Jackson DOS and the file
has two columns. The quadrature weights sum to one, and the full DOS
is normalized to the number of Hamiltonian states.

Check convergence with respect to the k-grid density and the moment
count. For a disordered system, also vary the number of random vectors
and the number of disorder realizations independently. Small
DOS values near a gap can include weight broadened from the bands by
the Jackson kernel. The IDOS is the energy integral of the broadened
DOS from below the spectrum, even if the reported energy window
starts inside the spectrum.

Spectral function
-----------------

Select ``plot = (spectral_function)`` and add a ``Dispersion`` block
inside ``k-sampling``. The block uses the same named k-path and node
options as the Hamiltonian provider's dispersion. For example ::

  k-sampling
  {
    Dispersion
    {
      k-path = G-X-L-G
      number_of_nodes = 100
    }
  }

By default, :math:`A(\mathbf{k},E)` is the trace of the Jackson-broadened
spectral density at each point in the simulation cell Brillouin zone.
For an atomistic ETB supercell, set ``unfold_to = region_name`` inside
``Dispersion``, or define the reference material in an ``unfold_to``
sub-block as in ETB. KPM builds the reference path, applies ETB's lattice
transformation for strained supercells, and folds the path using the same
reciprocal translations and Brillouin zone test. The options
``write_PC_mesh``, ``write_SC_mesh``, and ``write_k_points`` have the same
purpose as in ETB.

Set ``guess_midgap_energy = E`` (eV) in the KPM module to detect
band-edge candidates from the spectral peaks along the sampled k-path,
with or without unfolding. Detection is disabled when the keyword is
omitted. KPM selects the highest peak below the guess and the lowest peak
above it across all path points. Interior local maxima are filtered by
their contrast above the higher of their two adjacent valleys. The minimum
contrast is ``band_edge_peak_threshold`` times the maximum spectral value
at that k (default ``0.01``, accepted range ``[0, 1)``). This suppresses
small Jackson-tail ripples inside a gap. Lowering the threshold retains
weaker unfolded features but admits more ripples. Flat maxima are represented
by their midpoint. The log reports the threshold used.

The log reports VBE/CBE energies with fractional k-path coordinates and
the peak-to-peak gap as three lines labelled VBE, CBE and Gap. Gap type
is direct, indirect or unresolved. Resolution warnings appear separately.
Two energy-grid steps are used for near-edge comparisons and the warning
that the guess may lie outside a gap. A common sampled k with a vertical
gap within that tolerance of the minimum supports a direct classification.
Adjacent near-edge k samples give an unresolved classification; separated
candidate sets give an indirect classification on the sampled path.
KPM broadening, stochastic noise and unsampled k points affect this estimate.

Set ``optimize_unfolding_nodes = true`` inside ``Dispersion`` to adjust
``number_of_nodes`` to a nearby mesh that reuses supercell Hamiltonians.
The default is ``false``. A tuple specifies nodes per segment. A scalar
is distributed by segment length.

The optimizer accounts for the three-dimensional supercell and strain.
Every selected mesh must sample all folded branch endpoints, including
Gamma and the supercell BZ boundary when crossed. Endpoint coverage takes
priority over K count and K/k. The log reports node counts, distinct K
counts and endpoint coverage for each segment.

For nonmagnetic ETB, reciprocal translations and time reversal allow
common Hamiltonian representatives. KPM adjusts the projection phase
accordingly and retains independent probes and moments for each reference k.
With optimization disabled, grouping follows the ETB dispersion routine.

For each folded supercell point, KPM builds and rescales one Hamiltonian
and expands the probes for all its reference k-points together. Each
reference k-point retains its own probes and projected moments. The
phase uses the actual atom positions and the normalization is the
number of unfolding translations, as in ETB. KPM requires an unpassivated supercell with a common ordered
spin-orbital basis, so that orbital indices can be matched by their
offset within each atom.

``kpm_A(k,E).dat`` contains one scan per k-point, separated by a blank
line. The first three columns are cumulative k-path distance
(nm\ :sup:`-1`), energy (eV) and spectral density (states/eV).
The last three columns give the Cartesian k components (nm\ :sup:`-1`).
In gnuplot, use ::

  set view map
  splot 'kpm_A(k,E).dat' using 1:2:3 with pm3d

Parallel execution
------------------

Set ``OMP_NUM_THREADS`` before launching TiberCAD to control CPU
parallelism. The CSR export follows the Hamiltonian provider's MPI
communicator. With multiple ranks, DOS and spectral/unfolding moments are
partitioned over reference-k projectors and complete independent probe cycles.
Every rank uses the same energy scaling. A missed spectral outlier triggers a
collective retry with enclosing Gershgorin bounds, preserving the original probe
streams. No eigenstate solve is introduced. H and recurrence workspaces are
replicated; MPI does not combine RAM/VRAM to hold a larger single H. Rank 0
also retains one raw CSR for a collective retry until the current K completes.
LDOS and
optical moments currently remain on the provider root rank.

For CPU runs use MPI tasks with OpenMP threads per task. For GPU runs prefer
one MPI task per allocated GPU, using the site's normal GPU binding. KPM selects
a visible device per local rank and detects repeated host/GPU identities; ranks
sharing the same GPU assist assembly but do not duplicate moment work. All MPI
calls stay on the main thread. Output files and cache writes stay on rank 0.
Timing details describe rank 0; the MPI summary includes numeric/wait time,
communication time, active workers and common-bound retries.

Within each active process the CPU Chebyshev expansion runs independent
sparse matrix-vector products across probes or applies CSR to blocks of up to
eight probes (up to sixteen for large matrices with enough probes).
The ``cpu_parallel`` option controls this choice. Recurrence pages are first-touched
by their row workers for NUMA locality. Contiguous tiles are balanced by stored
and implied Hermitian entries, with boundaries independent of thread count;
complex SIMD products use explicit
double-precision real/imaginary arithmetic. For triangular CSR
the block path indexes the implied conjugate entries without copying the
matrix values. If the extra workspace cannot be allocated, KPM uses the
independent matrix-vector products. Both paths use the same random vector
sequence. Floating-point results may differ in the last digits because
the block path groups the row sums differently.

Unfolding caches the fixed sublattice/orbital map and actual relaxed atom
positions during a solve. Reference-k projectors are processed in batches
limited to 64 projectors, 32 MiB of phase coefficients and 16 MiB of transient
moments (at least one projector). H(K), its normalization and GPU operator
are reused between batches. Each projector retains its own original seed,
phase, moment table and energy scale; probes are not shared between k points.
The unavoidable final moment tables are still retained for output/cache.

For irregular large CSR matrices, CUDA can schedule rows by descending length
inside windows of 256 rows, inspired by SELL-C-sigma [KPMSELL]_. This changes scheduling
only: vectors, column indices, atom/orbital labels and phases stay in their
original order. There is no SELL padding. Bounded kernel timing compares
ordinary/cooperative CSR and locally sorted variants, retaining a baseline
unless another candidate is measurably faster. The log reports actual use.
This is not a full RACE temporal-blocking implementation [KPMRACE]_. Such blocking needs
graph dependency handling across Chebyshev orders. Reduced-precision Tensor
Core products are not used; FP64 tensor microkernels require separate tuning
for irregular complex ETB blocks.

The CUDA backend uploads the rescaled matrix for each k-point and keeps
recurrences and reductions on the GPU. For small matrices (at most 1024
rows and 65536 stored off-diagonal/BSR values), it can run a complete probe
recurrence inside one CUDA block with
both vectors in shared memory. Selection also checks shared-memory limits,
probe occupancy, shared-memory space for at least two blocks per SM,
temporary-memory budget and display-GPU timeouts. Tiny
matrices avoid the occupancy restriction. This removes the per-order
kernel launches; it does not change the polynomial order or probe count.
Other matrices use the streamed path, with up to 32 interleaved probe lanes
subject to available memory.

Within each LDOS k-point, batches reuse the same compacted/scaled CSR,
diagonal, bounds and Hermitian index, and retain the matrix on the GPU.
Only basis probes and output moments change; no probes are shared between
different estimators. The prepared state is released at the end of that
k-point, including exceptions. A batch that exposes an insufficient Lanczos
interval retries with the enclosing Gershgorin scale and reuploads H.

KPM starts a new provider sweep at every solve. The ETB adapter initializes
its structure/database once per sweep and updates k before each full matrix
assembly; it reuses fixed potentials/strain and does not repeat UPG,
potential-file output or library initialization for each k. Other
providers retain their ordinary reinit/assembly unless they implement this
optional fast path. CSR patterns are exported afresh at every k because
Bloch cancellations can change the stored nonzeros. Consecutive requests
for exactly the same K reuse the provider's resident H without retaining
another matrix copy; optical-operator assembly invalidates that reuse.

Scalar CUDA matrix/work buffers and timing events are reused across
k-points. GPU batch budgeting credits existing scratch allocations so the
probe width does not shrink simply because previous buffers occupy VRAM.
Optical calls reuse their cuBLAS context and H across polarization/occupation
channels at one K; filter source additions are fused into SpMV. Optical and
carrier history caches use a bounded prefix (up to one third of available
VRAM), with a disk-backed host fallback. Carrier Lanczos still performs both
reorthogonalization passes. Optical H2D tiles use two device buffers and a
separate upload stream with ready/free events. Pinned staging, when feasible,
uses at most one quarter of optics.workspace_mb, capped at 128 MiB total.
Moments accumulate in a complete device table if it fits a 64 MiB budget;
otherwise GPU slabs are downloaded once per right-hand tile and probe,
instead of synchronizing after every small contraction.
No recurrence history is retained across solves. All CUDA workspace and
contexts are released at solve completion, including failure paths.

The GPU host prepares chunk-start seeds using an exact tabulated
128-step xorshift transform, avoiding duplicate per-orbital random generation
on the CPU. The random streams, independent projections and spectral bounds
are unchanged. Moment values may differ in the last digits due to floating-point
summation order. Hamiltonian assembly, DOS reconstruction and tetrahedron
integration run on the CPU.

DOS evaluates only the integrated Jackson series and spectral output only
the density series. When all DOS samples have exactly identical scaling,
weighted moments are combined before a single reconstruction. Individual
samples remain available for tetrahedron processing; moments from different
energy scalings are never combined.

One profiling summary is written per solve, not per k-point. It reports:

* Actual collective Hamiltonian assembly/export wall time and counts of
  full provider initialization versus structure-reusing k updates.
* Prepared-operator reuse counts on CPU and GPU; actual CSR/BSR selection,
  BSR fallback counts, packed-entry ratio and tiled-batch counts.
* CPU CSR/projection preparation, spectral bounds and scalar recurrence
  (the latter includes its probe initialization and workspace).
* CUDA device initialization/kernel-image check, expansion wall time, setup,
  CPU probe-seed generation, submit/wait/postprocessing remainder and
  end-of-solve workspace release.
* CUDA stream intervals for H2D uploads, kernels (including device-to-device
  work and cuBLAS) and D2H downloads, measured with CUDA events.
* Optical/carrier core wall time and CPU paths, reconstruction/output and
  cache open/record read/write/checkpoint time.
* Scalar dimensions, input CSR nonzero counts, actual probe counts, moment
  orders, selected GPU paths,
  explicit scalar kernel launches and numeric-core buffer allocation counts.

Stream times are **included in** the respective GPU tasks/bounds. Intervals
on different GPUs or upload/compute streams can overlap. Task times are sums
across devices and can exceed expansion wall time; do not add them to wall
time or to each other's parent categories. Prefetched assembly is included
in the enclosing moment wait and in assembly time; the summary's residual
time corrects for this double counting. Actual compute/assembly overlap is
reported separately. They can include host-submission
gaps and GPU contention, rather than representing exclusive hardware-active
time. Optical core totals also contain their CPU/GPU subphases. Cache and
reconstruction timers are root wall time; they are not sums of OpenMP
worker CPU time. Events are recycled and their count is bounded; event
collection waits at completion or bounded checkpoints, not every recurrence
step. Existing high-level output timers include file writing/bookkeeping.
The high-level assembly/export field is now measured directly, rather than
estimated as the remainder of the solve time. The high-level other field
contains remaining cache/preparation/bookkeeping work. CUDA initialization
precedes that scalar sampling/solve interval and is reported separately.
The profiling summary spans all requested outputs, including optics.

DOS reconstruction and spectral quantiles run across k-points.
Tetrahedron integration runs across tetrahedra, evaluating the
cumulative contribution only over the energy bins where it varies.
Floating-point reduction in post-processing can change the last
digits with thread count. The log reports separate wall times for
mesh generation, Hamiltonian assembly and export, moments, DOS
reconstruction, and optional tetrahedron post-processing. It also reports
the worker limits. A CPU run also creates one diagnostic OpenMP team
and reports its actual thread count and, on Linux, the union of worker
CPU affinity masks. This is CPU access, not measured utilization; individual
kernels may use fewer workers. The primary thread's ``omp_get_num_procs()``
can report one CPU under thread pinning even when the team spans many CPUs;
it must not be interpreted as the entire job's allocation. A team with
more threads than CPUs in its combined affinity produces a warning.

For SLURM, the native TiberCAD executable prepares threading defaults
before ``MPI_Init``. If ``OMP_NUM_THREADS`` is unset/empty and the job has a
valid ``SLURM_CPUS_PER_TASK``, it uses that per-task count. Otherwise explicit
OpenMP settings are retained; outside SLURM the existing defaults apply.
For a single MPI rank using multiple threads, unset Intel MPI/Open MPI
pinning policies default to unbound. Unset OpenMP binding defaults to false
only when no explicit places/affinity settings are present. No CPU affinity
mask is enlarged, and SLURM's allocation/cgroup restrictions remain in force.
Multi-rank MPI binding remains under user/site control.

For example, a CPU submit file can use the native binary directly ::

  #!/bin/bash
  #SBATCH --partition=idra
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --cpus-per-task=20
  #SBATCH --output=../log/out.%j
  #SBATCH --error=../log/err.%j

  export TIBERCADROOT=/home/alphan/TiberCAD/tibercad
  srun --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=cores \
    "$TIBERCADROOT/x86_64-linux/bin/tibercad" GaAs.tib

Adapt the partition, root and architecture to the installation. Keep
``backend = cpu`` in the KPM block. This path avoids the extra ``mpiexec``
started by ``bin/tibercad``; that launcher retains its existing defaults.
Direct MPI launch requires the site's matching SLURM PMI/PMIx integration.
The per-task CPU count and binding flags belong to SLURM, rather than a KPM
input option. ``OMP_DISPLAY_AFFINITY=TRUE`` can show per-thread binding on
supporting runtimes; ``srun --cpu-bind=verbose,cores`` shows the task mask.

A libMesh build without its own threading backend receives one scheduler
thread; the module OpenMP thread limit is restored after libMesh startup.
This avoids the misleading libMesh threading warning while allowing KPM
OpenMP kernels to use the allocated CPUs. Updating this startup behavior
requires a normal top-level build of the core and executable; rebuilding
only ``modules/kpm`` does not update it.

The Chebyshev product identities and stochastic trace follow
[KPMWeisse]_. The block sparse multiplication follows the data reuse
strategy in [KPMKreutzer]_. GPU implementations and their memory access
costs are discussed in [KPMZhang]_. Spectrum-adaptive Lanczos [KPMChen]_
and Jacobi kernels [KPMRaikov]_ change spectral approximation choices.
The implementation here retains the Chebyshev basis and Jackson kernel.
Colored trace probes follow the grouped-probing idea in [KPMWang]_.

.. [KPMWang] Z. Wang, G.-W. Chern, C. D. Batista and K. Barros,
   *Gradient-based stochastic estimation of the density matrix*,
   J. Chem. Phys. 148, 094107 (2018).
   https://doi.org/10.1063/1.5017741

.. [KPMWang] Y. Wang et al., Computational Materials Science **187**, 110100 (2021).
   https://doi.org/10.1016/j.commatsci.2020.110100

.. [KPMWeisse] A. Weiße, G. Wellein, A. Alvermann and H. Fehske,
   *The kernel polynomial method*, Rev. Mod. Phys. 78, 275–306 (2006).
   https://doi.org/10.1103/RevModPhys.78.275


.. [KPMSLQ] S. Ubaru, J. Chen and Y. Saad, *Fast Estimation of tr(f(A)) via
   Stochastic Lanczos Quadrature*, SIAM J. Matrix Anal. Appl. 38, 1075--1099
   (2017). https://doi.org/10.1137/16M1104974

.. [KPMYuan] S. Yuan, H. De Raedt and M. I. Katsnelson,
   *Modeling electronic structure and transport properties of graphene with
   resonant scattering centers*, Phys. Rev. B 82, 115448 (2010),
   Sec. V and Appendix B. https://doi.org/10.1103/PhysRevB.82.115448

.. [KPMZhang] S. Zhang et al., *Kernel Polynomial Method on GPU*,
   Int. J. Parallel Prog. 41, 59–88 (2013).
   https://doi.org/10.1007/s10766-012-0204-y

.. [KPMKreutzer] M. Kreutzer et al., *Performance Engineering of the
   Kernel Polynomial Method on Large-Scale CPU-GPU Systems*.
   https://arxiv.org/abs/1410.5242

.. [KPMSELL] M. Kreutzer et al., *A Unified Sparse Matrix Data Format for
   Efficient General Sparse Matrix-Vector Multiply on Modern Processors with
   Wide SIMD Units*. https://arxiv.org/abs/1307.6209

.. [KPMRACE] C. Alappat et al., *Level-based Blocking for Sparse Matrices:
   Sparse Matrix-Power-Vector Multiplication*. https://arxiv.org/abs/2205.01598

.. [KPMChen] T. Chen, *A spectrum adaptive kernel polynomial method*,
   J. Chem. Phys. 159, 114101 (2023).
   https://doi.org/10.1063/5.0166678

.. [KPMRaikov] I. O. Raikov and Y. M. Beltukov, *The kernel polynomial
   method based on Jacobi polynomials*, Appl. Math. Comput. 490,
   129207 (2025). https://doi.org/10.1016/j.amc.2024.129207
