.. _KPMTheory:

Kernel Polynomial Method
========================

The ``kpm`` module calculates the density of states (DOS) and integrated
density of states (IDOS) of a sparse Hamiltonian. It can also calculate
its momentum-resolved spectral function and atom-resolved local density
of states (LDOS). Total traces use stochastic
Chebyshev moments and Jackson damping. The calculation uses matrix–vector
products and requires no eigenvalues or eigenvectors. See [KPMWeisse]_
for the expansion and the Jackson kernel.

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
   for example ``plot = (dos, ldos)``. DOS and LDOS use the Brillouin-zone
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
   ``--with-cuda=DIR``. The GPU must be visible to the Hamiltonian
   provider's root MPI rank. Use ``CUDA_VISIBLE_DEVICES`` to select the
   device. KPM reports an error if the requested CUDA backend is unavailable.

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
   ``gershgorin`` (default) or ``lanczos``. Lanczos runs a short CPU
   pilot for each Hamiltonian and uses padded Ritz estimates if they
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

``gpu_sparse_format``
   ``csr`` (default) or ``bsr`` with ``backend = gpu``. The BSR path
   groups consecutive ETB rows into orbital blocks using the matrix
   dimension and atom count. If the dimensions do not give an integer
   block size greater than one or the packed blocks would contain more
   than twice as many entries as the full CSR, KPM uses CSR.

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

KPM reports the total k-point count and the index of each point
before requesting its Hamiltonian. The displayed
coordinates are fractional components in the reciprocal-lattice basis.
For an Atomistic structure, they follow the order of the cell vectors,
with zero components in nonperiodic directions.
The provider prints its setup information during initialization.
Output written to the terminal's standard output during repeated
Hamiltonian assembly is suppressed in noninteractive runs. Messages
from the TiberCAD logger still go to the simulation log.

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
communicator. On its root rank the CPU Chebyshev expansion runs independent
sparse matrix-vector products across probes or applies CSR to blocks of up to
eight probes. The ``cpu_parallel`` option controls this choice. For triangular CSR
the block path indexes the implied conjugate entries without copying the
matrix values. If the extra workspace cannot be allocated, KPM uses the
independent matrix-vector products. Both paths use the same random vector
sequence. Floating-point results may differ in the last digits because
the block path groups the row sums differently.

The CUDA backend uploads the rescaled CSR for each k-point and keeps
the Chebyshev recurrence vectors and reductions on the GPU. It processes
up to eight random vectors together and uses the same random phase
sequence and spectral bounds as the CPU backend. Moment values may
differ in the last digits due to floating-point summation order.
Hamiltonian assembly, DOS reconstruction, and tetrahedron integration
run on the CPU.

DOS reconstruction and spectral quantiles run across k-points.
Tetrahedron integration runs across tetrahedra, evaluating the
cumulative contribution only over the energy bins where it varies.
Floating-point reduction in post-processing can change the last
digits with thread count. The log reports separate wall times for
mesh generation, Hamiltonian assembly and export, moments, DOS
reconstruction, and optional tetrahedron post-processing. It also reports
the worker limits and the number of logical CPUs visible to OpenMP.
With Open MPI, use ``mpiexec --report-bindings`` to check rank binding and
``--bind-to none`` to allow a single rank to use the available CPUs.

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


.. [KPMZhang] S. Zhang et al., *Kernel Polynomial Method on GPU*,
   Int. J. Parallel Prog. 41, 59–88 (2013).
   https://doi.org/10.1007/s10766-012-0204-y

.. [KPMKreutzer] M. Kreutzer et al., *Performance Engineering of the
   Kernel Polynomial Method on Large-Scale CPU-GPU Systems*.
   https://arxiv.org/abs/1410.5242

.. [KPMChen] T. Chen, *A spectrum adaptive kernel polynomial method*,
   J. Chem. Phys. 159, 114101 (2023).
   https://doi.org/10.1063/5.0166678

.. [KPMRaikov] I. O. Raikov and Y. M. Beltukov, *The kernel polynomial
   method based on Jacobi polynomials*, Appl. Math. Comput. 490,
   129207 (2025). https://doi.org/10.1016/j.amc.2024.129207
