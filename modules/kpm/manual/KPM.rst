.. _KPMTheory:

Kernel Polynomial Method
========================

The ``kpm`` module calculates the density of states (DOS) and integrated
density of states (IDOS) of a sparse Hamiltonian. It uses stochastic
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
meshes. It uses the reduced Brillouin-zone mesh and quadrature weights
from TiberCAD's k-space integration utility, and requests a Hamiltonian at
every quadrature point. Run simulations that supply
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
    atomistic_structure = bulk
    energy_window = (-2.0, 4.0)
    k_grid_density = 8
    num_energy_points = 1501
    num_moments = 2048
    num_random_vectors = 8
  }

  Simulation
  {
    solve = (spectrum)
    resultpath = output
  }

Options
-------

``hamiltonian``
   Required name of the Hamiltonian provider simulation.

``atomistic_structure``
   Name of the Atomistic structure used for the k-grid. By default KPM
   uses the structure attached to the Hamiltonian provider. If the
   provider has no attached structure, KPM selects the device's sole
   Atomistic structure. Specify its name when the device has several
   structures and the provider has no attached structure.
   With a continuum provider and no Atomistic structure, KPM uses the
   standard continuum k-space setup and accepts a single grid density.

``energy_window``
   Pair of lower and upper limits of the output grid, in eV, given as
   ``(E_min, E_max)``. By default, the output grid spans the padded
   spectral bounds across all k-points. KPM uses the full Hamiltonian spectrum for its
   Chebyshev rescaling even when the output window is narrow.

``num_energy_points``
   Number of equally spaced energy samples, including both endpoints.
   Default ``1001``. Finer sampling does not increase energy resolution.

``num_moments``
   Number of Chebyshev moments, including order zero. Default ``1024``.
   With ``M`` moments and rescaled half-bandwidth ``a``, the Jackson
   broadening near the center of the spectrum is approximately
   :math:`\pi a/M`. Increase the moment count to resolve narrower features.

``num_random_vectors``
   Number of random-phase vectors for the stochastic trace per k-point.
   Default ``8``. Increase it to reduce trace sampling error.

``seed``
   Random seed, a positive integer.
   Default ``12345``.

``k_grid_density``
   Positive integer controlling the refinement of the reduced k-space
   mesh. The default is 4. KPM passes this value to TiberCAD's
   ``number_of_elements`` option. Densities of 1, 2 and 4 select the
   initial mesh and its first and second refinement levels. KPM uses
   trapezoidal quadrature on the mesh vertices, including Gamma. The
   cell symmetry and refinement level determine the number of distinct
   vertices. An isolated structure uses the single point at Gamma.

Output
------

KPM reports the total k-point count once and prints each k-point and
its index before requesting the Hamiltonian there. The displayed
coordinates are fractional components in the reciprocal-lattice basis.
For an Atomistic structure, they follow the order of the cell vectors,
with zero components in nonperiodic directions.
The provider prints its setup information during initialization.
Output written to the terminal's standard output during repeated
Hamiltonian assembly is suppressed in noninteractive runs. Messages
from the TiberCAD logger still go to the simulation log.

The module writes ``kpm_dos.dat`` in its simulation output directory.
The columns are energy in eV, DOS in states/eV and IDOS in states.
They are normalized to the number of states represented by the
Hamiltonian. The quadrature weights are normalized to sum to one, and
all contributions use the same physical energy grid.
The file header reports the range of estimated Jackson widths across
the sampled k-points.

Check convergence with respect to the k-grid density and the moment
count. For a disordered system, also vary the number of random vectors
and the number of disorder realizations independently. Small
DOS values near a gap can include weight broadened from the bands by
the Jackson kernel. The IDOS is the energy integral of the broadened
DOS from below the spectrum, even if the reported energy window
starts inside the spectrum.

.. [KPMWeisse] A. Weiße, G. Wellein, A. Alvermann and H. Fehske,
   *The kernel polynomial method*, Rev. Mod. Phys. 78, 275–306 (2006).
   https://doi.org/10.1103/RevModPhys.78.275
