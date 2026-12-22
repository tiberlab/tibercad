# Dilute GaSb:N: DOS, nitrogen LDOS and unfolded bands

This follows the original zb_GaSb:N research case: a 4x4x4 primitive-cell
supercell, nitrogen fraction 1/64 on the anion sublattice, alloy seed 9,
continuum strain followed by VFF relaxation, and spin-orbit ETB.

Run tibercad GaSbN.tib in this directory using a built installation.
Then run gnuplot plot.gp to produce dos.png and spectral.png.
The checked-in mesh avoids requiring gmsh; bulk.geo allows regeneration.
Original GaN/GaSb/GaNSb material and ETB files are bundled under materials/,
unchanged from the source case. The empirical_tb provider constructs
Hamiltonians; no eigensolver is run in this example.

Inspect output/kpm_dos.dat (Jackson and tetrahedron columns),
output/kpm_ldos.dat (nitrogen atoms) and output/kpm_A(k,E).dat (unfolded
L-G-X spectrum). The 0.15 eV midpoint partitions VB/CB contributions;
it does not impose a zero-DOS interval or establish the physical gap.

These are modest demonstration settings, not converged spectra. Increase
moments, probes, k-grid and path density separately. Compare the Jackson and
tetrahedron DOS and repeat with different alloy seeds. To approach the
original resolution, start with 10000 moments, 10 probes and (50,50) path nodes.

The first run writes a fresh scalar cache. Input comments explain how to
load it later. Changed Hamiltonians/seeds/incompatible options must not
reuse old moments. LDOS can require additional calculations.

This example is separate from the automatic fast validation. It has not
been run while being recreated. Provenance and parameter hashes are under
reference/; no unverified output spectrum is supplied.
