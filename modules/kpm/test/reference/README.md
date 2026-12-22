# Numerical reference provenance

These are actual output files from one authorized run of gaas.tib with
the existing CPU installation, OMP_NUM_THREADS=1, 2048 moments, 8 probes,
seed 19 and one Gamma point. The parameter set is the default Jancu dataset.
No KPM output was invented or replaced by a pass flag.

Independent checks before accepting this baseline:
* full LAPACK spectrum: 40 states;
* DOS integral: 39.99999999999806;
* atomic LDOS integrals: 19.999999999999073 and 19.999999999999062;
* first-moment difference from LAPACK: 2.5142483455198317e-6 eV;
* 11 spectral-gap CDF checkpoints, maximum normalized difference:
  0.0003274593971107187.

The run reported 0 errors, 7 ETB configuration warnings and a final
"Memory leak detected!" message. The log is retained locally as
../validation.log. These diagnostics are not hidden by this test.

The installed binary predates the conventional final column-header comments
added to Kpm.cpp. Only those comment lines were added to output/reference
DOS and LDOS; all numerical rows were preserved byte for byte.
Rebuild KPM normally before an end-to-end rerun with the standard runner.
No build was performed while preparing this reference.

The source HEAD at generation was:
ff4ee5468312e503ad83edd945c4c15b68141607

Binary/input SHA-256 checksums:
x86_64-linux/bin/tibercad  55f65016f8fd05e0ec70f7e7fb4c8eec86b847374bbb850aab66c8c3c259797c
x86_64-linux/modules/kpm/kpm.so  c334fe52bb48ea3c4d1ef160678a22179fd9142027e7a2c1ea7d3e3dba0efb46
x86_64-linux/modules/kpm/libtckpm_core.so  f661c6707c450a4588b0ae7d05d7ac80937aff3d196275c683a6a3cee34f0910
x86_64-linux/modules/empirical_tb/empirical_tb.so  e2602258dacaa047b50fa8aacd4489aae98259c0dfe515f429e677418f999a36
x86_64-linux/modules/empirical_tb/libuptight.so  7e2f51fdc6da7a50bd186e0cb40c42bd324c73ffde86f3084ad9237379f747cb
materials/GaAs.dat  addda2fc3cc3d62503bb0393d4823c3486bb4ba82d0cc66760c4fae1d5dc8ece
materials/ETB/Jancu/GaAs.etb  d5f7fb2a590d24aa3e7e608d62a1c4ccdd49a395d89a73edcf3d68e6756477dd
modules/kpm/test/gaas.tib  e1711939d65ee13c06096dd574fe2218959c4749abdee6b4746736f959ec2e8f
