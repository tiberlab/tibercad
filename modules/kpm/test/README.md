# GaAs KPM regression test

This follows the existing module-test convention:
gaas.tib + bulk.msh + reference/ + test.conf.
There is no Python validator, custom commandline or separate test driver.

From the configured testsuite directory, select ../modules/kpm/test using
the normal run_tests -t option. The top-level run_tests target adds this
path to its existing all selection, without changing the runner.

The unstrained GaAs primitive cell uses the installation's default Jancu
parameters, spin-orbit coupling and a one-point Gamma-centered GMP grid.
It calculates an independent full LAPACK spectrum and KPM DOS/LDOS.
test.conf compares named numerical output columns using TestSuite.pm.

The reference files are real numerical outputs checked against the
independent LAPACK spectrum and state-count identities. Settings, measured
checks, binary checksums and runtime diagnostics are documented under
reference/README.md. Do not refresh reference files to hide a regression.
Only standard .tib execution and reference comparison happen at test time.

The newly added conventional output-header comments require the usual KPM
rebuild before rerunning this test; no numerical kernel was changed.
