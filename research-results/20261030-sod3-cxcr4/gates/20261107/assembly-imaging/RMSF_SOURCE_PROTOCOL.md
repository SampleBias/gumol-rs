# GROMACS fitted-RMSF source and runtime investigation

This is a follow-up to the already observed frame-count and precision matrix,
not a prospective test of that matrix. Inspect the official 2024.5 release
source and verify its archive against the published release checksum. Record
its identity separately from that of the pinned conda binary; the release
archive alone does not prove the exact source or compiler flags of that build.

Use the existing synthetic rigid-translation fixture, reconstructing the
topology and clustered coordinates rather than relying on retained temporary
files. Investigate frame counts 1, 2, 3, 5, 10, 20 and 100 with the GRO input.
Capture the coordinates actually returned by the pinned build's fitting
routine and, if possible, the argument to its square-root calculation. Verify
that instrumentation does not change the reported RMSF output. Reproduce the
source's moment accumulation from captured coordinates and compare it with a
stable centered calculation. Preserve finite/non-finite results explicitly;
never encode NaN as a JSON number. Report where reproduced rounding differs
and do not infer exact internals from a merely similar result.

Record the input, source, instrumentation, binary and output hashes, runtime
environment and commands, including failed checks. Keep generated trajectories
and compiled instrumentation outside the repository. These are synthetic
numerical diagnostics, not validation of a study model or molecular dynamics.
