# Experimental molecular-NPT restart candidate

This work is isolated from the source and binary pinned by the running water
study. The [candidate patch](npt-restart-candidate-v1.patch) is reviewable and
applies cleanly to the current source, but has not been promoted into the main
working tree. It does not establish Phase 2 or membrane equilibration.

The candidate captures a versioned, integrity-checked bundle of orthorhombic
cell, positions, velocities, step and physical time; constrained
velocity-Verlet accelerations and constraint-target identity; CSVR random
state; and molecular-barostat random state, settings and proposal counter.
Restoration verifies the supplied input and bundle identifiers, structure,
settings, phase binding and constraint geometry. A resumed `Simulation` skips
the ordinary setup projection that would alter the saved state. The caller
must independently establish that the input identifiers describe the actual
force field and settings; the checksum is not an authentication mechanism.

In small constrained molecular tests, serialized components and the complete
bundle reproduced the uninterrupted positions, velocities, cells, proposal
schedules and decisions exactly. Splits covered accepted proposals, rejected
proposals and the interval between proposals; geometry was checked throughout.
A separate runner-level test saved, read and resumed through `Simulation`.
All 275 applicable simulation-library tests passed in the isolated copy, with
one ignored. The first broad run failed four tests because the isolated copy
omitted the repository's data fixtures; after copying those existing fixtures,
the complete suite passed. Formatting and workspace Clippy checks passed;
Clippy emitted existing warnings and three non-fatal new pass-by-value warnings
that should be addressed before promotion.

The [full-membrane validation protocol](npt-restart-membrane-validation-v1.json)
starts from the two retained pressure-control inputs, saves after the rejected
fifth proposal, and compares eight resulting states with the original native
control. Both cases passed. Maximum position differences were `7.84e-12 nm`
for POPC and `8.69e-12 nm` for WALP; maximum velocity differences were
`2.86e-10` and `1.88e-10 nm/ps`, respectively. Cell differences were zero and
all eight sampled constraint checks passed for both systems. This comparison
uses related native trajectories, not an independently propagated reference.
The manifest SHA-256 is
`3341fd1d303b79dcc23daff994e077f41748453e84287f9b91fe6a3e5b1ba806`, and all
10 recorded outputs matched their hashes. The generated output retains the
checkpoint files and comparison details.

The first agent-CLI test run in the isolated checkout had one failure because
the checkout omitted `summarize_trajectory.py`; the other 61 tests passed. The
existing script was copied into the isolated checkout and all 62 agent-CLI
tests then passed.

This is an experimental CPU-path capability. Output streams are not part of
the checkpoint and ordinary output setup is not append-safe: use fresh output
destinations for each segment and verify continuity separately. A subsequent
segment requires capturing a new checkpoint and constructing a new resumed
simulation; calling ordinary `Simulation::run` again on the same object invokes
normal setup. Additional force providers, controls, GPU paths, long-duration
restarts and actual POPC/WALP equilibration remain unqualified.
