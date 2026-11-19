# Constraint-order and Ewald paired timing protocol

Prospective local engineering comparison, 16 November 2026. Compare the
current constraint-order source against the same source with the existing
Ewald real-space batching patch, using the checked POPC and WALP saved states
and `phase2_membrane_pair_benchmark`. The two trees must match in all Rust
source files apart from `gumol-core/src/energy/global/ewald.rs`, whose
optimized bytes must match the previously assessed isolated candidate. Check
the physical input hashes and record both binaries, source, environment and
input hashes before running. No scientific default is changed.

Run serially, one thread and at most 6 GiB address space and 600 seconds per
observation: POPC baseline/candidate/candidate/baseline, then WALP
candidate/baseline/baseline/candidate. Each run takes eight 1 fs steps with
the same pressure trial interval of four, thermostat, constraint history,
final energy sample and settings as the existing paired benchmark. Record
whole-process and loop time, machine load and every result, including failures.
Stop and retain evidence if a child fails or its bound is exceeded.

Require complete constraint history for each observation, two decisions,
one finite final sample, matching trial decisions within each system, and the
existing absolute limits of 0.01 K temperature, 1e-7 nm³ volume and
0.01 kJ/mol plus 1e-5 relative potential energy. Recheck input hashes at end.
Report both individual times and means; do not claim a statistically
significant or sustained speedup. Eight steps, two observations per version,
shared local hardware and no checkpoints cannot establish target-hardware
throughput, memory, output cost, long-run numerical validity or equilibration.
