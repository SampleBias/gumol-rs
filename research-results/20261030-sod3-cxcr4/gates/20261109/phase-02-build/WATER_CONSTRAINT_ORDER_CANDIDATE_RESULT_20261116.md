# Constraint-order candidate: bounded results — 16 November 2026

**Outcome: bounded candidate checks completed; promoted to the main simulation
crate after the additional membrane pressure comparisons.** An isolated copy of
Git HEAD `08d7ff3` was modified to sort each molecule's collected light-atom
bonds by atom-index pair before building the constraint model. The
[patch](water-constraint-order-candidate-20261116.patch) and
[prospective protocol](WATER_CONSTRAINT_ORDER_CANDIDATE_20261116.md) preserve
the exact candidate and scope. The promoted non-test implementation matches
the checked candidate, apart from an explanatory comment; regression tests
for water and branched constraint ordering accompany it. This is a development
fix, not production or Phase 2 acceptance.

In two separately launched 500-step runs per timestep, the candidate met all
frozen same-binary control limits at both 1 and 2 fs. Positions and forces in
each pair's five saved checkpoints were exactly equal as decoded numbers;
both 1 fs runs reported 11 accepted of 20 trials, and both 2 fs runs reported
10 of 20. Maximum relative constraint errors were `1.0000e-10` and
`8.7495e-11`, respectively. This is two repetitions of one fixture per
timestep, not proof that every pressure decision or unrecorded state matched.
Its same-binary result supports an ordering hypothesis for this fixture; it
does not independently establish the precise mechanism of the earlier
variability or erase the earlier failures.

The separately specified [independent reference screen](WATER_ORDER_CANDIDATE_REFERENCE_20261116.md)
passed all five saved configurations per timestep against OpenMM Reference
direct Ewald, including the CPU PME/reference grid checks. The largest native
force component error was `0.001288 kJ/mol/nm`; the largest native
energy-change error was `0.0001534 kJ/mol`. These are fixed-state water
comparisons with their own relative limits, not pressure or ensemble tests.
The isolated candidate's `cargo test --offline --release -p gumol-sim --lib`
passed **276**, failed **0**, and ignored **1**; the ignored long test was not
run. This suite used the simulation crate's default features.

| Artifact under `dev_archive/generated/phase2-recovery-20261110/` | SHA-256 |
| --- | --- |
| `constraint-order-candidate-20261116-v1/manifest.json` | `6b2cb2e23652e13edf9975ce214aff4b0950d61065e2937569c83edac2abc2d0` |
| `constraint-order-reference-20261116-v1/manifest.json` | `0cdb91c6c26841d59b583141720e14dc3b32271d899ae2d99b7566f709b10cbf` |
| `constraint-order-tests-20261116-v1/test.log` | `28f64bd4d0bb463330d1a788ef73a53cbe5f84b8bbacfbf95f30102d21fbee86` |
| `current-build-water-control-binaries-20261116-v1/order-candidate` | `60d442322f143923d3ad8221998e47f90122acb8984c7d72fc3602c6a95cce10` |

The candidate was built with `cargo build --offline --release -p gumol
--features pme --example phase2_ensemble` in an isolated archive and target
directory using Rust 1.97.0. Raw evidence and binaries above remain ignored
local artifacts and need durable storage.

## Focused construction-order control

The subsequently specified [unit control](WATER_ORDER_UNIT_CONTROL_20261116.md)
used the same [test code](water-order-unit-control-test.rs.txt) in separate
baseline and candidate source copies. The baseline test failed with hydrogen
indices `(2, 1)` where `(1, 2)` was required. In a fresh target directory the
candidate passed the 128 symmetric SETTLE and asymmetric SHAKE constructions.
This confirms that the baseline can construct these water constraints in
varying order and the candidate met the tested ordering rule; it does not
prove that ordering caused every trajectory difference.

An initial candidate test attempt reused the baseline's target directory,
reported `Finished` without recompiling and failed with the same binary/test
location. That attempt is retained rather than counted as candidate evidence;
the candidate test was then built and passed in a fresh target directory.
The local logs under `constraint-order-unit-control-20261116-v1/` have SHA-256
`e5f8e4acb22a5069c52d9f0903f16c59b6fb7aba01ebac850057d134b2a2e509`
for `baseline.log`,
`b7307ca37d15076fd14406d2ff9a5f8ee883f607228ca7e7e65b61204d773087`
for the reused-target `candidate.log`, and
`929dfdf7afe2c0e55900f683848545683a7eade2ab15c40c4ef864e6fb609344`
for `candidate-fresh.log`. Each test source copy also contained the test code;
the frozen candidate binary and its source snapshot used in the trajectory
experiment were not changed.

The original candidate plan called for different constraint topologies and
input-order variations, independently reconstructed pressure and impulses,
and full POPC/WALP trial and restart checks. The follow-ups below cover
specific bounded cases. Sorting can change iterative numerical order; longer
independent ensembles, other restart boundaries and intended GPU/PME paths
remain open, and these checks do not close Phase 2.

A later [branched-system investigation](CONSTRAINT_ORDER_BRANCH_REFERENCE_RESULT_20261116.md)
passed four independent NVE and four pressure numerical comparisons. Its
synchronized 2 fs saved-state geometry still exceeds the existing guard; the
candidate does not resolve that historical pressure-path limitation.

In a further [predeclared unit control](CONSTRAINT_ORDER_BRANCH_UNIT_20261116.md),
the baseline produced the constraint order `(0,2), (0,1), (0,3)` and failed
the canonical-order assertion. The candidate passed all 192 constructions
covering six bond insertion orders and 32 randomized-set repetitions each.
Separate target directories were used and both tests visibly recompiled their
respective source copies. The identical
[test code](branch-order-unit-control-test.rs.txt) has SHA-256
`77a1296c99f8431abc52bc73d0af788bdc8c32a85a30311b3b3f1e0dc3aa7c5c`.
The ignored local `constraint-order-branch-unit-20261116-v1/baseline.log` and
`candidate.log` have SHA-256
`e35a26180ebee27b62199c1cca22972cdb7ccf8c72c1a5821f20d209296a35eb` and
`4ad6338a91f0d969ec9ec6e554798b935aff7937f073a7cbdaa0a6569c4731c8`,
respectively. This is construction-order coverage, not pressure or ensemble
acceptance.

The [bounded full-membrane controls](CONSTRAINT_ORDER_MEMBRANE_PROGRESS_20261116.md)
passed independently checked conditional pressure trials and short trajectory
and rejected-proposal restart comparisons for both POPC and WALP. The
subsequent [full-membrane pressure result](CONSTRAINT_ORDER_MEMBRANE_PRESSURE_RESULT_20261116.md)
passed the bounded two-grid, two-strain reference comparisons. Further
pressure/impulse, restart, sampling and target-hardware gates remain open.

After promotion, the working-tree `gumol-sim/src/md/constraints.rs` had
SHA-256 `a17379eb0cd2e4b7f86c264275392b610eff7489f66bd4ab157a0e0273a7bbe4`.
Its non-test implementation matches the checked isolated candidate apart from
an explanatory comment. Both ordering tests passed, the complete simulation
library suite passed **278** with **one ignored**, the CPU CLI check and
`cargo fmt --check` passed, CPU workspace Clippy passed with warnings, and
`cargo test --offline -p gumol --tests --release` passed. The release run's
GPU-specific suites executed zero tests; this is not GPU execution evidence.
