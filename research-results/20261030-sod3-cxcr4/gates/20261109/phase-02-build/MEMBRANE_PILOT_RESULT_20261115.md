# Bounded membrane pilot results — 15 November 2026

**Result: engineering pilots and descriptive assessment completed; membrane
equilibration and Phase 2 remain open.** Following the six passing water
engineering cases, the experimental NPT restart patch was integrated. The
first verification attempt stopped at build time because the user-service
PATH omitted CMake; the failure and logs remain recorded. The CMake-path
retry passed `cargo fmt --check`, the simulation-library suite (276 passed,
one ignored), the input suite, 62 agent-CLI tests, workspace Clippy excluding
GPU, and the release integration tests. Clippy emitted existing warnings.
These checks do not establish GPU execution.

Both local CPU pilots used the [frozen 1 ps protocol](npt-membrane-pilot-v1.json):
1,000 steps at 1 fs, split into two 500-step segments with a checkpoint between
them. They ran sequentially using 303.15 K, 1 bar, pressure proposals every
four steps and structural frames every 100 steps.

| System | Whole-process time | Pressure proposals accepted | Max relative constraint error | Structural frames | Indicative ns/day |
| --- | ---: | ---: | ---: | ---: | ---: |
| POPC | 7,492.61 s | 221 / 250 | 1.00e-10 | 11 | 0.01153 |
| WALP23/POPC | 6,687.59 s | 222 / 250 | 1.00e-10 | 11 | 0.01292 |

The segment audits passed checks for histories, checkpoint identities,
contiguous step and frame boundaries, proposal schedules and recorded
Metropolis decisions. The separate WALP structural diagnostic processed all
11 WALP frames. The assessment verified 38 recorded pilot outputs; its
`equilibration_status` is `not_assessed`. The pilot manifest SHA-256 is
`06a37be4ff3fb64bb97132371de26ce485630efb345b9cf01212187dc9c9ffdf`,
the assessment manifest SHA-256 is
`9f355a29f9a7eebe72dc41af1878c6aa33b02ad3a59589ddf39cfc5a7cfd7b0b`,
and the WALP structural-analysis manifest SHA-256 is
`b28191cae3d4e0637c96147e75648839ce9efeac8f515a3b90e67157205483b6`.
Generated trajectories and manifests are local ignored artifacts, not stored
in Git.

The rates are single short whole-process measurements, including setup and
checkpoint/output overhead. They are not sustained or GPU rates. Linear
arithmetic at the POPC pilot rate gives approximately 4,336 days for one 50 ns
replica, excluding equilibration, retries, queueing, storage and scaling; it
is an illustration of the compute gap, not a prediction of a production run.
The 1 ps pilot and pressure acceptance do not establish stationarity,
equilibration or physical agreement. The next work is to validate and measure
a feasible faster pressure-coupled execution path, then perform independently
seeded equilibration and the prespecified physical benchmarks with an actual
compute and storage budget.
