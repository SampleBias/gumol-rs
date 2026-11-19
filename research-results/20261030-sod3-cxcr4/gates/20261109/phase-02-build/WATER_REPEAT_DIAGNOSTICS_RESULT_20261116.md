# Water repeat diagnostics — 16 November 2026

**Outcome: the 2 fs cross-build difference cannot be attributed to the
restart integration from the available evidence.** In the prospectively
specified [same-binary control](WATER_SAME_BINARY_CONTROL_20261116.md), two
independent processes of each executable also failed the frozen position
comparison at 500 steps. The historical pair first reported a component
difference of `1.015e-9 nm`; the current pair first reported `1.178e-9 nm`
against the `1e-9 nm` limit. All four runs completed, and each pair reported
20 pressure proposals with 10 accepted. That total does not prove matching
individual decisions. The original cross-build failure remains recorded.

In a separate [static repeat](WATER_STATIC_REPEAT_20261116.md), both repeats
per binary returned exactly equal decoded initial coordinates, box, forces and
potential energy. In the [first-five-step probe](WATER_FIRST_STEPS_20261116.md),
same-binary differences appeared after the first completed step, with maximum
position differences `3.33e-16 nm` for the historical binary and `2.22e-16 nm`
for the current binary. Both were before the first scheduled pressure
proposal. These observations identify the onset within the resolution of the
probe, not its cause or a physical defect.

At step 500 the maximum position/force differences within each pair were
`8.07e-9 nm` / `6.20e-5 kJ/mol/nm` for the historical binary and
`3.51e-9 nm` / `2.77e-5 kJ/mol/nm` for the current binary. These maxima were
descriptive follow-up to the original first-failure report. Constraint
histories passed for every run. The [`HashSet` bond-order candidate protocol](WATER_CONSTRAINT_ORDER_CANDIDATE_20261116.md)
tests one possible contributor separately; no inference that it is the cause
is made here.

Local ignored manifests and their SHA-256 values are:

| Run directory under `dev_archive/generated/phase2-recovery-20261110/` | Manifest SHA-256 |
| --- | --- |
| `same-binary-water-control-20261116-v1` | `1a327c94db9d963d44f2d9301155e52efd33aab699bde7181f80c61260c2c37c` |
| `static-water-repeat-20261116-v1` | `c2207a7ea272b15fe7d1c9acd91d02d76c610a3c6c611b6b736d19acc4ac2495` |
| `first-steps-water-20261116-v1` | `9e15d118a6c1c7b4ef40053ac369f049694122b7eeea6e324fce3d21926c00d2` |

All results are bounded, single-fixture numerical diagnostics. They do not
establish or disprove the intended ensemble, membrane physics or Phase 2
acceptance. Preserve the local artifacts in durable storage before depending on
their availability elsewhere.
