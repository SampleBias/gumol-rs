# Constraint projection impulse diagnostic: development result

**Status: targeted fixed-cell comparisons passed, 07 Nov 2026.** An opt-in
`VelocityVerlet` diagnostic records the position- and velocity-projection
contributions separately and their candidate step-average virial. It is not
connected to system pressure or either barostat. The calculation unwraps
constraint-connected components, rejects inconsistent image cycles and
half-cell ties, and checks component momentum conservation. It invalidates the
result after a failed step or a change of cell or particle structure. The
structural fingerprint does not verify force-field identity or authenticate
the producer; a caller must supply the missing provenance. Only finite,
unchanged orthorhombic cells are supported.

The [force-free protocol](CONSTRAINT_IMPULSE_PROTOCOL.md),
[force-driven dimer protocol](CONSTRAINT_IMPULSE_FORCE_PROTOCOL.md), and
[force-driven SETTLE protocol](CONSTRAINT_IMPULSE_SETTLE_PROTOCOL.md) fixed
their inputs and limits before their Gumol comparisons. Against the separate
dense NumPy reference at 1 and 2 fs, including translated periodic images:

| Synthetic case | Largest position error | Largest velocity error | Largest virial component error |
| --- | ---: | ---: | ---: |
| Rotating dimer and three-site system | `1.25e-14 Å` | `7.97e-13 Å/fs` | `7.93e-9 kJ/mol` |
| Force-driven dimer | `2.49e-14 Å` | `2.47e-14 Å/fs` | `6.50e-10 kJ/mol` |
| Force-driven SETTLE/LJ regression | `2.41e-11 Å` | `9.98e-13 Å/fs` | `2.83e-7 kJ/mol` |

The force-driven endpoint force differences were at most `4.82e-12` and
`8.61e-13 kJ/mol/nm`, respectively. The SETTLE/LJ state had been used in
earlier development, so this case is a regression, not a held-out comparison.
The tests also compare trajectories with diagnostics enabled and disabled,
check unavailable-before-step and failed-step behavior, and test changed
cells, changed structures, multiple components and invalid image assignments.
An intermediate test build failed because a `Matrix3` test import was missing;
the import was added before the successful run. A deliberately invalid step
also panics inside a test and is caught to verify diagnostic invalidation.

The [machine-readable result](constraint-impulse-validation.json) records
the individual maxima, commands, source and binary hashes and versions.
The independent reference fixtures are retained beside their protocols; the
copies embedded in `gumol-sim/data/constraint_impulses` are checked against
them and included so crate tests do not depend on files outside the crate.
The fixed-cell checks were rerun after the variable-cell repair; the preceding
machine record is preserved as
[`constraint-impulse-validation-pre-cell-repair.json`](constraint-impulse-validation-pre-cell-repair.json).
After adding the synchronized prototype, they were rerun again; the preceding
record is retained as [pre-prototype evidence](constraint-impulse-validation-pre-sync.json).
Each diagnostic step recomputes a structural fingerprint and unwraps the
constraint graph; study-scale overhead has not been measured.

The PME-enabled core, input and simulation library suites passed 280, 51 and
244 tests, with one simulation test ignored. The CPU release integration
suite passed 152 tests. Fourteen Python reference, fixture-integrity and
pressure-harness tests passed; workspace CPU clippy, the pressure-example
clippy check and formatting also passed with existing warnings. These release
tests do not add new GPU-device evidence beyond the earlier Ewald repair tests.

The [subsequent GROMACS investigation](CONSTRAINT_PRESSURE_SYNC_RESULT.md)
compares one candidate step-average pressure convention. Neither that result
nor this diagnostic validates pressure coupling, a thermostat, changing cells,
realistic water, membrane physics or the completed application. Reviewer
selection remains deferred until the independent validation stage.
