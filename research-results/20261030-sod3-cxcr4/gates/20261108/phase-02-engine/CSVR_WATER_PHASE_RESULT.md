# Conditional stochastic thermostat timing on constrained water

**Result: the targeted one-step timing checks passed; Phase 2 remains open.**
The [prospective protocol](CSVR_WATER_PHASE_PROTOCOL.md) used a moving,
force-driven three-site SETTLE water and an external LJ probe against pinned
double-precision GROMACS. At both 1 fs and 2 fs, it compared a thermostat-off
control and eight CSVR/v-rescale seed-labelled reference steps.

The engines use different stochastic streams. For each thermostatted step,
the harness inferred one positive velocity scale from the reference probe's
post-step x coordinate and box scale. It then supplied that scale to Gumol's
existing experimental sequence using a diagnostic uncapped Berendsen call.
The fitted x coordinate was excluded from success checks. This conditions the
comparison on reference data; it is not an independent CSVR trajectory or
proof of canonical sampling.

All 775 checks per timestep passed in the [final record](csvr-water-phase-reference.json).
Across all tested steps, the largest held-out component errors were about
`2.55e-11 nm` in position, `2.22e-7 nm/ps` in velocity, `2.21e-11 kJ/mol/nm`
in force, `4.18e-12 nm` in box length and `2.41e-6 bar` in pressure. The
inferred scales materially changed pressure and final forces, satisfying the
predeclared sensitivity controls. The reference reported the expected
Berendsen-barostat warning; COM removal was disabled even though this fixture
produced no separate COM warning. These are diagnostic settings, not a
production ensemble.

The first two reference setups stopped on incorrect warning-count assumptions;
their logs, records and validators are retained in the [setup note](CSVR_WATER_PHASE_SETUP.md).
The [first passing record](csvr-water-phase-first-pass.json) and its
[validator](csvr-water-phase-first-pass-validator.py.txt) are also retained.
After that pass, the validator was strengthened to check the exact processed
reference settings, the scale echoed by Gumol and that pressure and force
sensitivity occur in the same case. The final repeat passed without changing
physical settings or numerical limits. Raw reference trajectories and logs
remain only in the recorded temporary directories and may be cleaned up.

This constrained-water timing result supports the tested conditional stage
ordering. It does not resolve the earlier failed 2 fs dimer ensemble check,
prove the later seed follow-up establishes equivalence, validate the existing
legacy barostats, or establish long-time pressure-coupled sampling, membrane
physics, WALP23, study-system behavior or independent validation of the
completed application. Reviewer selection remains deferred.
