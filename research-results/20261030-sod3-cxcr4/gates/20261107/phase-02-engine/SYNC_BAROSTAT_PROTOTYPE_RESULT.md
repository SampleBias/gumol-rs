# Experimental synchronized barostat: force-driven reference result

**Result: the prospective synthetic comparison passes. The prototype remains
experimental and Phase 2 is not complete.**

The [protocol](SYNC_BAROSTAT_PROTOTYPE_PROTOCOL.md) predeclared a new moving,
force-driven water/LJ fixture and a three-step comparison with pinned
double-precision GROMACS 2024.5. The Rust-only prototype evaluates kinetic and
physical virial at the saved state, projects the following drift, adds twice
the resulting position-impulse virial at the old cell volume, then scales the
projected coordinates and cell. It completes the next velocity half-step and
projection before recording the next state. This is a candidate time convention,
not a demonstrated general pressure law.

All 432 checks in the final [machine record](sync-barostat-reference.json)
pass across four matched timestamps at 1 and 2 fs. The largest component
discrepancies are `2.87e-9 Å` in position, `1.96e-8 Å/fs` in velocity,
`2.14e-9 kJ/mol/nm` in force, `5.55e-9 Å` in box length and `0.000148 bar`
in absolute pressure. The largest allowed pressure error was `0.005 bar`;
other limits are in the protocol. The fixture has nonzero force and velocity,
cell scaling and constraint impulses. A harness negative control removing the
candidate constraint virial fails the comparison. At the final saved time,
the prototype performs the next projected drift to evaluate the associated
candidate pressure; the extra propagated state is not compared as a frame.

The [first result](sync-barostat-initial.json) and
[intermediate result](sync-barostat-intermediate.json) are retained with exact
changed-source snapshots. The intermediate run added fixture identity and
recorded-scale checks. The final run added non-finite-state and unsupported
external-temperature-override guards; physical settings and comparison
limits were unchanged. The [pre-cell-guard run](sync-barostat-pre-cell-guard.json)
and its exact prototype source were also preserved before adding a guard for
overflowing or degenerate scaled cells. An intermediate compilation error from using an
unstable slice method was fixed before the first comparison. Only the known
Berendsen ensemble warning was allowed in reference preprocessing.

The prototype is not connected to the normal simulation CLI, recovery or
output workflows and does not implement the standard `Integrator` trait. It
requires active constraints and a finite orthorhombic cell. Its setup changes
velocities by an initial half-kick. It rejects external-temperature overrides
and detects changed coordinates, velocities, cell or structural fingerprint
between steps, but does not authenticate force-field identity. A failed step
invalidates the prototype and may leave the system partly advanced; it does
not roll back. The constraint-distance monitor runs after projection and
before scaling; saved coordinates after scaling can temporarily depart from
the target distances, as in the tested reference output phase.

This comparison covers one small synthetic fixture, one constraint topology,
one force model and three steps without a thermostat. The earlier failed
matched-time comparison for the existing barostats is not superseded. Long
trajectories, timestep and ensemble behavior, additional forces and
geometries, thermostats, realistic membrane physics, GPU paths and actual
study systems remain open. Berendsen coupling here is diagnostic and is not a
production ensemble decision. Reviewer selection remains deferred and the
completed application still requires independent validation.
