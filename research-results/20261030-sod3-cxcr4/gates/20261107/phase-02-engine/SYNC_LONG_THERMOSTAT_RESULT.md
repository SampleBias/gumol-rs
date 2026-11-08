# Longer synchronized trajectories and thermostat interaction

**Result: targeted 100-step comparisons pass with explicit limitations.**
Phase 2 remains open.

The [water protocol](SYNC_LONG_WATER_PROTOCOL.md) extends the prior moving,
force-driven water/LJ fixture to 100 steps at 1 and 2 fs. All 1,686 checks in
the [reference result](sync-long-water-reference.json) pass, including saved
coordinates, velocities, forces, box, absolute pressure, intermediate-frame
validity and recorded cell scales. The largest component errors were about
`2.61e-7 Å` in position, `2.10e-8 Å/fs` in velocity and `0.000172 bar` in
pressure. The first reference setup stopped at preprocessing because the
disabled-center-of-mass-removal warning was not permitted by the original
protocol. The [follow-up policy](SYNC_LONG_WATER_WARNING_PROTOCOL.md) records
that warning and permits it only for this short diagnostic; no physical
settings or numerical limits were changed.

The separate [dimer protocol](SYNC_LONG_DIMER_PROTOCOL.md) tests a moving
force-driven C–H constraint against GROMACS LINCS for 100 steps. All 1,482
checks in the [result](sync-long-dimer-reference.json) pass at 1 and 2 fs.
Maximum component errors were about `9.10e-8 Å` in position, `1.71e-11 Å/fs`
in velocity and `0.000061 bar` in pressure. These are 0.1/0.2 ps synthetic
tests, not long-time ensemble or membrane validation.

The original [thermostat comparison](SYNC_THERMOSTAT_PROTOCOL.md) **failed**:
the [uncapped result](sync-thermostat-initial.json) exceeded the declared
limits, with maximum pressure error `0.212 bar` and position error `0.0498 Å`
at 2 fs. Reference preprocessing initially rejected an additional warning
about the Berendsen thermostat; the [warning policy](SYNC_THERMOSTAT_WARNING_PROTOCOL.md)
and original log are preserved. Inspection of [GROMACS 2024.5 source](https://github.com/gromacs/gromacs/blob/v2024.5/src/gromacs/mdlib/coupling.cpp#L1312-L1341)
showed a `[0.8, 1.25]` velocity-scale bound absent from the existing Gumol
thermostat. The initial fixture temperatures were about 0.54 K, where the
uncapped requested scales were approximately 1.45 and 1.79. The reference
binary is pinned; its build source was not authenticated against the tag.

A separate, explicitly selected reference-bounded prototype path was added;
the normal Gumol thermostat remains uncapped. The [same-fixture repeat](sync-thermostat-bounded-reused.json)
passes but is post-hoc. A prospective [second-geometry protocol](SYNC_THERMOSTAT_HELDOUT_PROTOCOL.md)
then compared a no-thermostat [control](sync-thermostat-heldout-control.json)
and the bounded thermostat against GROMACS for 100 steps. The second geometry
was previously used in pressure work, but was held out from thermostat tuning.
All 1,686 checks in the [thermostatted result](sync-thermostat-heldout-reference.json)
pass. Maximum errors were `4.56e-7 Å` in position, `5.55e-8 Å/fs` in velocity,
`6.15e-6 kJ/mol/nm` in force and `0.000416 bar` in absolute pressure. The
thermostat materially changes the reference velocities, and the harness
detects removal of that effect. The initial uncapped failure is not replaced.

Berendsen temperature and pressure coupling produce warnings relevant to
production sampling. These tests check deterministic ordering only; they do
not establish canonical sampling or approve either algorithm for production.
The prototype is separate from the CLI and durable run workflow. Additional
water systems, selected production thermostat and barostat, longer sampling,
membrane physics, actual study systems and independent validation of the
completed application remain open. Reviewer selection remains deferred.
