# Experimental constrained-thermostat degrees of freedom

The experimental synchronized pressure path previously allowed a thermostat
to use a temperature calculated with all `3N` particle degrees of freedom even
when constraints were active. It now rejects a zero, invalid, or too-large
temperature degree count before the thermostat step, and invalidates its saved
state if the configured degree selection changes. It does not choose a
center-of-mass policy or establish that a smaller count is physically correct.
Unit tests exercise all three experimental thermostat entry points and verify
that rejected steps do not move positions or velocities.

With the same explicitly configured constraint degrees as before, the
[four 3,000-step synthetic comparisons](molecular-thermostat-dof-guard.json)
again passed against the OpenMM-based reference, at 1 and 2 fs in two cells.
Their previously described limits still apply: these are 3–6 ps, 6 K,
deterministic Berendsen diagnostics, not validation of an NPT ensemble.

A separate opt-in setup now projects initial velocities before uniformly
rescaling them to a requested temperature, before the first velocity
half-kick. It validates the degree count and rejects invalid target or
zero-temperature velocities. A force-free constrained-dimer unit test
checks the requested temperature and the velocity constraint. This does not
change the ordinary setup or establish an equilibrium velocity distribution.
The [POPC follow-up protocol](POPC_GPU_PROJECTED_TEMPERATURE_PROTOCOL.md)
describes why this was needed for the bounded GPU engineering run.
The same four original comparisons also passed after the initializer was
added, as recorded in [the follow-up](molecular-thermostat-after-projected-setup.json).
They also passed after the duplicate molecular-virial evaluation was removed,
as recorded in [the efficiency follow-up](molecular-thermostat-virial-efficiency.json).

The first full release CLI suite after adding saved-state degree tracking
failed three variable-cell capture tests: that path assigned constrained
degrees after the experimental integrator had captured its initial state.
The Amber reconstruction path now counts the same hydrogen constraints and
sets those degrees before integrator setup, and checks the count again after
setup. Velocity initialization and integration formulas are unchanged. The
two directly affected experimental Amber capture tests and the complete CPU
release integration suite passed on rerun. GPU-feature tests in that CPU-only
suite ran zero tests; they are not evidence of GPU execution.
