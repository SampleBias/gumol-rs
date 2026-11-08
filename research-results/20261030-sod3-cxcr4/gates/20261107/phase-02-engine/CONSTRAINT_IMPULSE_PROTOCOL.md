# Prospective constraint-impulse diagnostic

Add an opt-in, fixed-cell velocity-Verlet diagnostic which records the actual
position- and velocity-projection impulses from a completed step. Use
mass-weighted coordinate corrections divided by `dt²` for the position term,
and mass-weighted velocity corrections divided by `dt` for the velocity term;
form each virial with the corresponding pre-step or post-projection positions.
Unwrap each connected constraint component through its constraint edges and
reject inconsistent image cycles, half-cell ties and projection impulses that
do not conserve component momentum. This is a candidate step-average diagnostic:
it must not change dynamics, system pressure, thermostat or barostat behavior.

Before examining results, compare against the separate NumPy dense SHAKE/RATTLE
reference in `constraint_step_impulses.py` on (1) a free rotating two-atom
constraint with masses 12 and 1 u, distance 1 Å and relative tangential speed
0.01 Å/fs, and (2) a force-free three-site right-angle geometry with masses
16, 1, 1 u, 1 Å bonds and the same rigid angular speed. Use 1 and 2 fs steps,
a 40 Å cubic cell, and independently translated periodic images. Compare all
positions, velocities, position and velocity terms separately and their sum.
Use absolute limits of `1e-8 Å` for coordinates, `1e-8 Å/fs` for velocities,
and `0.002 kJ/mol` for every virial tensor component. Check unavailable-before-
step behavior, invalidation and force/trajectory equivalence when diagnostics
are enabled. Document failed observations and do not adjust these limits after
seeing results.

The independent reference is an algorithmic diagnostic, not a proven GROMACS
instantaneous-pressure convention. Force-driven systems, thermostat, changing
cell, pressure timestamps, realistic water and production are separate gates.
