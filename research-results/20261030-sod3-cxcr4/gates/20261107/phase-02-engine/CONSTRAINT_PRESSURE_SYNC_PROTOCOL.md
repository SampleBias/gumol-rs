# Prospective synchronized SETTLE pressure investigation

Use the previously studied four-particle SETTLE/Lennard-Jones initial state
and pinned double-precision GROMACS 2024.5 inputs. This is a development
regression on a reused fixture, not a held-out or production validation.
Run one fixed-cell velocity-Verlet step at 0.1, 1 and 2 fs, with no thermostat
or barostat. Require GROMACS to report SETTLE and save both endpoints with
positions, velocities, physical forces and all nine pressure components.

For Gumol, obtain the two endpoint stresses and the opt-in step-average
constraint impulse virial. Compare the arithmetic mean of the two Gumol
uncorrected endpoint stresses plus the step-average constraint virial divided
by the fixed volume with the arithmetic mean of the two GROMACS pressure
tensors. This is a candidate comparison of step averages, not an assertion
that the instantaneous pressures or barostat evaluation time levels match.

Before running, set investigation limits: `1e-5 Å` for every matched position,
`1e-6 Å/fs` for velocity, `1e-5 kJ/mol/nm` for physical force, and `0.005 bar`
for each averaged pressure component. The pressure threshold is a project
investigation trigger, not an approved production or membrane-physics limit.
It follows earlier exploratory results on this same system and is therefore
not an unbiased held-out threshold. Record all values, warnings, exact pins and
failures; do not alter the thresholds after observing results. Check times and
labels and require the expected two endpoints. This test cannot validate
pressure coupling, thermostats, variable cells, other systems or production.
