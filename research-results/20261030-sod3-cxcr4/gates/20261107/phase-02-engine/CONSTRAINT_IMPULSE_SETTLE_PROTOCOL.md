# Force-driven three-site impulse regression

Before comparing results, use the previously recorded GROMACS SETTLE/LJ
initial state in `gates/20261105/dispersion/settle-lj-reference.json`, without
altering its coordinates, velocities, charges, masses or O–X Lennard-Jones
parameters. Generate a separate dense NumPy SHAKE/RATTLE reference at 1 and
2 fs, evaluating the analytical Lennard-Jones force at each endpoint. Compare
the Gumol velocity-Verlet diagnostic's positions, velocities, endpoint forces,
position and velocity impulse virials, and their sum, including a periodic
translation of the oxygen atom. Predeclare absolute component limits of
`1e-5 Å`, `1e-6 Å/fs`, `1e-5 kJ/mol/nm` and `0.003 kJ/mol`, respectively.

This reuses a previously studied state, so it is a development regression,
not an independent held-out validation. The dense reference does not establish
the GROMACS pressure time convention. A matched GROMACS pressure/box trace,
thermostat and barostat remain separate requirements.
