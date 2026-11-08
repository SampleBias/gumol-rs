# Synchronized barostat: 100-step force-driven constrained dimer

Test the existing experimental synchronized sequence with a non-water
constraint topology. Use a 12 u C atom at `(1.20,1.18,1.22)` nm bonded to a
1 u H at `(1.26,1.26,1.22)` nm with a 0.1 nm rigid distance. Give C velocity
`(0.023,-0.015,0.011)` nm/ps and H that velocity plus the rigid rotational
velocity from angular velocity `(1.2,-0.7,0.8) ps⁻¹`. Add a 12 u LJ particle
at `(1.55,1.26,1.27)` nm with velocity `(-0.012,0.009,0.015)` nm/ps. The
sole physical pair interaction is C–X Lennard-Jones, sigma 0.3 nm and epsilon
0.4 kJ/mol, with a 0.8 nm cutoff. Generate the precise fixture from
`generate_phase02_sync_dimer.py` and retain the exact topology and coordinates.

Use a 3 nm cubic cell, 1 and 2 fs timesteps, 100 steps, and the synchronized
prototype with 110/90 bar semi-isotropic targets, `0.003 bar⁻¹`
compressibilities and 1.3 ps coupling time. Compare against pinned
double-precision GROMACS 2024.5, modular `md-vv`, explicit distance constraint
solved by LINCS. Use no thermostat, center-of-mass removal or dispersion
correction. Permit exactly the known Berendsen ensemble and disabled
center-of-mass-removal preprocessing warnings for this short diagnostic.

At every tenth step, including steps 0 and 100, require each saved box length
and position to agree within `1e-5 Å`, each velocity within `1e-6 Å/fs`, each
force component within `1e-5 kJ/mol/nm`, and each absolute pressure component
within `0.005 bar`. Record all observations, failures, inputs, source and
executable hashes. Verify reference solver, data shapes, times, atom ordering,
nonzero motion and physical force, nontrivial scale and constraint impulses.
Reject other warnings and malformed data. Do not change numerical limits after
observing results.

The water and dimer checks are short synthetic engine-development tests, not
validation of production pressure coupling, a thermostat, a membrane, the
study models, or the completed application.
