# Force-driven SETTLE pressure diagnostic

Prespecified before this diagnostic run: compare the **initial-frame**
pressure tensor of a synthetic three-site SETTLE molecule interacting with a
fourth, unconstrained Lennard-Jones particle. This is a small code check, not
an equilibrated water model, a membrane, or an acceptance criterion for
production. The system has zero charges, no thermostat or barostat, a 3 nm
orthorhombic cell, no dispersion correction, and a 0.1 fs step.

Use the saved full-precision initial positions and velocities; require the
initial radial velocity residual to satisfy the continuous diagnostic's
1e-8 nm²/ps threshold. Independently compute the O–X LJ potential and forces
from sigma 0.30 nm, epsilon 0.40 kJ/mol. The two water hydrogens have zero LJ
epsilon and all intrawater nonbonded interactions are excluded. Compare the
GROMACS initial physical forces against the analytic LJ force to 1e-5
kJ/mol/nm per component, and the LJ energy to 1e-6 kJ/mol. Add the analytic
LJ pair virial to the continuous constraint diagnostic and require every
pressure-tensor component to agree with GROMACS to 2e-5 bar. These values are
investigation triggers for this specific small initial-frame test, not
validated or transferable production tolerances. Record exact setup and
results, including any failure, instead of revising the thresholds afterward.

Passing this test would check one coupled, forced, rigid-water state only.
Final-step pressure timing, a range of orientations and timesteps, a real
water force field, long-range electrostatics, and barostat/cell coupling would
still require validation before engine integration or production use.
