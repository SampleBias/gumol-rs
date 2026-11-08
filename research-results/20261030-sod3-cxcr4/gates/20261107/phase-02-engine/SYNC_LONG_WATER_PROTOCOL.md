# Synchronized barostat: 100-step moving-water investigation

Extend the previously compared moving water/Lennard-Jones fixture to 100 steps
at 1 and 2 fs using the same pinned GROMACS 2024.5 binary, semi-isotropic
Berendsen targets 110/90 bar, compressibility `0.003 bar⁻¹`, 1.3 ps coupling
time, topology, continuation convention and CPU settings. Use no thermostat,
center-of-mass removal or dispersion correction. This deliberately reuses the
short-run fixture, and the pressure-coupling settings are diagnostic rather
than a production ensemble.

Compare saved state and absolute pressure at exactly steps 0, 10, 20, ..., 100.
At every matching timestamp require each box length and position to agree
within `1e-5 Å`, each velocity within `1e-6 Å/fs`, each force component within
`1e-5 kJ/mol/nm`, and each pressure component within `0.005 bar`. Require
finite, correctly shaped data, expected atom ordering and timestamps, nonzero
motion and physical force, actual constraint impulses and nonidentity cell
scaling. Preserve every failure and the full observations; do not change the
limits after looking at outcomes. Verify the reference uses the modular
velocity-Verlet path and SETTLE, and permit only its known Berendsen ensemble
warning. Record fixture, source and executable hashes.

This is a 0.1/0.2 ps deterministic synthetic cross-engine investigation. Even
a pass does not validate long-term ensemble sampling, thermostats, multiple
constraint groups, a membrane, the study models or the finished application.
