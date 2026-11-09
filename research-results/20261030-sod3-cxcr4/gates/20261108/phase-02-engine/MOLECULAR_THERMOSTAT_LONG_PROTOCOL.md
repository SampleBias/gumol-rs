# Longer molecular-scaling thermostat diagnostic

The refined-reference molecular comparison passed four short synthetic cases;
the earlier failures remain recorded. Extend that specific candidate to
3,000 steps per case, at 1 and 2 fs in both prior cells, with an explicitly
reference-bounded Berendsen thermostat and semi-isotropic molecular pressure
coupling. These are diagnostic settings: 6 K target, 1 ps thermostat time,
1 bar lateral and normal targets, 4.5e-5 bar^-1 compressibility, and 2 ps
pressure coupling time. Use the same five-atom interacting hydrogen branch,
three frozen degrees of freedom, force field, exact constraint targets,
OpenMM integrated constraints and refined ±1e-5 OpenMM energy-derivative
molecular pressure reference as the prior follow-up.

At each saved state form molecular pressure before thermostat rescaling.
Independently calculate temperature from all particle velocities and the
12 remaining degrees of freedom, then apply the specified bounded Berendsen
velocity factor before the reference half-kick. Compare position and cell to
1e-6 nm, velocity to 1e-4 nm/ps, physical force to 1e-5 kJ/mol/nm, diagonal
pressure to 0.005 bar, temperature to 1e-4 K, and every saved constraint
distance to 1e-8 nm. Compare every step; save periodic summary checkpoints.
Verify actual motion, force, cell change and non-identity thermostat scaling.
Reject nonfinite states and frames whose active pair is within 1e-4 nm of
the cutoff, since finite-difference pressure across a cutoff is ambiguous.
All four cases must pass; record settings, hashes and any failures.

This is a small deterministic timing check. Berendsen coupling does not
establish a correct equilibrium NPT distribution. The result does not select
a production thermostat, barostat, timestep, hardware, force field or
membrane model and does not validate long-time ensemble sampling.
