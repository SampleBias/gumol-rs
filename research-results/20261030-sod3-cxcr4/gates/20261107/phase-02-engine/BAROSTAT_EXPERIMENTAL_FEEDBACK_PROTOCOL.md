# Held-out experimental constraint-pressure feedback

The preceding constrained-dimer comparison failed at matched timestamps. A
post-hoc, different-time observation suggested that twice the position
projection virial might explain one GROMACS pressure component. That is a
hypothesis, not a validated pressure rule.

Implement a separate, explicitly experimental Rust-only semi-isotropic mode:
initialize the first reference-linear scale from the initial full-step stress,
then, after position and velocity projection, form a candidate feedback tensor
from completed-step uncorrected stress plus twice the position-projection
virial divided by the current volume. Use that tensor to choose the following
step's reference-linear scale. Require a finite orthorhombic cell, active
constraints and exactly zero initial velocities and physical forces. Reject
invalid diagnostic impulses. Do not change any existing default or expose
this mode as a production CLI setting.

Test the hypothesis on a different force-free, rigid three-site water: masses
16/1/1 u, O–H distances 1 Å and angle 90°, zero velocities, coordinates
`(10,10,10)`, `(11,10,10)` and `(10,11,10)` Å in a 40 Å cube. GROMACS uses
SETTLE and semi-isotropic Berendsen coupling; use lateral and normal target
pressures 150 and 75 bar, compressibility `0.005 bar⁻¹` on both axes, 1.25 ps
coupling time, coupling every step, no thermostat and no center-of-mass
removal. Compare 1 and 2 fs timesteps for three steps at exactly matching
timestamps. These exaggerated settings are diagnostic only.

Before running, require each box-length difference `<= 1e-5 Å`, position
difference `<= 1e-5 Å`, velocity difference `<= 1e-6 Å/fs`, and each component
of the completed candidate feedback tensor versus the corresponding GROMACS
pressure tensor `<= 0.005 bar`. Include time zero in position, velocity and
cell checks; compare feedback tensors at completed steps only. Report all
values, failures, versions and warnings without shifting frames or changing
limits. The candidate was selected from a different observed dimer, so even a
pass is exploratory evidence rather than a generally valid pressure rule.
Thermostats, nonzero initial motion or forces, long trajectories, electrostatics,
many-water systems, membrane physics and study models remain separate gates.
