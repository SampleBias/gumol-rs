# Held-out moving water: multi-step scaling-pressure hypothesis

Test the paired scaling-pressure hypothesis on a new three-dimensional moving
water plus LJ particle, using the same SETTLE/LJ topology but a different
configuration, velocities and coupling settings. The deterministic generator
`generate_phase02_heldout_water.py` defines O `(1.10,1.20,1.25)` nm, an O–H1
unit direction `(0.6,0.8,0)` and an in-plane perpendicular direction
`(-0.48,0.36,0.8)`; it constructs H2 from the topology's water geometry.
Set the oxygen velocity to `(0.035,-0.025,0.018)` nm/ps and add rigid rotation
with angular velocity `(0.7,-1.1,0.4) ps⁻¹` to both hydrogens. Place the LJ
particle at `(1.49,1.22,1.28)` nm with velocity `(-0.01,0.02,-0.005)` nm/ps.
Use a 3 nm cube and retain the generated full-precision coordinate file.

Before evaluating this fixture, run pinned GROMACS for three steps at 1 and
2 fs, with pressure coupling off and with semi-isotropic Berendsen coupling
on, lateral/normal targets 120/80 bar, compressibilities `0.004 bar⁻¹`, 1.1 ps
coupling time and every-step coupling. Use no thermostat, center-of-mass
removal or dispersion correction; record positions, velocities, force, box
and all nine pressure components at all four matching timestamps. Only the
known Berendsen ensemble warning may be allowed.

For each completed step, obtain the most recent diagonal scale from the
current and previous pressure-on box lengths and divide the saved on
coordinates and box by that scale to recover the candidate pre-scale
positions and box. Require all three reconstructed water distances within
`1e-7 Å` of their topology targets. Independently project the on-frame
coordinates using the reconstructed directions and calculate twice its
position-impulse virial divided by the on-frame volume. Compare this
predicted pressure difference against the actual on-minus-off pressure tensor
at the same timestamp, with a predeclared absolute limit `0.005 bar` per
component. At each timestep at least one predicted component must exceed
`0.01 bar` in magnitude; verify nonzero initial force and velocity and
nonidentity scaling. Check finite shapes and times. Preserve all observations
and failed checks.

This deliberately challenges the simple first-step paired-difference model
over multiple steps, when the coupled and uncoupled trajectories evolve
apart. Even a pass only tests the stated synthetic pressure-difference
hypothesis; it does not validate a full pressure convention, thermostat,
membrane or production. Failure leaves the candidate unwired.
