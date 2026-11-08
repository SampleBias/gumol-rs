# Post-hoc full-step stage-alignment audit

The original full-step record retains intermediate projected positions and the
first projected velocity but its pass/fail summary checked only final position
and velocity. Recheck every retained drift, projected-drift, affine-scaled and
final position against the original 1e-9 nm bound, and both first-projected
and final velocities against the original 1e-7 nm/ps bound. Report per-stage
impulse-moment differences and the difference of their sum without treating
pressure agreement as proof of stage-level agreement. This is a post-hoc audit;
it does not change the original water bond failure or its tolerance.
