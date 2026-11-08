# Post-hoc full-step impulse reconstruction

Reconstruct the four per-particle impulses from the separately recorded drift,
projected, affine-scaled and final coordinates and velocities, masses, known
balanced physical forces and timestep. Check both branches and both steps of
every recorded dimer and water case. Independently verify the drift and affine
coordinate identities and the two half kicks. Use 1e-9 Da nm/ps per impulse
component and 1e-12 nm per coordinate component. Preserve the original water
constraint failure and its tolerances.

This is an algebraic completeness check of the specified ledger, not a new
reference engine or validation of the pressure convention.
