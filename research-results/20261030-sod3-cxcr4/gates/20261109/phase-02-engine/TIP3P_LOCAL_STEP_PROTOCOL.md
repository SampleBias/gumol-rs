# Independent local-step TIP3P comparison

The finer-mesh trajectories still failed strict uninterrupted replay limits.
For each of their 500 saved pre-step states at 1 and 2 fs, independently
reset an OpenMM Reference context to that exact Gumol position, velocity and
cell. Recompute XML force, cutoff-corrected molecular pressure, thermostat
factor, constrained drift, centroid scale and finishing half-kick; compare
the resulting next state with Gumol's next saved state, including the final
500th endpoint. This failure-driven diagnostic tests local sequencing across
the sampled trajectory; resetting the reference each step means it does not
replace the failed uninterrupted replay.

Require every local next position within 1e-7 nm, velocity within 1e-5 nm/ps,
cell within 1e-8 nm, temperature within 0.001 K, and all constrained
distances within 1e-4 relative error. At each input state retain the original
`0.01 + 1e-4 |reference|` force-component and
`0.25 + 1e-4 |reference|` pressure-component limits. Record first failures,
maximum errors, cutoff crossings and sensitivity to the couplings. Use the
same direct-Ewald reference, force field, constraint and thermostat settings
as the failed replay, one CPU thread, 2 GiB virtual-address-space and 300
seconds per reference worker. A pass is not evidence of long-time NPT
sampling, membrane behavior or production settings.
