# Post-hoc symmetric reciprocal convergence audit

After the held-out candidate failed its 1e-5 accuracy checks, hold each
identity-orientation held-out cell, coordinates and alpha fixed. Independently
evaluate the candidate's symmetric closed-cube and spherical-mask formula at
`kmax = k0`, `ceil(1.5 k0)`, `2 k0` and `3 k0`, where `k0` is the recorded
candidate index. Reproduce the original candidate at `k0` within 1e-8 kJ/mol
and 1e-7 kJ/mol/nm per force component. Compare all values to the already
recorded converged reciprocal reference using the original energy and force
bounds. Report vector counts and all failures; do not adjust the original
candidate acceptance result. This post-hoc numerical convergence check is not
a new engine implementation or an accuracy guarantee for other systems.
