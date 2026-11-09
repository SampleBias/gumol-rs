# Coupled-constraint full-step reference investigation

Extend the existing version-1 post-scaling research convention to two new
four-particle topologies: a three-bond chain and a three-bond branch. Use
non-collinear initial geometries, masses `(12, 1, 14, 16)` Da, balanced
nonzero constant forces and nonzero velocities. Set bond targets to the
binary32-rounded initial bond lengths in both branches, explicitly matching
the previously observed Reference-platform target policy rather than changing
the earlier rigid-water failure. Start each molecule across a periodic x
boundary in each of the two existing orthorhombic cells.

Implement the mass-metric position projection as a general dense Newton/KKT
solve with at most 30 iterations and residual below `1e-13` in its internal
units; use a dense constraint-Jacobian solve for velocities. Independently
apply OpenMM Reference position and velocity constraints at tolerance 1e-12.
The branches use the same explicitly proposed full-step pressure ledger,
constant force law and feedback formula, so OpenMM does not independently
validate the physical pressure convention. Use 1 and 2 fs, zero and 0.003
bar^-1 compressibility, both cells and both topologies. Advance 20 matched
steps per case, with an identity first scale and lagged feedback thereafter;
record every step and compare positions, velocities, each stage impulse,
the combined impulse moment, pressure and cell.

Apply the earlier full-step limits of `1e-9 nm` for positions, `1e-7 nm/ps`
for velocities, `1e-6 Da nm/ps` for impulses, `1e-4 bar` for pressure, and
`1e-9 nm` for box lengths. Require bond residuals below `1e-9 nm`, radial
velocity constraints below `1e-9 nm²/ps`, net internal impulse and momentum
balance below `1e-9 Da nm/ps`. Require the cell to change for nonzero
compressibility and remain fixed for zero compressibility. Record individual
stage moment errors without claiming the total-pressure comparison establishes
each stage separately. Check an x/y axis swap for the mass-metric branch at
the final state using `1e-9 nm`, `1e-7 nm/ps` and `1e-4 bar` bounds.

All cases and controls must pass for this diagnostic to pass. Record the
configuration, hashes, OpenMM/NumPy versions, every failure and maximum
observed difference. This is a small, fixed-force, thermostat-free research
comparison; it does not compare an actual Gumol implementation, prove an NPT
ensemble, establish a physical constraint-pressure estimator, or validate
membrane dynamics or study models.
