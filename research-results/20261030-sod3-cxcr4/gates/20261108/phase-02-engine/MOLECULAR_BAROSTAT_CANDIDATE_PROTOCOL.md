# Geometry-preserving molecular barostat candidate

The [static molecular pressure comparison](molecular-pressure-reference.json)
passed for the specified synthetic cases. Add a separate, explicit opt-in
experimental mode to the synchronized barostat. The default atomic-scaling
path and its current pressure convention must stay unchanged. The new mode
is not a production selection or a claim about a correct NPT ensemble.

For each connected topology molecule, reconstruct a consistent whole image
using an orthorhombic minimum-image bond graph; reject invalid masses,
nonfinite positions, disconnected molecules, half-cell ambiguity and
inconsistent periodic cycles. A monatomic molecule is a valid group. At the
saved-state pressure stage, calculate the center-of-mass kinetic tensor. Start
from the engine's physical atomic virial and subtract each particle's
`force ⊗ (whole_position − geometric_centroid)` contribution to form the
molecular virial. Use the diagonal of the resulting pressure tensor for the
existing semi-isotropic deterministic feedback formula. Do not add constraint
impulse virials to this molecular estimator; internal translation-preserving
constraint forces have zero molecular virial. Off-diagonal trace values are
diagnostic only and are not independently validated.

After the usual constrained drift, reconstruct whole molecules again. For
each molecule apply the cell-scale displacement of its geometric centroid to
every whole atom, scale the cell by the same diagonal factors, retain the
normal subsequent force evaluation and velocity constraint projection, and
optionally run the existing saved-geometry monitor. Fail with an invalidated
step on reconstruction or other numerical errors; the experimental API does
not roll back partial steps. Preserve existing pressure feedback settings,
source snapshots and input pins.

Require unit tests for molecular translation, periodic crossings, a monatomic
group, cycle inconsistency/ambiguous or disconnected images, and default
atomic behavior. Independently compare actual Gumol trajectories to a
reference sequence using OpenMM Reference forces, projections and anisotropic
barostat molecular-pressure calculation, with NumPy centroid scaling. Use
the synthetic interacting hydrogen-branch system in two cells at 1 and 2 fs,
1,000 steps each, compare every step, and preserve sampled checkpoints.
Use 1e-6 nm position/cell, 1e-4 nm/ps velocity, 1e-5 kJ/mol/nm force and
0.005 bar per diagonal pressure limit; require postscale bond errors below
1e-8 nm, nonzero motion/force/cell scaling and actual periodic crossing.
Reference and candidate use the same explicitly specified feedback law;
OpenMM does not independently validate that deterministic coupling method.

Record all failures and exact reference settings. Passing only supports a
small fixed-force-field CPU diagnostic, not the legacy barostat, thermostat,
long-time NPT ensemble, PME, GPU, force-field import, POPC, WALP23 or the
study configuration.
