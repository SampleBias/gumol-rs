# Controlled constrained scaling: periodic-image invariance

Before comparing changing-cell pressure or impulses, test whether the existing
barostats preserve periodic-image equivalence through their scaling and
constraint projection. Use a force-free carbon–hydrogen dimer in a 40 Å cubic
cell, masses 12 and 1 u, a 1 Å constrained bond, zero velocities and zero
external temperature. Coordinates are `(39.6, 20, 20)` and `(0.4, 20.6, 20)`
Å; the second representation translates only hydrogen by +40 Å in x. These
are identical periodic states and the bond crosses x with both x and y
components.

Exercise the existing isotropic barostat and the opt-in reference-linear
semi-isotropic barostat separately, both with 1 fs timestep, internal target
pressure 1, compressibility 0.6 and coupling time 10 steps. These deliberately
exaggerated settings are diagnostic, not production parameters. Run three
steps and record the cell, positions, velocities, constrained distances,
pressure and stress for both representations at each completed step. Compare
positions modulo the **current** cell and compare velocity and cell components
directly. The first step is expected to leave the cell unchanged; subsequent
steps exercise non-identity scaling. Require position and velocity differences
at most `1e-10 Å` and `1e-10 Å/fs`, and cell differences at most `1e-12 Å`.
Require pressure and each stress component to agree within `1e-12` internal
units between the equivalent representations.
Require each constrained distance to satisfy the approved `1e-4` relative
bound and all values to be finite. Record failures, exact versions and source
hashes. Do not change the fixture or limits after observing a failure.

This is an exact symmetry and geometry investigation, not a GROMACS numerical
reference, a validated pressure time level or a correction to constraint
virial. External temperature and scaling choices make it unsuitable for any
thermodynamic conclusion. A fix must preserve the original failed result and
repeat this check together with a distinct held-out configuration.
