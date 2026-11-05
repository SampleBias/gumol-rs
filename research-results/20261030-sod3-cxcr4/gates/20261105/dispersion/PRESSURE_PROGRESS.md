# Pressure and stress follow-up

Status: the angular tensor correction is implemented and tested. The separate
constraint-virial correction is **not integrated**, so constrained
pressure-coupled production remains blocked.

## Bonded angular stress

The atomic virial previously omitted angles, proper and improper torsions, and
CMAP terms on the grounds that angular potentials do not change under uniform
scaling. Their scalar trace is zero under uniform scaling, but their tensor
components need not be zero under anisotropic strain. This matters for a
semi-isotropic membrane barostat.

`gumol-core/src/sys/compute.rs` now includes these force-derived atomic virial
tensor contributions. Each angle or torsion is unwrapped with the same
minimum-image bond vectors used by its geometry calculation. This affects the
reported stress tensor and pressure-coupled dynamics; it does not alter the
potential energy or particle forces. The rigid-molecule virial path is not
changed.

`tests/angular-virial.rs` checks angle, proper and improper torsion, and CMAP
components against central finite differences under each of nine strains, and
checks invariance under periodic atom-image changes. A five-atom unconstrained
reference with a harmonic angle and periodic torsion was evaluated with native
double-precision GROMACS 2024.5. Its input is `angular.top`, `angular.gro`,
and `angular.mdp`; `angular-reference.json` records their checksums and results.
The independent energy and all nine stress components are used in the
regression test. The test uses an absolute 2e-5 bar stress
tolerance to accommodate the engines' different physical conversion constants.
This is a small static check, not membrane validation.

## Continuous constraint-force prototype

`constraint_virial_prototype.py` independently solves the coupled instantaneous
distance-constraint acceleration equations for small orthorhombic diagnostic
systems, including supplied nonconstraint forces. It reports the constraint
virial and kinetic-plus-constraint pressure tensor. Its dense matrix is limited
to 128 constraints; it is not suitable for a membrane, does not include the
virial of other physical forces in the reported tensor, and is **not connected
to the engine**. It assumes positions and velocities already satisfy the
constraints. `test_constraint_virial_prototype.py` checks a rotating dimer,
a dimer with an external force, duplicate and invalid constraints, and an
independent three-site reference.

For the three-site reference, GROMACS `md-vv` and LINCS integrated a rotating,
isolated molecule with three coupled distance constraints and no external
forces. The initial-time tensor comparison used full-precision coordinates and
velocities, not rounded GRO output. The maximum component differences between
the continuous prototype and GROMACS were 5.27e-7, 4.86e-6 and 4.81e-5 bar
at 0.01, 0.1 and 1 fs, respectively. Details and tensors are in
`water-constraint-prototype.json`; the 0.1 fs input snapshot is retained in
`water-initial-snapshot.json`. These values were measured after constructing
the diagnostic and are not a prospective production acceptance criterion.

A second initial-time comparison used a constrained dimer acted on by a
harmonic bond to a third, unconstrained atom. After adding that bond's ordinary
virial to the prototype's kinetic-plus-constraint tensor, the maximum tensor
difference from GROMACS was 2.48e-7 bar (`forced-dimer-prototype.json`). This
checks one nonzero-force case; it does not cover a force-driven coupled water
or long-range forces.

At the 0.1 fs final step, the exported GROMACS velocities had a maximum
`|r · v|` of about 2.1e-8 nm²/ps, exceeding this prototype's 1e-8 diagnostic
threshold. At the 0.01 fs final step the prototype accepted the velocities,
but its tensor differed from the GROMACS output by approximately 9.1e-5 bar.
This highlights the unresolved velocity time level and finite-step convention;
the initial-time agreement does not justify inserting this continuous solver
into the barostat. Test force-driven coupled groups, SETTLE, periodic crossings,
timestep dependence, and the timing of
thermostat, constraints and barostat before integration. The model is not a
validated water force field or an equilibrated simulation.

To reproduce the three-site reference, use `water-constraints.{top,gro,mdp}`
with GROMACS 2024.5 double precision and extract the full system positions and
velocities with `gmx_d traj -ox/-ov -fp`, plus the nine pressure components
with `gmx_d energy -dp`. The MDP uses 0.01 fs; change only `dt` to 0.0001 and
0.001 ps for the other two comparisons. Feed the initial full-precision state
and zero external forces to the prototype. All trajectories and binary TPRs
are temporary and are not committed.

The forced-dimer input uses `forced-dimer.{top,gro}` with
`water-constraints.mdp`. Its physical bond force and ordinary virial must be
included separately from the constraint contribution, as recorded in
`forced-dimer-prototype.json`.
