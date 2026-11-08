# Interacting constrained dimers with boundary crossings

**Result: targeted comparison passed; Phase 2 remains open.** Two separate
constrained C–H dimers interact through a Lennard-Jones force, initially
straddle periodic boundaries, and cross x and y respectively while a
semi-isotropic experimental barostat scales the box. Under the
[predeclared protocol](SYNC_MULTI_CROSSING_PROTOCOL.md), the initial
[five-step-sampled comparison](sync-multi-crossing-initial.json) passed. The
[predeclared every-step follow-up](SYNC_MULTI_CROSSING_EVERYSTEP_PROTOCOL.md)
also passed at 1 fs and 2 fs for 100 steps, using pinned double-precision
GROMACS 2024.5 and Gumol's separate experimental sequence. Both engines
recorded each crossing on step 28 at 1 fs and step 14 at 2 fs.

The [machine-readable record](sync-multi-crossing-reference.json) includes
inputs and binary hashes, reference warnings, all sampled states and checks.
It compares periodic nearest-image coordinates, velocities, forces, box,
absolute pressure and applied scaling; the largest observed component errors
were approximately 3.72e-7 Å for position, 9.44e-12 Å/fs for velocity,
9.19e-8 kJ/mol/nm for force, 3.69e-7 Å for box dimensions and 0.000120 bar
for pressure. The sampling-alias checks pass for this fixture, but do not
exclude an excursion between sampled steps. A separate regression test checks
that altered pressure, missing crossings and ambiguous or non-finite samples
are rejected.

These short cases do not validate production sampling, a membrane, the
intended production thermostat, the existing barostats or actual study
systems. They exercise two simple dimers and one force-field setup; the
experimental sequence is not connected to production.
