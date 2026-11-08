# Phase 2: charged Amber direct-Ewald reference

Predeclared static test of two isolated particles with equal and opposite unit
charges in four fixed configurations in a 4 nm periodic cube. Amber charge
entries are +18.2223 and -18.2223; GROMACS charges are +1 and -1 elementary
charges. Both particles have mass 12 Da and zero Lennard-Jones interactions.
There are no bonds, exclusions, 1–4 pairs, constraints or dynamics. The
coordinate fixture is fixed in `amber-ewald-fixture.json`.

Use direct three-dimensional Ewald, conducting boundary conditions, 1 nm
real-space cutoff and no dispersion correction. The Gumol Ewald accuracy
setting is `1e-8` in its native API; GROMACS uses `ewald-rtol = 1e-8` and a
fixed 80-by-80-by-80 reciprocal grid. These are code-specific accuracy
controls, not equivalent error guarantees. Run the pinned double-precision
GROMACS CPU build with one thread and verify the returned coordinates, energy
labels and units. Compare all 24 force components and three total-potential
energy changes relative to frame 0. Apply the approved Phase 1 limits:
`0.01 + 0.0001 * abs(reference)` kJ/mol/nm for each force and
`0.01 + 0.00001 * abs(reference)` kJ/mol for each energy change.

As a predeclared negative control, evaluate frame 0 with Amber charges +0.5
and -0.5 while retaining the unchanged GROMACS reference. At least one force
component must fail the same force tolerance. Report positive failures and
negative-control insensitivity without changing the fixture or limits.

This test exercises charge conversion and a simple neutral periodic Ewald
configuration only. It does not validate Coulomb exclusion or 1–4 scaling,
PME, force-field models, water, constraints, pressure, GPU, dynamics or
production; it is not independent validation of the finished application.
