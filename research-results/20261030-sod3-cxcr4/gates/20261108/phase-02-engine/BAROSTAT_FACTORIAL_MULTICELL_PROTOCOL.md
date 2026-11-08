# Factorial comparison: interacting dimers, boundary crossings and cell volume

Repeat the four-arm [constraint-feedback and scaling-order investigation](BAROSTAT_FACTORIAL_PROTOCOL.md)
with a newly specified assembly of two interacting constrained C–H dimers.
The two dimers initially straddle x and y respectively, and their C atoms
move across those boundaries. The atoms have masses 12/1 u, a constrained
C–H length of 0.1 nm, and C–C Lennard-Jones interaction with sigma 0.3 nm,
epsilon 0.4 kJ/mol and cutoff 0.8 nm. The topology reuses the earlier dimer
topology; the geometry, velocities and orthorhombic cells are new.

Use boxes `(3.2, 3.6, 3.4)` and `(4.0, 3.4, 4.2)` nm. For each `(Lx,Ly,Lz)`,
the four coordinates in nm are C1 `(Lx-0.003,Ly-0.28,0.4 Lz)`, H1
`(0.057,Ly-0.20,0.4 Lz)`, C2 `(0.33,Ly-0.003,0.4 Lz+0.04)` and H2
`(0.25,0.057,0.4 Lz+0.04)`. Their velocities in nm/ps are respectively
`(0.28,0.01,0.015)`, `(0.24,0.04,0.015)`, `(0,0.22,-0.012)` and
`(0.024,0.252,-0.012)`. This holds the minimum-image relative geometry and
velocities fixed between boxes while changing the volume and aspect ratio.

Run all four switches for 40 steps at 1 and 2 fs in each cell, using fresh
double-precision GROMACS 2024.5 reference trajectories at each setting.
Use semi-isotropic Berendsen coupling at 110/90 bar, compressibility
`0.003 bar^-1`, 1.3 ps coupling time and every-step coupling; no thermostat,
COM removal or dispersion correction. Settings are diagnostic, not a
production ensemble. Verify the reference uses modular velocity Verlet and
LINCS, expected preprocessing warnings, all processed settings, input and
binary pins, physical forces and constraint impulses.

At every matching timestamp, compare nearest-periodic-image positions,
velocities, forces and orthorhombic cell lengths for all arms, and the absolute
pressure tensor for the feedback-on/late-scale positive arm. Use the previous
limits: `1e-6 nm` for positions and box, `1e-4 nm/ps` for velocities,
`1e-5 kJ/mol/nm` for forces and `0.005 bar` for absolute pressure. Verify
recorded scaling, finite values and fixture identity. Independently detect
C1's x crossing and C2's y crossing in each engine's sampled fractional
coordinates, rejecting half-box ambiguity or displacement of 0.1 fractional
cell or more per sample. Require both reference and positive-control crossings
to occur on the same saved step. This cannot exclude unsampled excursions.

At the initial state, independently verify that turning on the candidate
impulse changes the pressure tensor by twice the provisional position-impulse
virial divided by volume, to `1e-8 bar` per component. Verify the common
initial virial and the volume-scaled pressure contribution between cells to
`1e-5 kJ/mol` and `1e-5 bar nm^3` respectively. Confirm the early and late
arms use matching initial feedback and scale, and that scaling order changes
first-step coordinates. Report all arms and any failed or interrupted case;
do not alter physical parameters or comparison limits after results. A failed
positive control prevents claiming agreement for the tested sequence.

This is a short deterministic study of two dimers, two box shapes and one
force field. Neither the temperature ensemble, actual membranes, study
models, legacy barostat, nor completed application is validated. Reviewer
selection remains deferred.
