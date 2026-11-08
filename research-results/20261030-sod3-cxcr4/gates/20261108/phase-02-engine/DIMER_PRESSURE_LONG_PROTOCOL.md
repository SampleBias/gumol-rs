# Independent projection-pressure reconstruction and longer dimer trajectories

Use two newly specified arrangements of two interacting constrained C–H
dimers, each with different three-dimensional bond directions and cell
dimensions. Each dimer initially straddles a different periodic boundary.
The [fixture generator](../../../generate_phase02_dimer_pressure_long.py)
defines the coordinates and velocities; each constrained distance is 0.1 nm.
Masses are 12/1 u, and the only physical force is intermolecular C–C
Lennard-Jones with sigma 0.3 nm, epsilon 0.4 kJ/mol and cutoff 0.8 nm.

For each fixture, compare the existing synchronized experimental sequence
with fresh pinned double-precision GROMACS 2024.5 trajectories of 1,000 steps
at 1 and 2 fs. Use the diagnostic semi-isotropic Berendsen settings 110/90 bar,
0.003 bar^-1 and 1.3 ps, with no thermostat, COM removal or dispersion
correction. Save reference coordinates, velocities, force, box and pressure
every ten steps including steps zero and 1,000. Compare Gumol and GROMACS at
the 101 matching timestamps, using nearest periodic images for positions and
limits of `1e-6 nm` for positions and box, `1e-4 nm/ps` for velocities,
`1e-5 kJ/mol/nm` for forces and `0.005 bar` per absolute-pressure component.
Validate finite states, reference input and processed settings, cell scales,
constraint path, executable and source pins, and nonzero motion, forces and
constraint impulses. Detect both molecules' respective boundary crossings in
both engines with fractional-coordinate cadence and ambiguity checks.

Independently reconstruct the candidate constraint contribution at each saved
GROMACS state using a separate NumPy calculation. Analytically evaluate the
C–C Lennard-Jones force and physical virial; from reference positions,
velocities, masses and that force, form the next unscaled velocity-Verlet
trial drift. For each independent dimer, solve the scalar mass-weighted bond
projection along its current minimum-image bond direction and compute its
position-impulse virial. Add twice the sum of those virials to the reference
kinetic and analytic physical virials, divide by the saved volume and convert
to pressure. Compare analytic physical forces to GROMACS within
`1e-5 kJ/mol/nm`, predicted absolute pressure to GROMACS within `0.005 bar`,
and the independent impulse virial to Gumol's recorded impulse within
`0.002 kJ/mol` per component. Require the reconstructed pressure contribution
to exceed `1e-4 bar` in at least one component in each case. Also report the
maximum error if the candidate constraint term is omitted; do not require it
to exceed a particular threshold or treat it as an isolated GROMACS pressure
decomposition. Verify reference settings and reject cutoff-boundary or
half-cell image ambiguity. The independent calculation uses the reference
trajectory itself and is not an independent long-time simulation.

Keep every result and failed setup; do not adjust settings or limits after
inspection. A pass does not establish long-time ensemble sampling, membrane
physics, the legacy barostat, the study systems or independent validation of
the completed application. Reviewer selection remains deferred.
