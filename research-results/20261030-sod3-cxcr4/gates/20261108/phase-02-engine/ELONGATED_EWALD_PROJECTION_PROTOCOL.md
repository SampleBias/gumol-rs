# Elongated-cell Ewald and post-scaling projection investigation

This is an exploratory engineering investigation. Do not modify the default
solver or the supported experimental capture path. Preserve all failures and
keep membrane, completed-application validation and Phase 2 gates open.

## Ewald hypothesis

The existing scalar reciprocal index limit is estimated using the shortest
box dimension. Test a temporary source variant that uses the longest cell
length in that estimate, leaving the splitting parameter, pair exclusions,
1–4 terms, real-space cutoff and reciprocal implementation otherwise unchanged.
Run the identical, pinned 8,273-atom cropped POPC Amber snapshot at nominal
accuracies 1e-5 and 1e-7. Compare baseline and variant energies and forces to
OpenMM CPU direct Ewald on exactly the same Amber inputs, 1 nm cutoff,
periodic exceptions and no dispersion correction. Nominal accuracy settings
do not guarantee identical Ewald parameters or independent input conversion.

For this diagnostic, require the variant at each setting to reduce both the
absolute energy discrepancy and force-component RMS discrepancy by at least
tenfold against the baseline. At 1e-7 also require absolute energy difference
below 1 kJ/mol and force-component RMS difference below 0.05 kJ/mol/nm.
Record max force discrepancy, runtime, binary and input hashes, Ewald alpha and
index limit. Failure remains evidence; passing does not validate other cells,
triclinic geometries, pressure or production simulations.

## Pressure and constraint hypothesis

In a separate temporary source variant, reproject positions immediately after
affine position/cell scaling, retaining the existing pre-scale pressure
calculation and its impulse. Do not add the post-scale correction to pressure
or half-step velocity; the existing final velocity constraint remains in place.
This deliberately narrow intervention tests ordering, not a complete pressure
convention. Compare both unchanged and reprojected arms from the same initial
states, with identical nonzero velocities, forces and pressure feedback.

Use the two previously specified periodic interacting C–H dimer cells and
1 fs and 2 fs timesteps from `BAROSTAT_FACTORIAL_MULTICELL_PROTOCOL.md`,
40 steps, with the same pinned double-precision GROMACS settings and inputs.
Run a fresh reference, verify settings and pins, and compare at matched saved
timestamps. Keep the existing reference limits: positions and cell 1e-6 nm,
velocities 1e-4 nm/ps, forces 1e-5 kJ/mol/nm and pressure tensor 0.005 bar.
For both Gumol arms also measure maximum C–H constraint deviation at every
saved state. The reprojected arm must stay within 1e-9 relative bond-length
error and meet all matched-state limits to be called a pass. Report the
unmodified arm and all deviations; a geometry improvement alone does not
establish an equivalent pressure convention. The setup has no thermostat and
does not cover POPC water, strong observed membrane-cell scaling or ensemble
sampling.

Reference note: [GROMACS 2024 Ewald options](https://manual.gromacs.org/documentation/2024.0/user-guide/mdp-options.html)
describe reciprocal limits per box direction. This citation motivates a test;
the experiment, not the documentation, determines the observed discrepancy.
