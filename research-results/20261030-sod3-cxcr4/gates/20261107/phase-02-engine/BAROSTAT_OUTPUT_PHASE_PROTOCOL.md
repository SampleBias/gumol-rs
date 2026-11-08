# GROMACS variable-cell output phase: controlled held-out check

The previous zero-motion water result suggested a scaled-output phase, but did
not establish it. Inspect the exact 2024.5 upstream modular velocity-Verlet
integration sequence and test its prediction on a new three-dimensional water
with nonzero rigid rotation and translation. This is a development investigation
whose hypothesis was selected after the earlier failed comparison, not a
prospective production acceptance test.

Use the pinned double-precision GROMACS binary and library from the preceding
comparison. The water has 16/1/1 u masses, 1 Å O–H bonds and a right angle:
O `(12,13,14)`, H1 `(12.6,13.8,14)` and H2 `(11.52,13.36,14.8)` Å.
Velocities in nm/ps are O `(0.020,-0.010,0.015)`, H1 `(-0.020,0.020,0.015)`
and H2 `(0.002,-0.034,0.015)`. Run one integration step at 1 and 2 fs,
identically except for first-order semi-isotropic Berendsen pressure coupling
off or on. For the on run use 150/75 bar, 0.005 bar⁻¹ compressibilities,
1.25 ps time constant and coupling every step. Disable thermostat, center of
mass removal and physical interactions. Use SETTLE and write full-precision
coordinates and velocities at both timestamps.

For each timestep check the initial states match. At the first completed
timestamp, derive the three axis scales from the recorded box-length ratios.
Compare each saved pressure-on coordinate with the corresponding pressure-off
coordinate multiplied by its axis scale. Require per-component error no more
than `1e-7 Å`; require the off-run distances within `1e-7 Å` of their targets
and at least one on-run distance to differ by more than `1e-5 Å`. Require a
nontrivial scale and full finite, correctly shaped and time-matched data. Also
record velocities and pressure-on box lengths without assuming that the
velocity projection occurs at the same stage as position scaling.

All tolerances here are investigation bounds, selected after observing the
previous failure. Preserve raw command logs and trajectories only in temporary
storage; record numerical observations, executable, library, input and script
hashes durably. Record all failures; do not alter the earlier failed checks.
This isolates saved coordinate phase at the first step and does not establish a
general pressure convention, validate the barostat or validate a membrane.
