# Rotating-water fixed-cell pressure investigation

**Result: targeted fixed-cell checks pass; variable-cell feedback remains
open.** In the [rigid-body protocol](BAROSTAT_RIGID_PRESSURE_PROTOCOL.md), an
independent NumPy calculation uses the saved pressure-off water state, inertia
tensor and torque-free angular acceleration to calculate kinetic and
constraint-virial pressure. The [reference record](barostat-rigid-pressure-reference.json)
compares all nine components with pinned double-precision GROMACS at 1 and
2 fs. The maximum discrepancies are `3.76e-8` and `7.52e-8 bar`, below the
`5e-6 bar` investigation limit. Omitting the constraint virial changes a
component by approximately `4.07e-4 bar`, exceeding the predeclared control
threshold. The calculation is continuous while the trajectory is discrete.

In the separate [Gumol protocol](ROTATING_WATER_IMPULSE_PROTOCOL.md), Gumol's
completed-step uncorrected stress plus the opt-in step-average constraint
impulse divided by the fixed volume is compared with that same reused moving
water, GROMACS pressure and the independent rigid-body calculation. The
[machine result](rotating-water-impulse-reference.json) records the source and
binary hashes, each input and the values. All checks pass at 1 and 2 fs:
maximum position and velocity errors are `1.41e-13 Å` and `6.46e-13 Å/fs`;
maximum pressure errors against GROMACS are `1.98e-7` and `3.95e-7 bar`.
Omitting the impulse changes a pressure component by about `4.06e-4 bar`.

Both comparisons reuse the moving-water fixture and examine a single
force-free fixed-cell step. They do not validate the physical time level of a
variable-cell barostat, the previously withdrawn feedback candidate,
thermostats, realistic molecular forces, membranes, or the final application.
The original failed matched-time comparison is retained.
