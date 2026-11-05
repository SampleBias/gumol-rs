# One-step force-driven SETTLE dynamics check

Prespecified before running the Gumol integration comparison: initialize
Gumol from the full-precision initial state of the existing `settle-lj` forced
water reference, using three water distance constraints, an LJ interaction
between water oxygen and the fourth particle, and no other physical force.
Use velocity Verlet, a fixed 3 nm box and one 0.1 fs step. Compare Gumol's
final coordinates and full-step velocities with the corresponding
double-precision GROMACS SETTLE frame.

For this diagnostic only, investigate any maximum absolute coordinate
component difference above 1e-6 Å or velocity component difference above
1e-7 Å/fs. The thresholds are numerical investigation triggers, not
scientifically established production tolerances. The Gumol test is allowed
to apply its usual initial position and velocity constraint preparation.
Energy, pressure and cell-scaling behavior are not part of this one-step
dynamics comparison; the independently checked LJ force is used by both
engines. Record failures without relaxing these limits after inspecting them.

A passing result would not validate 2 fs integration, long-term drift,
electrostatics, a thermostat, a barostat, or a production water force field.
