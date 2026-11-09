# Cropped POPC molecular-scaling compatibility check

Apply the current opt-in molecular-scaling candidate to the previously
retained 8,273-atom cropped POPC/water Amber fixture for seed 13061, without
claiming it is an independently prepared membrane. Use the actual repository
Amber PME import with explicit order 6, 0.5 Å spacing, 10 Å cutoff and
requested accuracy 1e-9. Run the CPU path, a 0.1 fs diagnostic timestep,
1 bar lateral/normal targets, 4.5e-5 bar^-1 compressibility and 2 ps pressure
time. No thermostat is used. Enable the saved-constraint monitor.

Under a 2 GiB address-space cap, one CPU thread and 120-second wall limit,
load the fixture, prepare hydrogen constraints, calculate the initial
potential and forces, and attempt one experimental molecular-scaling step.
Record input and executable hashes, atom/molecule/constraint counts, finite
initial energy and forces, pressure and scale, exit status, wall time and peak
RSS. Require exactly 8,273 atoms, at least one active constraint, finite
quantities, a positive cell and one completed step. A refusal, timeout or
nonfinite value is a failure and must be preserved. Record warning output.

This deliberately small-step engineering compatibility check is not a
membrane trajectory or production parameter choice. It does not validate
the POPC preparation, electrostatic virial, independent force-field import,
thermostat, reference pressure, GPU or a membrane ensemble. The prior POPC
constraint-distortion result and Phase 2 gates remain open regardless.
