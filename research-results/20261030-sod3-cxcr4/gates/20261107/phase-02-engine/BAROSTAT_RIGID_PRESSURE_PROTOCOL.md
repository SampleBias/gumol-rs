# Force-free rotating water: continuous constraint-pressure investigation

Use the pressure-off moving-water reference from the output-phase investigation
at the 1 and 2 fs first completed timestamps. The fixture and trajectories were
already used to identify coordinate phase, so this is development evidence,
not an independent held-out test. No thermostat, physical forces or pressure
coupling are present. Use the pinned GROMACS binary and SETTLE; compare all
nine components of its saved pressure tensor in bar with an independent
continuous rigid-body calculation from the same saved positions and velocities.

Independently compute the center of mass and velocity, inertia tensor, angular
velocity from angular momentum, and torque-free angular acceleration. Compute
each constraint acceleration as `alpha × r + omega × (omega × r)` relative to
the center of mass. Sum its mass-weighted coordinate virial and the full
kinetic tensor; divide by the actual box volume and convert the standard
`kJ mol⁻¹ nm⁻³` unit to bar. Verify finite positions, velocities, positive
cell and masses, a well-conditioned inertia tensor, rigid distances and
velocity tangency. Require absolute pressure-component error at most `5e-6 bar`
at each timestep. As a sensitivity control, removing the constraint virial
must change at least one component by more than `2e-5 bar`. These bounds are
investigation tolerances for this fixture; the molecular dynamics integrator is
discrete, so the continuous expression is not assumed exact at arbitrary
timesteps.

Record the actual extracted reference values, every component difference,
setup and tool hashes. Keep original outputs and failures. This checks only a
force-free, fixed-cell rotating water pressure, not variable-cell pressure,
production feedback, a force field, thermostat, or membrane physics.
