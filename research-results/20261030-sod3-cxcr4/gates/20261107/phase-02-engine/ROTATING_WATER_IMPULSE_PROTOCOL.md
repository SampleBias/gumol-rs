# Fixed-cell rotating water: Gumol impulse-pressure convention

The independent rigid-body pressure check uses a moving three-site water with
no interactions, thermostat or barostat. Reconstruct that same fixture in
Gumol using SETTLE and its opt-in velocity-Verlet constraint-impulse trace.
This fixture is reused, so the result is development evidence, not a held-out
validation. Test 1 and 2 fs for one step against the saved GROMACS coordinates,
velocities and all nine pressure tensor components, and against the independent
continuous rigid-body pressure calculation at the GROMACS endpoint.

Define a candidate diagnostic endpoint tensor as the completed-step Gumol
kinetic/physical-force stress plus its recorded sum of position and velocity
constraint impulse virials divided by the fixed cell volume. This is a
step-average impulse compared with an endpoint stress, so expect a finite-step
approximation, not an exact mathematical identity. Require component errors no
more than `1e-5 Å` for position, `1e-6 Å/fs` for velocity and `5e-6 bar` for
pressure. Require omission of the constraint virial to change at least one
component by more than `2e-5 bar`. Verify fixture geometry, masses, timestep,
box, finite values, reference hashes, and correct unit conversion.

No feedback is changed. A pass would only support this fixed-cell diagnostic
convention for the reused force-free fixture. Variable-cell feedback needs an
explicitly synchronized and independently tested convention, including
force-driven cases, thermostat interactions and output time levels.
