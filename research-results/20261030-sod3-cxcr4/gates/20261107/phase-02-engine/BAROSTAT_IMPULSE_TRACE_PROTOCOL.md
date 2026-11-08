# Controlled variable-cell barostat impulse trace

Add an opt-in diagnostic trace to the existing isotropic and anisotropic
Berendsen integrators. Record the cell before and after the step, the scale
applied during that step, the **uncorrected** pressure or stress actually used
to choose the next scale, the next scale, the position and half-step velocity
at that evaluation, and the position and velocity constraint-impulse virials.
Use the old cell to image pre-scaling constraint directions and the current
cell for post-projection velocities. This trace must not feed the virial back
into pressure or change the trajectory. Invalid or ambiguous images must
return a diagnostic error; a failed step must not return a stale trace.

Test an isolated three-site water with the fixture and independently generated
dense reference in `cell-scale-settle-fixture.json` and
`cell-scale-settle-reference.json`. Use the original and translated hydrogen
representations. The first step uses identity scaling; set external temperature
to zero, target stress diagonal `(0.2, -0.1, -0.05)` in internal pressure
units, compressibility `0.01`, coupling time 10 steps and 1 fs timestep. With
zero physical forces, the legacy anisotropic mode then applies the prescribed
diagonal scale `(0.9998, 1.0001, 1.00005)` on the second step. This exaggerated
setting is chosen solely to reproduce the independent imposed-scale fixture.
At the second completed step compare coordinates, velocities and both impulse
terms with the reference, using `1e-8 Å`, `1e-8 Å/fs`, and `0.002 kJ/mol` per
component. Verify the captured feedback stress is zero, that the applied and
next scales are recorded at their actual time levels, and that diagnostics do
not change the trajectory. Also check the isotropic trace and failure/lifecycle
handling with a synthetic dimer.

This tests capture and time labeling in one controlled synthetic regime, not
the physical correctness of the barostat pressure. No constraint virial is
included in feedback, and the stress here omits velocity and constraint
contributions because the external-temperature override is zero. GROMACS
variable-cell comparison, thermostat interaction, realistic membrane behavior,
durable per-step provenance and production validation remain open.
