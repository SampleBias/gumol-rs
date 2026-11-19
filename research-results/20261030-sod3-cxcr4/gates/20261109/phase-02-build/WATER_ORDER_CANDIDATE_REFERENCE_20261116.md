# Candidate water force reference: prospective protocol

Independently assess the five saved checkpoints from repeat 1 of each
timestep of the completed constraint-order candidate experiment. Verify the
candidate manifest and capture hashes, the recorded water fixture and the
historical independent-reference scripts and reference environment before
analysis. Use the existing `phase2_ensemble.numerical_checks` comparator,
OpenMM Reference direct Ewald and OpenMM CPU PME with the previously recorded
96³ grid and alpha `6.393/nm`; use one CPU thread.

Use the original prospective engineering limits: for every Cartesian force
component `abs(native-reference) <= 0.01 + 0.0001*abs(reference)` kJ/mol/nm,
and for every potential-energy change relative to the first checkpoint
`abs(delta_native-delta_reference) <= 0.01 + 0.00001*abs(delta_reference)`
kJ/mol. The CPU-mesh/reference convergence check uses the same component and
energy-change limits. Require five finite, correctly shaped frames per
timestep and retain all results, inputs, source hashes and failures. Complete
each timestep regardless of the other's outcome where feasible.

This comparison checks saved same-state force and energy behavior of the
candidate, not constrained pressure, reproducibility of decisions,
equilibration, the membrane path or a production ensemble. Passing it does
not by itself authorize promoting the candidate.
