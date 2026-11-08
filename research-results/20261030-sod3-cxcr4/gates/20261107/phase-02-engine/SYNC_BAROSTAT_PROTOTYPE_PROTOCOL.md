# Synchronized experimental barostat: prospective force-driven comparison

Build a Rust-only experimental sequence, separate from the existing barostats
and CLI. It is a development prototype, not a production ensemble or a change
to scientific defaults. In the specified non-Trotter velocity-Verlet ordering,
evaluate full-step kinetic plus physical-force virial stress at the saved
state; advance the second velocity half kick and full position drift, project
positions, and calculate a candidate constraint contribution as twice that
position projection virial divided by the pre-scaling volume. Combine these
at the saved-state pressure time level. Use the resulting tensor to calculate
the current semi-isotropic reference-linear scale, apply it to coordinates and
box after projection, evaluate physical forces, perform the next first velocity
half kick and project velocities. Record saved state, pressure tensor, applied
scale and projection contributions. This hypothesis is motivated by the
earlier fixed-cell and paired scaling investigations; it is not assumed valid.

Compare with pinned double-precision GROMACS 2024.5 `md-vv` modular simulator,
SETTLE and Berendsen semi-isotropic coupling, no thermostat, no center-of-mass
removal or dispersion correction. Use a new generated three-dimensional
moving water plus LJ particle configuration from
`generate_phase02_sync_fixture.py`: O `(1.20,1.18,1.22)` nm; O–H1 unit
direction `(0.8,0,0.6)` and perpendicular direction `(-0.36,0.8,0.48)`;
oxygen velocity `(0.023,-0.015,0.011)` nm/ps and rigid angular velocity
`(1.2,-0.7,0.8) ps⁻¹`; LJ particle `(1.55,1.26,1.27)` nm with velocity
`(-0.012,0.009,0.015)` nm/ps. Water geometry, masses and pair parameters
match the previously used SETTLE/LJ topology. Use a 3 nm cubic cell, 110/90
bar lateral/normal targets, `0.003 bar⁻¹` compressibilities, 1.3 ps coupling
time and coupling every step. Run three steps at 1 and 2 fs and compare all
four matching saved timestamps.

Require each cell length and saved position to agree within `1e-5 Å`, each
velocity within `1e-6 Å/fs`, each force component within `1e-5 kJ/mol/nm`, and
each absolute pressure component within `0.005 bar`. Verify finite shapes,
atom ordering, trajectory times, nonzero initial motion and physical force,
nontrivial scaling and actual constraint impulses. Only the known Berendsen
ensemble warning may be allowed for GROMACS. Keep all failures and source,
fixture, executable and reference hashes. Failure leaves the prototype
experimental and the production pressure gate open. Passing this one synthetic
test still does not validate thermostat, membrane, production ensembles or
independent validation of the completed application.
