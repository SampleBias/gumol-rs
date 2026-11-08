# Moving, force-driven constraint impulses during cell scaling

Test the existing opt-in anisotropic barostat trace against a dense independent
NumPy step calculation. Use the previously studied SETTLE/Lennard-Jones state
in `gates/20261105/dispersion/settle-lj-reference.json`: its water has nonzero
velocities and a nonzero O–X Lennard-Jones force. This reuse makes the test
development evidence, not a held-out validation. Use 1 and 2 fs timesteps,
three integration steps, a 30 Å cube, semi-isotropic reference-linear scaling,
target 150 bar, compressibility `0.005 bar⁻¹`, and 1.25 ps coupling time.
O–H geometry and masses come from the source state. Do not set an external
temperature override or thermostat. The settings are exaggerated and are not
a production prescription.

Independently compute the first and subsequent Lennard-Jones forces and virial,
old-cell minimum-image bond directions, trial coordinates under the applied
scale, dense position projection and its velocity correction, half-step
kinetic/force-virial feedback, the next scale, final velocity projection, and
both separate constraint-impulse virials. Compare every step at matched stages,
not just the final trajectory. The first applied scale is identity; require
nonidentity scaling in later steps, nonzero initial motion and force, and
successful distance and radial-velocity checks. Use `1e-7 Å` per position,
`1e-7 Å/fs` per velocity, `1e-5 kJ/mol/nm` per force, `0.002 kJ/mol` for each
impulse component, `0.001 bar` for each uncorrected feedback component, and
`1e-10` for each scale component. A zero-force negative control must exceed
the force limit. Reject non-finite or malformed output and mismatched input
identities; report all checks and preserve any failure.

This checks that the recorded diagnostic quantities describe the actual
existing integration steps. The recorded impulse sum is a step-averaged
candidate, and the feedback is the legacy uncorrected half-step stress; neither
is proposed as a validated variable-cell pressure or fed into the barostat.
Independent reference-engine pressure synchronization, prospective held-out
trajectories, thermostat, membrane and production validation remain open.
