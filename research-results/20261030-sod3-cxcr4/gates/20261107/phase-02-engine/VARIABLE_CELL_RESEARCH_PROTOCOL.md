# Experimental variable-cell capture and readback

Keep the existing isolated-run and offline-analysis formats fixed-cell. Add a
separate bounded research-only executable and Python workflow for the existing
two interacting constrained-dimer fixture. Its experimental synchronized
barostat uses the previously tested 1 fs case, no thermostat, 100 steps and
writes a TRR after every step, alongside the live in-memory positions,
velocities, cell and just-applied diagonal scale. The stored state is after
scaling and velocity projection. A new output directory is required.

Before publishing a completed record, read the TRR back and compare each frame's
step, time, all positions, velocities, and orthorhombic cell vectors to the live
trace; compare successive cell ratios to the recorded scale. Require finite,
positive cells, actual changing cell lengths, exact frame/atom counts and
schedule, and the final frame. Use absolute tolerances 1e-5 Å for positions
and cell vectors, 1e-4 Å/ps for velocities, 1e-8 ps for time, and 1e-12 for
scale-to-live-cell ratios. Preserve the original TRR and trace byte hashes,
fixture, producing executable and source identities in the completed record.
On verification, require an externally supplied record digest, reject missing
or altered bytes and recheck identities after reading. Failures before the
record is linked leave no completed record. Linking is the publication point:
an interruption or directory-sync error after that point can leave a visible
record with uncertain durability; callers must treat the operation as failed
and independently verify any surviving record before use. Add corruption,
missing-pin and publication-failure tests.

This is a research smoke workflow for the one fixed fixture, not an isolated
Amber run, restart, production trajectory, authenticated attestation or a
CSVR trajectory. It does not provide an offline membrane-analysis record and
cannot satisfy the POPC gate. Sequential rechecks do not exclude concurrent
writers, and file integrity relies on independently trusted external pins.
