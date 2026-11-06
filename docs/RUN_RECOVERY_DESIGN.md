# Study run and recovery contract: design draft

This is a proposed contract, not a production-readiness claim. A restricted
CPU smoke runner and its version 1 attempt record are described in the
[CLI contract](AGENT_CLI.md#isolated-seeded-md-smoke-attempt); they implement
only part of this design. The study protocol and scientific gates in
[the handoff](HANDOFF_2026-11-06.md) remain open. The study reader expands
cells but does not execute them; `FixedCellPhaseSpace` and the CSVR random state
are components, not a complete checkpoint.

The phase-space component has a versioned SHA-256 envelope and file helpers
that write through a unique same-directory temporary file, sync it, rename it
and sync the directory. Reading checks the envelope and phase-space fields.
The checksum detects accidental corruption and does not authenticate the file;
the destination requires a filesystem supporting the stated operations and a
single writer. A directory-sync failure after rename can leave the new file in
place even though the write returns an error. This is phase-space storage only:
full topology, integrator, constraints, thermostat, output state and durable
restart semantics still require implementation and validation.

The unconstrained `VelocityVerletState` component records its timestep and
cached accelerations and binds them to the serialized phase-space component.
It rejects constrained integrators and mismatched or malformed state. Its
caller must ensure the cache is current and independently verify topology,
force settings and all other state. It is exposed on a concrete integrator;
`Simulation::run` still calls setup and overwrites restored accelerations, so
this component does not provide a simulation resume interface.

## Run record, version 1

Use one machine-readable record per attempt, with an explicit schema version.
Record a stable run identifier, attempt identifier and study-cell identity,
including construct, condition and replicate. Record whether the run is a
smoke, pilot, screen or extension, and the protocol identifier when one exists.
An extension or resumed attempt must identify its parent and checkpoint.

The record must include:

- The exact simulation input and all files it references, their resolved paths,
  sizes and SHA-256 hashes; also record the study manifest and its hash. Missing
  inputs or mismatches prevent execution. Hash the executable actually invoked,
  and record its version, source revision, build features and relevant runtime
  environment. A revision alone does not identify a binary or a dirty tree.
- The independently assigned velocity and thermostat seeds, their generator
  algorithms and the assignment method. Reject reuse where the protocol requires
  independence; do not infer a thermostat seed from the velocity seed without a
  documented, deterministic derivation and collision check.
- Requested steps, starting and last confirmed step, starting and last confirmed
  physical time in femtoseconds, and the reason a value is unknown. Record actual
  time rather than estimating it from a nominal timestep when steps can vary.
- Each output's role and isolated path, finalization state, size and hash after
  successful closure. Record checkpoint identifiers and hashes separately from
  trajectory outputs. A finalized analysis marker alone does not prove completion.
- Lifecycle state, timestamps, exit status and failure stage and message when
  known. An interrupted or missing record is not a successful run.

Use a new attempt directory created without overwriting an existing one. Resolve
and check paths against inputs and all other outputs before opening files. The
runner must prevent concurrent writers to an attempt and reject incompatible
or unknown schema versions. Exact path handling and locking must be validated
on the target filesystem, including links and interrupted processes.

## Lifecycle and durability

The record moves through `prepared`, `running`, and a terminal state:
`completed`, `failed`, or `interrupted`. Completion requires the requested
steps, successful finalization of every required output and a durable record
of the resulting artifacts. A process that disappears while marked `running`
requires reconciliation; it must not be silently classified as completed or
resumed. Preserve prior attempts and failures when retrying.

Write checkpoints and records to new temporary files in the same filesystem,
flush and synchronize file contents, atomically rename into place, and
synchronize the parent directory where supported. Propagate errors and retain
the previous valid checkpoint until replacement succeeds. Specify and test
behavior on filesystems that cannot provide these guarantees. Never treat an
unverified or partially written checkpoint as recoverable.

## Resume boundary

Resume must validate checkpoint version, integrity, complete topology and
interaction identity, input settings, executable compatibility and output
continuity before changing the system or opening an existing output for writing.
It must restore all state affecting future dynamics: coordinates, velocities,
cell, step and physical clock, integrator and constraint state, thermostat and
random generator state, and any other active algorithm state. Unsupported
combinations must fail closed. The present particle signature and caller-supplied
input hash alone do not verify a full topology.

Define output restart behavior for each format before enabling resume: append
only when continuity can be verified; otherwise use a new segment and record its
parent, step and time boundaries. Do not silently duplicate or discard frames.

## Verification before use

Exercise schema validation and lifecycle failures, seed separation, path
collisions, concurrent attempts, corrupt and truncated records, disk-full and
interrupted writes, and interrupted output finalization. Compare uninterrupted
and restarted trajectories first for small systems, then constrained water,
PME and representative prepared systems. Declare numerical criteria before
examining those results and document exact inputs, binary, environment,
deviations and failures in the gate ledger. A small exact match cannot establish
equivalence for all integrators or study systems.
