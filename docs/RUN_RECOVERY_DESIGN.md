# Study run and recovery contract: design draft

The [Phase 5 local contract](study-readiness/phase-05-local-execution.md) records the implemented segmented engineering runner, including constrained NVT and molecular-NPT checkpoints. The diagnostic interfaces and the original production design below retain their earlier scopes.

This is a proposed contract, not a production-readiness claim. A restricted
CPU smoke runner and its version 1 attempt record are described in the
[CLI contract](AGENT_CLI.md#isolated-seeded-md-smoke-attempt); they implement
only part of this design. The study protocol and scientific gates in
[the handoff](../dev_archive/docs/HANDOFF_2026-11-06.md) remain open. The study reader expands
cells but does not execute them; `FixedCellPhaseSpace` and the CSVR random state
are components, not a complete checkpoint.

The smoke runner records and rechecks snapshotted inputs, generated configuration
and executable hashes before and after validation and execution, and before
completion. A discrepancy fails the attempt. These are point-in-time checks:
they do not prove the values of in-memory interactions or detect a file changed
and restored between checks. A versioned input-bundle digest combines the exact
recorded file identities for later comparison; its encoding and limits are in
the CLI contract. Full force-field identity is still required.

With `isolated-run --capture-final`, the restricted controlled session is the
execution of the attempt itself, rather than a later diagnostic of the same
input. It initializes velocities using the configured seeded Boltzmann
initializer and owns the resulting system, integrator and CSVR thermostat until
capture. A completed record references the exact capture file by size and
SHA-256. The supported subset and publication behavior are described in the
CLI contract; this is not a restart or a full study runner.

An optional single TRR trajectory can be written by the same owned session.
Its frequency must divide the run length, so its final frame corresponds to
the captured step. The version 3 capture payload and run record both bind the
file hash and version 1 segment boundaries, including frame count, step and
clock. The runner closes, syncs and reads back the segment before completion;
the verifier rechecks it. The comparisons use documented format tolerances,
not independently established scientific tolerances. The first segment has no
parent, and neither segment continuation nor append/resume is implemented.

The `offline-analysis` command analyzes one such verified segment using a
system reconstructed from the recorded Amber bytes. It snapshots the segment
and an explicit selections file in a new analysis directory, validates the
frame sequence and source again, and records resolved selections and report
identity. The analysis time is the verified fixed-step schedule, with TRR time
metadata checked at the format tolerance. This is a bounded diagnostic analysis
path, not a study-readiness gate: by default it uses stored coordinates and it
does not implement periodic SASA occlusion. An opt-in version 2 record can reconstruct
one connected molecule in a fixed orthorhombic cell using an explicit bond
bound, for RMSD, RMSF and Rg only; the stored-coordinate mode still requires an
acknowledgement for affected observables. Version 3 optionally images explicitly
linked bonded components using a separately snapshotted policy and checked
per-frame bounds. These policies do not implement continuous no-jump tracking;
triclinic reconstruction remains unsupported. The links are assumptions, not
evidence of a physical assembly. Selection and policy hashes chosen after the run are
not part of that run's input bundle; see the CLI contract for digest pinning,
sampling and output limitations.
`verify-offline-analysis` later rechecks that record and its source, snapshots,
resolved selections and report identity. It does not rerun the analysis, so
its success is not proof that the report values were computed correctly.

## Provenance trust model

There are three distinct levels of evidence:

1. The controlled session's private in-memory ownership prevents supported
   callers from swapping its system or labeling an arbitrary bundle as its
   typed capture. That evidence ends with the process.
2. The serialized record, input bundle and capture checksums detect corruption
   and internal inconsistencies when rechecked. They do not authenticate their
   producer: anyone able to change the files can recompute their hashes.
3. If a completed record's exact SHA-256 is obtained through an independently
   trusted channel and supplied to `verify-diagnostic --record-sha256`, a
   match binds that record and, for integrated capture only, the capture digest
   in it. Trust comes from the external channel, not the hash or verifier.
   The old separate fresh diagnostic is not referenced by the smoke record.

Even an independently pinned record does not prove that the producer executed
the stated code, that its host, runtime libraries or inputs were trustworthy,
or that the simulation is scientifically valid. Signing, key distribution,
trusted timestamps, a protected append-only log and execution attestation are
not implemented. A deployment using them must define its trust anchors, key
rotation, revocation, access control and retention before treating them as
evidence. File checks are point-in-time; concurrent mutation, crashes and
filesystem-specific durability need separate validation. No supported path
uses these captures to resume a simulation.

The phase-space component has a versioned SHA-256 envelope and file helpers
that write through a unique same-directory temporary file, sync it, rename it
and sync the directory. Reading checks the envelope and phase-space fields.
The checksum detects accidental corruption and does not authenticate the file;
the destination requires a filesystem supporting the stated operations and a
single writer. A directory-sync failure after rename can leave the new file in
place even though the write returns an error. This is phase-space storage only:
full topology, integrator, constraints, thermostat, output state and durable
restart semantics still require implementation and validation.

The unconstrained version 2 `VelocityVerletState` component records its
timestep and cached accelerations and binds them to the serialized phase-space
component and a fingerprint of ordered particle data, labels, molecule
boundaries and bonds. Particle kind IDs are included; different kind assignment
orders can cause a conservative rejection even when the intended chemistry is
equivalent. Version 1 components remain readable, but restoration is
rejected because they lack the structural fingerprint. The component rejects
constrained integrators and mismatched or malformed state. The fingerprint does
not include potentials, force-field parameters, exclusions, force providers or
input files, and it cannot distinguish all exchanges of identical particles.
Its caller must ensure the cache is current and independently verify force
settings and all other state. It is exposed on a concrete integrator;
`Simulation::run` still calls setup and overwrites restored accelerations, so
this component does not provide a simulation resume interface.

`UnconstrainedMdBundle` is a versioned diagnostic container for the input
bundle digest, fixed-cell phase space, unconstrained velocity-Verlet state and
built-in CSVR stream. An unauthenticated binding digest covers all four; a
checksummed file envelope adds atomic file replacement. The read-only
`verify_component_compatibility` checks the supplied input digests, particle and
cell data, structural fingerprint, timestep, constraint policy and thermostat
settings without modifying its target. The input digests are supplied by the
caller: neither the binding digest nor the component check proves that the
objects came from one actual step, that the live force field matches the files,
or that all simulation and output state is captured. This container does not
implement restore or resume; constrained simulations and external random
generators are rejected. Hashes are not authentication.

The version 1 binding is SHA-256 of `gumol-unconstrained-md-bundle-v1` plus a
NUL byte, followed in order by the input-bundle digest, serialized phase-space
component, serialized integrator component and normalized CSVR identity. Each
item is preceded by its UTF-8 byte length as a little-endian u64. The CSVR
identity uses its algorithm name, generator words x/y/z/w in decimal, target
kinetic-energy bits and tau bits in hexadecimal, separated by colons. The
structured component serializers determine the phase and integrator encodings;
format evolution needs an explicit version and migration. A digest can detect
accidental component mixing but can be recomputed by anyone and cannot prove
the caller supplied components from the same actual step.

The input crate provides a restricted `AmberSystemRecipe` and
`VerifiedAmberSystem` boundary. A recipe hashes the exact Amber topology and
coordinate bytes and records explicit cutoff, solver, Ewald accuracy, PME
spacing and dispersion settings. Reconstruction verifies the bytes before
parsing them and holds the resulting system behind an immutable interface.
The wrapper can check diagnostic bundle components against its recipe digest;
it does not mutate or resume the system. At this low-level API boundary, recipe
digests and the run-bundle digest are supplied by
the caller and are not authenticated. In particular, a caller can label a
modified source system with a recipe digest: target reconstruction alone does
not prove what an arbitrary earlier simulation used. `AmberDiagnosticSession`
provides a narrower, source-owned path: it reconstructs a fresh system again
from matching bytes, owns the system, unconstrained velocity-Verlet integrator
and built-in CSVR thermostat, and captures an `AmberDiagnosticCapture` that
cannot be constructed from an arbitrary bundle through the safe public API.
It has no public mutable system or force-provider access. A target can check an
in-memory controlled capture against its recipe and caller-provided input-bundle
digest. This source guarantee is not authenticated and is lost when the bundle
is serialized. The input-bundle digest is not verified against a run record.

The session is a bounded CPU diagnostic: at most 128 atoms and 10,000 steps,
finite fixed cells, classical Ewald selection, Amber-provided initial velocities,
and no PME, constraints, controls or resume. The standalone diagnostic command
does not produce trajectory output. The limits are
implementation safeguards, not scientific criteria. It starts a fresh clock at
zero. Failed or non-finite steps invalidate it and prevent further capture.
This path does not cover the full study workflow, force-provider and force-field
validation, durable source provenance, checkpoint output continuity or
scientific readiness.

The `diagnostic-capture` CLI now links a fresh session to a completed isolated
smoke record. It reads and hashes the actual snapshots, checks their recorded
identities and canonical bundle, requires the current executable to match the
record, and derives the Amber recipe and MD settings from the generated input.
Its checksummed diagnostic record includes the source record hash and exact
component identities. `verify-diagnostic` rechecks these identities and component
compatibility, but cannot recover the session's in-memory source guarantee:
all stored hashes and metadata are unauthenticated. The new session starts from
Amber input velocities and is not the earlier seeded smoke run. The CLI contract
documents the supported subset, size bounds and filesystem limitations.

The version 1 recipe represents floating-point import settings by their exact
64-bit hexadecimal encodings. Its identity is SHA-256 over the ASCII domain
`gumol-amber-system-recipe-v1` and NUL, followed by the canonical recipe JSON's
byte length as a little-endian u64 and the JSON bytes. Reconstruction also
rejects non-finite numeric topology fields, coordinates, velocities and cells.
This is a consistency check, not independent validation of the Amber importer.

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
