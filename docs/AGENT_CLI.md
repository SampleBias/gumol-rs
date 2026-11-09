# Agent CLI contract

## Isolated seeded MD smoke attempt

`gumol isolated-run --run-id ID --attempt-id ID --attempt NEW_DIRECTORY INPUT.toml`
validates and executes one CPU MD smoke attempt, returning one JSON object on
stdout. `NEW_DIRECTORY` must not exist; its parent must exist. The command
copies supported inputs into the attempt, rewrites output files into its
`outputs` directory, and writes a version 1 `record.json` by default. It records input,
executable and completed-output hashes, the two seeds, requested and completed
steps, the duration reported by the simulation, child status and diagnostics.
The supplied IDs are labels and need not be unique across different directories.

This first implementation accepts one system, one MolecularDynamics simulation,
explicit velocity initialization and a seeded CSVR thermostat with a different
seed. Output names must be distinct plain filenames. Input sections are limited
to `input`, `systems`, `simulations` and `force_capping`; external trajectory
topology and inline potential tables are unsupported. Configured structure,
Amber topology/coordinates, external potential files and analysis selection
files are copied. Each analysis report must have a unique finalization marker
at the end before the run can be marked completed; this marker does not verify
the scientific correctness of its contents.
The runner rechecks the snapshotted inputs, generated configuration and
executable hashes before and after validation, before and after execution, and
before recording completion. A mismatch or missing file fails the attempt. The
`input_verification` fields record which checks completed; `null` means a check
was not reached. These are point-in-time checks, not filesystem isolation: a
file changed and restored between checks, a race around opening a file, runtime
libraries, or a mutation of the in-memory system are not ruled out.
New records also include `input_bundle`, a versioned digest of the recorded
executable and every snapshot, including the original and generated TOML. The
bundle uses logical file roles rather than absolute attempt paths. Its version 1
encoding is `gumol-run-input-bundle-v1` followed by a NUL byte, the number of
components as a little-endian u64, then each component sorted by UTF-8 role:
the role's byte length as a little-endian u64, role bytes, file size as a
little-endian u64 and the 64 lowercase ASCII characters of its SHA-256. The
components are also listed in the record. Different seeds or output settings
can produce different bundle hashes; the roles are `executable` and
`inputs/<snapshot filename>`. Paths written inside an input file remain part of
that file's bytes. Matching hashes do not verify runtime
libraries, in-memory force settings or scientific validity.
The caller must manage seed uniqueness across attempts. A distinct seed alone
does not establish statistical independence. The reported physical time is the
duration of the invocation, not a restored absolute clock.

The record transitions from `prepared` to `running` and then `completed` or
`failed`. An interruption can leave `prepared` or `running`; inspect it as an
incomplete attempt. Record replacement uses file and directory synchronization,
but behavior on the target filesystem and concurrent modification of an attempt
by other processes have not been validated. This workflow neither schedules a
study matrix nor implements checkpoints, resume, production readiness, study
protocol enforcement, automatic seed allocation, GPU execution or validated
scientific analysis.
It does not establish scientific validity. No attempt directory is reused.

Add `--capture-final` to run a supported Amber attempt in the default controlled
session and write its final components to `capture.json` in the attempt. This
mode replaces the child simulation with the owned session; it initializes
velocities with the configured Boltzmann temperature and seed, then advances
the same owned system, velocity-Verlet integrator and CSVR thermostat through
capture. It requires positive velocity-initialization temperature, a finite
fixed cell, classical Ewald, no force capping, controls, constraints, system
modifiers, at most 128 atoms and 10,000 steps, and the
snapshot size limits below. Unsupported configurations fail the attempt.
The normal isolated-run mode remains available without this flag. The record
sets `execution_mode` to `controlled-capture` and includes the capture file's
size and SHA-256. The capture payload identifies the inputs, settings, seeded
initializer, step, clock and diagnostic bundle; it is not a checkpoint.
For this in-process mode, `stdout.json` contains a controlled-capture report;
diagnostics go to the command's stderr and `stderr.log` is empty.

A controlled capture may optionally specify one trajectory output, for example:

```toml
outputs = [{type = "Trajectory", file = "segment.trr", frequency = 2}]
```

Only a plain `.trr` filename and the `type`, `file` and `frequency` fields are
supported. Frequency defaults to one and must divide `nsteps`. Frames are
written after steps at that frequency, as in normal simulation output; step zero
is not written, and the final frame is the captured step. No other outputs are
accepted in this mode. The attempt owns the output name and never appends to an
existing segment.

For a controlled capture with a TRR output, `isolated-run --capture-final
--wrap-trajectory ...` explicitly selects atom-wise centered orthorhombic
images for the written frames. Each coordinate is mapped to `[-L/2, L/2)`
independently, so a molecule can be split across the boundary. This mode accepts
only finite orthorhombic cells and fails for triclinic cells. It writes a copy:
the integrator, thermostat, captured state and default unwrapped behavior do
not change. Wrapping does not provide continuous no-jump tracking.

Wrapped attempts use isolated-record schema version 2 with
`trajectory_representation = "centered-orthorhombic-atom-v1"`, capture payload
version 4, and segment metadata version 2 with the same representation. The
segment distinguishes the wrapped final frame from the unwrapped capture; its
last coordinates are checked against the wrapped capture positions, and its
velocities against the unchanged capture velocities. The verifier also checks
all recorded coordinates against the centered cell, allowing for TRR format
rounding. The completed record, capture payload and segment metadata bind the
representation under the existing trust model. The input-bundle digest alone
does not encode this command-line choice. Old default attempts
retain record version 1, capture version 3 and segment version 1, and remain
supported. Offline analysis accepts either verified representation; choose a
reconstruction policy appropriate to the data.

An explicitly experimental alternative is `isolated-run --capture-final
--experimental-variable-cell ...`. It requires one TRR, a finite orthorhombic
Amber system and an explicit MD integrator setting
`integrator = {type = "VelocityVerlet", constraints = "hydrogen-bonds"}`.
The bounded session owns the initialized system, seeded CSVR thermostat and
experimental synchronized constrained barostat. Its fixed diagnostic settings
are a 1.3 ps pressure relaxation, 0.003 bar^-1 compressibility and 110/90 bar
lateral/normal targets; they are not production or membrane settings. It
rejects `--wrap-trajectory`, supports at most 128 atoms and 10,000 steps, and
uses isolated-record schema 3, capture version 5 and segment version 3. The
capture records final phase data, per-frame cell vectors and CSVR state but is not a checkpoint or
restart. The combined CSVR/barostat ordering has not been independently
validated for physical sampling. Its `verify-diagnostic` response names the
experimental phase and CSVR settings as its component scope; it does not
verify or restore an integrator cache.

For larger engineering smoke tests, the distinct opt-in is `isolated-run
--capture-final --experimental-variable-cell-large-smoke ...`. It uses the
same diagnostic settings and restrictions, but permits at most 40,000 atoms,
four steps and 80,000 atom-steps (all inclusive). It accepts a classic Amber
coordinate file with its atom count on the second line. The budget is checked
before normal input validation. It uses record schema 4, profile version 2,
capture version 6 and segment version 3. These bounds do not guarantee a
particular runtime or memory use: classical Ewald may be expensive. This is
not a validated membrane protocol, production run, or restart mechanism.

After closing and syncing the file, the default runner reads every frame back, checks
its step, time, atom count, finite positions and velocities, and fixed cell, and
compares the last positions and velocities with the capture. TRR may store
single-precision values: positions and cell in Å, and velocities in Å/ps, are
compared with tolerance `1e-5 * max(1, abs(expected))`; time in ps uses
`1e-8 + 1e-6 * abs(expected)`. These are file-format consistency bounds, not
scientific accuracy criteria. For the default unwrapped mode, the version 3 capture and the corresponding
output record include identical version 1 segment metadata: path, size, hash,
start and end step and time, frame frequency and count, first and last frame,
and a null parent. Time boundaries use exact hexadecimal f64 bit encodings in
femtoseconds. TRR does not contain the full Amber topology; downstream analysis
must use an appropriate topology and check compatibility. `verify-diagnostic`
rechecks the file, metadata and readback and requires the recorded capture and
trajectory paths to resolve within the attempt. Moving an attempt without
reconciling its recorded paths prevents this verification. A
null parent records an initial segment; continuation, appending and restart
are not implemented.

The capture is written and synced through a new temporary file, published by a
hard link without replacing an existing file, and followed by directory sync.
The record is completed only after the capture and inputs are rechecked. A
failure can leave a temporary or capture file in a failed or incomplete
attempt; it is not a successful capture. This requires filesystem support for
hard links and synchronization, and has not been validated for concurrent
writers or all filesystems.

Errors detected before creating an attempt return exit 3; failures after
preparation normally produce a failed record and exit 4. If the record itself
cannot be written, the command reports an error and the last durable record may
be incomplete. Standard CLI arguments that fail to parse use the general
argument error contract. Existing simulation commands retain their schema.

## Amber diagnostic capture linked to a smoke record

`gumol diagnostic-capture --attempt ATTEMPT_DIRECTORY --output NEW_DIRECTORY
--steps N` verifies a completed isolated smoke record against the current
executable and the actual bytes of every recorded input snapshot. It recomputes
the version 1 input-bundle digest and reconstructs a fresh Amber system from the
verified topology and coordinate bytes. The Amber import options, MD timestep
and CSVR settings come from the verified generated TOML. It then runs a bounded
controlled diagnostic and writes `NEW_DIRECTORY/record.json`, a version 1
checksummed envelope containing the source-record digest, bundle identity,
recipe, settings, step count and diagnostic components. The new directory must
not exist. No existing capture is overwritten.

This is a new diagnostic invocation, not a capture of the earlier smoke run.
It uses the Amber coordinate file's velocities rather than the smoke runner's
seeded velocity initialization. It accepts only fixed-cell Amber systems,
classical Ewald, unconstrained velocity Verlet and CSVR, without controls,
force capping or additional system modifiers. It runs at most 10,000 steps
and 128 atoms. Each snapshot is limited to 32 MiB and all snapshots together
to 128 MiB. It does not write trajectories or implement resume.

`gumol verify-diagnostic --attempt ATTEMPT_DIRECTORY --capture
NEW_DIRECTORY/record.json` checks the envelope checksum, the current recorded
files and executable, source identity and diagnostic component compatibility.
For an integrated capture, use the same command with `--capture
ATTEMPT_DIRECTORY/capture.json`; it additionally checks the completed record's
capture digest, step, clock and seeded initialization. The response includes
the SHA-256 of the exact completed `record.json`. Supply an independently
obtained digest with `--record-sha256 SHA256` to require a match. A trusted
external digest can bind the completed record and its integrated capture, but
the verifier cannot establish that the producer or runtime was honest. A
separate fresh diagnostic is not referenced by the original run record, so a
record digest does not authenticate that fresh diagnostic capture.
Both commands write one JSON result to stdout; errors return exit 3. Verification
establishes integrity and consistency only: the record, checksums and source
metadata are not authenticated and can be recomputed by someone who changes
them. The verifier does not reconstruct the in-memory session's source guarantee
or prove the saved state resulted from the claimed execution. Current file
checks are point-in-time checks, and runtime libraries are not identified.
Capture writes use a new directory, synced file, rename and directory sync;
filesystem and concurrent-writer behavior have not been independently validated.

## Export verified fixed-cell vectors

```bash
gumol verified-cell-series --analysis ANALYSIS_DIRECTORY \
  --record-sha256 SOURCE_RECORD_SHA256 \
  --analysis-record-sha256 ANALYSIS_RECORD_SHA256
```

This read-only command re-verifies the completed offline analysis and its
source using both independently supplied record digests, then emits one JSON
object containing the source identities and each recorded frame's step,
verified fixed-step time in ps, and in-plane cell vectors in Å. It accepts
only a finite positive fixed cell with each off-diagonal matrix component no
larger than `1e-10 Å` in magnitude; the original vectors are retained. Source
and analysis are checked
again after extraction; these sequential checks do not lock concurrent writers.
The command does not write an output file and the JSON is not an authenticated
attestation. The caller must preserve and independently trust the exact export
bytes and their digest.

For experimental variable-cell analysis, use the separate operation:

```bash
gumol verified-variable-cell-series --analysis ANALYSIS_DIRECTORY \
  --record-sha256 SOURCE_RECORD_SHA256 \
  --analysis-record-sha256 ANALYSIS_RECORD_SHA256
```

This requires a schema-4 offline analysis of an integrated version-5
experimental Amber capture. It verifies the captured per-frame cell trace,
the trajectory snapshot and source record before and after extraction. The
response uses `schema_version: 2`, operation `verified-variable-cell-series`,
detail version 2, `cell_mode: variable-orthorhombic`, and includes the exact
experimental execution profile and cell-trace policy. It returns in-plane
cell vectors in Å and schedule-derived times in ps. It does not write a file.
Logical errors use the same version-2 response with exit 3; general CLI
argument-parsing errors use the normal parser error contract.

For the larger smoke profile, use `verified-large-variable-cell-series` with
the same arguments. It accepts only the new profile and returns schema and
detail version 3; the previous operation continues to accept only the older
profile. The research utility `inspect_popc_smoke.py EXPORT --export-sha256
SHA256` checks the pinned version-3 export and reports cell areas without
assigning a membrane gate. Its optional `--leaflet-counts N N` values are
caller-supplied and do not establish membrane composition or leaflet identity.

These exports establish integrity and component consistency only. They are
unsigned; the caller must independently trust the exact record and export
bytes and their digests. Sequential checks do not prevent concurrent writers
from changing data between checks. The variable profile remains experimental
and is not evidence of valid pressure-coupled sampling.

The research adapter `research-results/20261030-sod3-cxcr4/screen_popc_verified.py`
can consume five distinct externally pinned fixed v1 or variable v2 exports
for the provisional POPC area calculation. A set cannot mix the two modes.
The adapter retains its schema-1 result for fixed exports and uses schema 2
with `cell_mode` for variable exports.
IDs, seeds, leaflet counts and equilibration times remain caller-supplied
claims, and the adapter cannot validate a membrane or production readiness.
Invoke it with `python3 research-results/20261030-sod3-cxcr4/screen_popc_verified.py
manifest.json`. The JSON manifest contains `schema_version: 1`,
`temperature_k`, `leaflet_lipid_counts`, and exactly five `replicas`. Each
replica contains `id`, `seed`, `equilibration_end_ps`, `cell_export` (a path
relative to the manifest), and the externally pinned `cell_export_sha256`.
The output reports the numeric screen separately from the study gate.
The experimental variable-cell capture is limited to 128 atoms and 10,000
steps: at the intended 2 fs step this is at most 20 ps. Its size limit and
unvalidated settings do not support the required POPC production replicas.

## Offline analysis of a controlled trajectory

```bash
gumol offline-analysis --attempt ATTEMPT_DIRECTORY \
  --selections selections.toml --output NEW_DIRECTORY
```

This command requires a completed `--capture-final` attempt with one recorded
TRR segment. It verifies the source record, snapshots, current executable,
capture and trajectory, reconstructs the Amber system from the recorded bytes,
and applies each checked TRR frame in recorded atom order to that system. Thus
selection resolution and topology-dependent observables use the reconstructed
Amber labels, masses and bonds, rather than the incomplete TRR topology. The
fixed-cell path uses the recorded fixed cell; experimental variable-cell
analysis checks each frame's orthorhombic cell against the captured per-frame
cell trace, applies it and records schema 4
with `cell_policy = "variable-positive-orthorhombic-per-frame-v1"`. Schema 4
requires `--accept-stored-coordinates` and does not support whole-molecule or
assembly reconstruction. TRR frame timestamps are checked within the
documented format tolerance; report times come from the verified fixed-step
schedule. The selections file's `timestep` is the MD timestep, not the frame
interval; it must match the recorded timestep to relative tolerance `1e-9`.
If the report's eight-decimal picosecond format cannot distinguish
successive sampled times, the command rejects the analysis.

The selections file uses the existing analysis format and defaults, including a
1 ns block if omitted. This command rejects unknown or misplaced fields and
requires selection and observable names to contain only ASCII letters, digits,
underscore, hyphen or period. It records the resolved atom indexes. RMSD and
RMSF use the first trajectory frame as their reference. Coordinates are used as
stored; molecules are not unwrapped. SASA does not account for periodic
occluders. To run RMSD, RMSF, Rg or SASA with those limitations, explicitly pass
`--accept-stored-coordinates`. This flag is an acknowledgement, not a check
that the coordinates are whole or that the SASA environment is appropriate.
Other observable definitions are the same as in the existing analysis engine.
All selections, topology, periodic handling and numerical methods still require
independent scientific review for the intended study.

For a single connected bonded molecule in a finite fixed orthorhombic cell,
`--whole-molecule-max-bond ANGSTROM` instead opts into frame-by-frame bonded
reconstruction before RMSD, RMSF and Rg. The supplied positive bond bound must
be strictly below half the shortest cell length. All requested selections must
refer to that one connected molecule; its full bonded component is reconstructed,
not just the selected atoms. The bound is a caller-supplied physical assumption,
not evidence that the topology is complete or that the actual bond images are
correct. Ambiguous, degenerate, over-bound or cycle-inconsistent frames fail the
analysis. This policy is incompatible with `--accept-stored-coordinates`, and
mixed requests containing distance, hydrogen-bond or SASA observables are
rejected; analyze those separately. Triclinic and continuous no-jump
reconstruction are not supported. The version 2 offline
record stores the policy, exact bound and molecule atom indexes; the report also
identifies the policy, bound and component. The verifier checks the annotation
against the record and checks the policy against each frame and the recorded
topology. The version 1 stored-coordinate format remains supported.

For an explicitly specified assembly of bonded components, pass
`--assembly-policy POLICY.json` to select version 3. The policy identifies a
root atom, one representative atom per molecule, a maximum bond length and a
connected graph of atom-pair links with explicit maximum separations. Bounds
are 16 lowercase hexadecimal digits containing the exact IEEE-754 binary64
bits for the value in Å. The [policy contract and example](ASSEMBLY_OFFLINE_PROVENANCE_DESIGN.md)
describe the required fields. Each member must contribute at least one atom to
the requested RMSD, RMSF or Rg observables; no selected atom may be outside the
members. The policy applies independently to each frame in a fixed orthorhombic
cell, and rejects invalid bounds, unsupported topologies, ambiguous links and
inconsistent cycles. Distance, hydrogen-bond and SASA observables cannot be
mixed with this policy. It cannot be combined with the stored-coordinate or
single-molecule flags. The caller must review the topology, members, links and
bounds; passing checks does not prove a biological assembly or association.

```bash
gumol offline-analysis --attempt ATTEMPT_DIRECTORY \
  --selections selections.toml --assembly-policy reviewed-policy.json \
  --output NEW_DIRECTORY
```

The exact policy bytes are limited to 1 MiB and copied to
`assembly-policy.json` in the analysis directory. A policy may specify at most
128 members and 512 links. Optional `--assembly-policy-sha256 SHA256` checks
an independently supplied digest of the exact bytes; JSON formatting changes
the digest even if the policy is semantically equivalent. The record stores
the snapshot identity, root, exact bounds, resolved member atoms and bonds,
and normalized links. The report annotation identifies the policy snapshot;
verification replays frame-level reconstruction checks but does not recompute
the observables. Continuous no-jump imaging and triclinic reconstruction are
not supported.

`NEW_DIRECTORY` must not exist and must be outside the source attempt. It
contains `selections.toml` and `trajectory.trr` snapshots, `analysis.txt`, and
a version 1, 2 or 3 `record.json` with the source record, capture, bundle, Amber and
snapshot hashes, frame count, selection indexes, coordinate policy and report
hash. The selections snapshot is limited to 1 MiB and the trajectory snapshot
to 128 MiB; at most 128 selections and 128 observables are accepted, and reports
over 128 MiB are rejected. The selections are chosen for this analysis and are not part of the
original run's input bundle. Optional `--record-sha256` and
`--selections-sha256` compare against independently supplied lowercase SHA-256
digests; a matching digest is only as trustworthy as the channel providing it.
Without those options, the hashes are consistency checks, not authentication.

The source run and local selection, policy (if present) and trajectory snapshots are rechecked
before completion. The report is
finalized and synced in a temporary file, then published without replacing an
existing file; a failed or interrupted analysis must not be treated as
completed, even if files remain. This relies on hard-link and sync support and
does not guard against concurrent modification or all filesystem failures.
The command returns one JSON object; errors return exit 3.
For a report operation that panics with a textual error, the JSON message
includes the operation context and available panic detail; diagnostics may
also appear on stderr. Non-text panic payloads retain the operation context.
If the analysis fails and persisting its failed record also fails, the JSON
message includes both errors. The record path in that message may be missing or
may still contain a `prepared` record; a visible `failed` record after a sync
error is not proof of durable publication.
The source run record is not changed. The existing `summarize_record.py` expects
an analysis output inside a run record and does not consume this separate
offline record; `summarize_trajectory.py` can read the report directly, without
checking this record's provenance.

`gumol verify-offline-analysis --analysis NEW_DIRECTORY` rechecks a completed
offline record, the recorded source attempt and capture, local snapshots,
resolved selections, report identity and finalization marker, and the report's
sample columns, steps, times and finite numerical values. Optional
`--record-sha256`, `--selections-sha256`, `--assembly-policy-sha256` (version 3)
and `--analysis-record-sha256` compare the source run record, selections
snapshot, policy snapshot and offline record against
independently obtained digests. The response reports which digests matched.
Verification checks file integrity and component consistency; it does not
recompute the report or prove that its values were produced by the stated
analysis. The stored paths must still resolve inside their original directories.
Analysis rechecks its source and local snapshots after publishing the report;
verification rechecks the source near the end and then rechecks the local
files. This requires additional source verification and trajectory I/O.
Neither command locks its source or output files. Changes after a file's last
check can still escape the running command; controlled tests demonstrate this
before completed-record publication and before verification returns. A later
verification rejected those persistent changes. Keep the source and analysis
files stable throughout execution and use, and verify again if they may have
changed. Rechecking cannot eliminate concurrent modification or
change-and-restore races, and does not produce an atomic snapshot.

If offline analysis fails or is interrupted before it returns a result, inspect the
authoritative `record.json` and run `verify-offline-analysis` with any
independently obtained pins. A missing, `prepared` or `failed` record is not a
completed analysis, even if `analysis.txt` or `record.json.tmp` exists. If the
completed record verifies, it can be used even when the original process did
not return normally; verification without an independent record pin remains a
consistency check, not authentication. If the command reported a directory-sync
failure, verification establishes current consistency but does not establish
that the record was durably published.

For an incomplete attempt, preserve its directory and retry the analysis from
the verified source using a **new** output directory outside the source
attempt. The command does not resume or overwrite an existing analysis. Verify
the new record and report before using them; if the source or supplied pins no
longer verify, investigate that change before retrying. Process-interruption
checks on one filesystem do not establish power-loss durability or protection
against concurrent writers.

## Send a completed trajectory to gumol-viz

Install `gumol-viz` from the separate `gumol-viz-engine` project and place its
executable on `PATH`, or pass its path using `--viz-executable PATH`. Configure
a `trajectory` output with an XYZ, PDB, or DCD extension, or a `PDB` output,
in the simulation TOML. After the run finishes, `--view` closes the output,
validates it with gumol-viz, and starts the interactive viewer:

```bash
gumol --view --view-play simulation.toml
gumol --view --view-output results.xyz --viz-executable /path/to/gumol-viz simulation.toml
gumol --view --view-screenshot frame.png --view-timeout 60 simulation.toml
gumol --view --view-output trajectory.dcd --view-topology structure.pdb simulation.toml
```

If more than one eligible trajectory is configured, `--view-output` must name
one of them. Relative output, topology, and screenshot paths use the process
working directory. DCD requires a matching topology when the viewer reports
that one is needed. Viewer validation and screenshots each have a 60 second
timeout, adjustable with `--view-timeout` (positive seconds). Screenshots need
a working graphical display and renderer. The interactive process is launched
without waiting for it to close; launch does not confirm rendering. Viewer
diagnostics go to stderr and the existing JSON stdout object remains unchanged.
Selection and discovery errors return exit 3; validation, launch and screenshot
errors return exit 4 with phase `viewer`.

Gumol exposes a non-interactive command-line contract intended for coding
agents, CI jobs, and workflow orchestrators. The traditional invocation remains
supported:

```bash
gumol simulation.toml
```

## Recommended workflow

Ordinary simulation inputs can opt into a completed-step constraint history
using `outputs = [{type = "Constraints", file = "constraints.jsonl", frequency = 1}]`
with hydrogen-bond-constrained MD. This output requires a new destination and
records unrounded geometry after integration, thermostat and controls. A
complete v1 history has a header, every consecutive step and one final end
record. `scripts/phase2.py verify-history FILE --expected-steps N` checks its
structure and bounds. `--validate` does not create or truncate this output.

The explicit `ExperimentalMolecularMonteCarlo` MD barostat requires matching
CSVR temperature, velocity Verlet, positive masses, an orthorhombic cell and
no MD controls or force capping. It is a development option with bounded
comparisons, not a validated membrane or production route. See
[the MD input guide](../doc/src/input/simulations/md.rst). Normal CLI JSON
serialization and exit-code rules apply. This option is not the bounded
`isolated-run --experimental-variable-cell` capture profile described above.

Validate before committing compute resources:

```bash
gumol --validate --output-format json simulation.toml
```

Validation constructs the system and simulation configuration and loads
referenced structures and potential files. It does not run dynamics, invoke the
radiation report, or open/truncate configured output or log destinations.
During validation, output types, positive frequencies, and custom template
syntax are checked, and duplicate simulation output destinations are rejected
before any output is opened. Output paths are relative to the process working
directory; symlinks and, on Unix, existing hard links are considered when
comparing destinations. Destination availability is checked when a run starts.
Before opening log or simulation output files, the simulation also rejects
collisions among configured log, simulation and ionization destinations, and
between those destinations and known input files such as the configuration,
structure, topology, potential, selection, CMAP, Monte Carlo molecule,
dosimetry and ionization dose files. Ionization paths are resolved relative to
the input file. The check reflects filesystem state at validation time; it
cannot prevent another process from changing paths before files are opened.
Negative step counts, non-finite numbers, invalid timestep bounds, and
out-of-range PKA indices are configuration errors (exit code 3).

Velocity-bearing structures read through Chemfiles are converted from
Chemfiles' Å/ps to Gumol's Å/fs; velocity-bearing trajectory outputs use the
reverse conversion. This corrects older behavior that omitted the factor of
1,000. See [the velocity compatibility note](GUIDE.md#chemfiles-velocity-units)
before reusing files written by earlier versions.

The anisotropic Berendsen integrator accepts the opt-in
`coupling = "semi-isotropic", scaling = "reference-linear"` for experimental
reference checks. The barostat `timestep` is a positive coupling time in MD
steps. The legacy scaling remains the default, and the existing constrained
pressure diagnostic gate still applies. See [the scaling audit](BERENDSEN_SCALING_AUDIT.md).

Perform a bounded smoke run without changing the input file:

```bash
gumol --steps 1 --no-radiation --output-format json simulation.toml
```

Run the requested workload:

```bash
gumol --output-format json simulation.toml
```

Add `--gpu` to request GPU acceleration. Inspect both `gpu_requested` and
`gpu_active` in the result because Gumol safely falls back to CPU when GPU
support is unavailable.

For benchmarks and GPU-required jobs, use `--require-gpu` instead. It implies
`--gpu`, rejects `--validate`, and exits with code 4 if CUDA initialization,
compatibility, a force calculation, or the requirement for at least one actual
GPU force calculation fails. It checks pair forces only. Real-space Wolf and
Ewald/PME Coulomb are a separate device path. Reciprocal space, bonded terms,
and the force cap stay on the CPU. `--require-gpu-coulomb` implies `--gpu` and
fails unless a Coulomb kernel ran.

## Stream contract

In JSON mode:

- stdout contains exactly one newline-terminated JSON object;
- human-readable logs and warnings go to stderr;
- `schema_version` is currently `3`;
- success and failure are primarily indicated by the process exit code.

Example validation result:

```json
{"schema_version":3,"status":"ok","operation":"validate","input":"simulation.toml","version":"0.1.0-abc1234","atoms":125,"steps":1000,"radiation":false}
```

Example run result:

```json
{"schema_version":3,"status":"ok","operation":"run","input":"simulation.toml","version":"0.1.0-abc1234","atoms":125,"steps":1,"radiation":false,"gpu_requested":true,"gpu_active":false,"gpu_force_calls":0,"gpu_fallback_calls":0,"gpu_errors":0,"gpu_coulomb_calls":0,"gpu_coulomb_fallback_calls":0,"gpu_coulomb_errors":0,"gpu_coulomb_active":false,"elapsed_ms":12,"completed_steps":1,"physical_time_fs":1.0,"cascade_report":null}
```

Example error result:

```json
{"schema_version":3,"status":"error","phase":"input","input":"missing.toml","message":"can not find 'missing.toml'","exit_code":3}
```

### Actual progress and cascade budgets

Run results add three fields within schema 2; existing fields are retained:

- `steps`: requested/resolved integration budget, including a `--steps` override.
- `completed_steps`: integration steps actually performed during this run.
- `physical_time_fs`: sum of the timesteps actually used; zero for a zero-step
  MD/cascade run, and `null` for Monte Carlo or minimization.
- `cascade_report`: `null` for other propagators; otherwise contains `completed`,
  `total_steps`, `physical_time_fs`, counts for `equilibration_steps`,
  `ballistic_steps`, `thermal_spike_steps`, `relaxation_steps`, and `frenkel_pairs`.

Cascades execute through the normal step loop. `--steps 0` prepares/finalizes
outputs and analysis but performs no integration or PKA injection. Positive
budgets can stop a cascade partway through its phases; this is successful bounded
execution, with `cascade_report.completed: false`. A cascade may also finish
before exhausting its budget. Consumers should use `completed_steps` for actual
work and `cascade_report.completed` for phase completion.

For compatibility with existing cascade inputs, TOML `nsteps = 0` resolves to
the sum of equilibration, maximum cascade, and relaxation phase budgets.
An explicit CLI `--steps 0` overrides that resolved budget. Other propagators
continue to interpret TOML zero as zero steps.

Each cascade output honors its own `frequency`; if omitted, it inherits
`cascade.output_frequency`. That cascade default may be zero to disable
periodic writes. Explicit per-output frequencies must be positive. Setup and
finish hooks still run, and cadence uses the global system step in all phases.

### Migration from schema 1

`gpu_active` now means `gpu_force_calls > 0`, not merely that a provider was
installed. A partially accelerated run can have both `gpu_active: true` and
nonzero fallbacks. Counters cover force-provider calls, including integrator
setup; they are not MD step counts. `gpu_fallback_calls` counts calls rejected
by an installed GPU provider; it stays zero when initialization/compatibility
prevented installation. `gpu_errors` counts CUDA errors during force calls,
not initial device setup errors. The error object retains its existing shape.

Use `--require-gpu` for an unambiguous GPU pair-force gate. Existing consumers
must accept schema 2 explicitly before relying on the changed `gpu_active`
meaning. Command-line parsing errors use exit code 2; in JSON mode they now
emit the same single error-object shape with `phase: "arguments"` and an empty
`input` (the arguments have not been successfully parsed). Text-mode argument
errors and explicit `--help`/`--version` retain Clap's normal presentation.

### Migration from schema 2

Run results add four Coulomb fields. Validation and error objects move to
schema 3 without those fields. `gpu_coulomb_active` means `gpu_coulomb_calls > 0`.
`gpu_coulomb_fallback_calls` counts Coulomb evaluations that stayed on the CPU
after a GPU provider was installed, including triclinic cells and solvers with
no device kernel. It stays zero when no Coulomb potential is present.
`gpu_coulomb_errors` counts CUDA errors during a Coulomb call. `--require-gpu`
still succeeds when pair forces ran on the device and Coulomb stayed on the
host. `--require-gpu-coulomb` implies `--gpu`, rejects `--validate`, and exits
4 with `phase: "execution"` when the binary has no CUDA, no Coulomb kernel
completed, or a CUDA error occurred. The message names that missing piece.
Existing consumers must accept schema 3 before reading the Coulomb fields.

## Exit codes

| Code | Meaning |
|------|---------|
| `0` | Validation or simulation completed successfully |
| `2` | Invalid command-line arguments (generated by Clap) |
| `3` | Input/configuration/structure validation failed |
| `4` | Radiation, simulation, or required GPU execution failed |

Write and final flush errors from the built-in text outputs, and PDB write
errors, return exit code 4 with phase `simulation`. A failure may leave a
partial output file. Custom output evaluation failures, including an
out-of-range atom index, also fail the simulation rather than emit a value.

Agents should treat any other nonzero code as an unexpected process or platform
failure.

## Options useful to agents

| Option | Purpose |
|--------|---------|
| `--validate` | Check configuration and referenced inputs without executing |
| `--output-format json` | Emit the versioned machine-readable status object |
| `--steps N` | Override TOML `nsteps` for bounded runs |
| `--no-radiation` | Skip the optional pre-run radiation report |
| `--gpu` | Request GPU acceleration, with safe CPU fallback |
| `--require-gpu` | Require actual GPU pair-force execution; fail on fallback |
| `--require-gpu-coulomb` | Require a real-space Coulomb kernel on the device |
| `--quiet` | Suppress informational logs; errors remain on stderr |

Use an orchestrator-level timeout for resource control. Gumol does not prompt
for input, so stdin can be closed in unattended environments.

## Structure tools

`gumol pdb` reads a residue-faithful PDB, writes one, or builds an extended
peptide. These commands stand on their own. A simulation that omits
`pdb_reader` still loads through Chemfiles, and Amber `prmtop` input is
unchanged.

```bash
gumol pdb validate --output-format json structure.pdb
gumol pdb write --structure structure.pdb --output copy.pdb --output-format json
gumol pdb peptide --sequence ACDEF --conformation extended \
  --output peptide.pdb --output-format json
```

`--output-format` and `--quiet` may sit before or after `pdb`. `--validate` on
`pdb write` and `pdb peptide` checks the structure and does not create or
truncate `--output` or `--topology-json`.

Tool JSON is a separate contract from simulation JSON:

- stdout is still exactly one JSON object, and logs stay on stderr;
- `schema_version` is `1` and `family` is `tools`;
- simulation results stay on schema 3 and do not carry `family`.

A successful read reports `atoms`, `residues`, `chains`, `models`,
`alt_loc_dropped`, `gaps`, `standard_residues`, `solvent_residues`,
`other_residues`, `bonds`, `bond_source` (`conect` or `residue-library`),
`has_cryst1`, and `elapsed_ms`. The operation is `pdb-validate`, `pdb-write`,
or `pdb-peptide`. A peptide result also includes `sequence`, `conformation`,
and `side_chains` (`cb_only`).

```json
{"schema_version":1,"family":"tools","status":"error","phase":"input","input":"broken.pdb","message":"line 1: truncated ATOM line","exit_code":3}
```

Exit codes match the simulation contract: 2 for arguments, 3 for a bad
structure or sequence, 4 when a requested write fails. Argument errors for a
command line that contains `pdb` use the tool object above, including an empty
`input` when parsing fails before the file is known.

A system can select the same reader without leaving the simulation command:

```toml
[[systems]]
file = "structure.pdb"
pdb_reader = "native"
```

`pdb_reader` must be `native`, and the file must end in `.pdb`. Omit the key
to keep Chemfiles. When both `CRYST1` and `cell` are present, `cell` wins.

## CMAP

`gumol cmap check` evaluates a backbone \((\phi, \psi)\) correction on a PDB read
with the native reader. It is off unless this command, or a `[[cmap]]` block,
requests it. Amber `prmtop` input keeps its Fourier dihedrals and does not
gain a CMAP term. The correction is part of the dihedral energy. This command
does not change the simulation schema.

```bash
gumol cmap check \
  --structure peptide.pdb \
  --grid data/advanced/cmap/example.dat \
  --output-format json
```

`--output-format` and `--quiet` may sit before or after `cmap`. `--validate`
loads the structure and the grid, returns the residue counts, and does not
create or truncate `--output` or `--view`. On a validate run, `energy_kj_mol`
and `max_force_relative_error` are `null`.

A successful check reports `mapped_residues`, `skipped_residues`,
`energy_kj_mol`, and `max_force_relative_error`. The family is
`advanced-radiation`, `schema_version` is 1, and the operation is `cmap-check`.
Chain ends, gaps, and residues missing N, CA, or C are counted in
`skipped_residues`. The command exits 4 when the analytic Cartesian forces
disagree with a central difference of the CMAP energy by more than \(10^{-4}\).

```json
{"schema_version":1,"family":"advanced-radiation","status":"error","phase":"input","input":"peptide.pdb","message":"CMAP grid steps must be positive","exit_code":3}
```

`--output` writes a `.cmap.json` sidecar with `chain`, `sequence`, `phi_deg`,
`psi_deg`, and `energy_kj_mol` for each mapped residue. `--view` writes a PDB
whose B-factor is that residue's CMAP energy in kJ/mol. The structure PDB
itself is left unchanged.

A simulation can request the same correction:

```toml
[[systems]]
file = "peptide.pdb"
pdb_reader = "native"

[[cmap]]
grid = "maps/protein.dat"
```

A second `[[cmap]]` entry may set `chain` or `residue_name`. The more specific
entry wins. `[[cmap]]` without `pdb_reader = "native"` is exit 3. The shipped
`data/advanced/cmap/example.dat` is a synthetic surface for tests, not a
CHARMM or Amber parameter file.

## Dose

`gumol dose compute` integrates a spectrum against a pinned mass-stopping-power
table. It does not replace `[radiation]` or `estimated_dose_rate_gy_per_day`.
The family is `advanced-radiation`, `schema_version` is 1, and the operation
is `dose-compute`. `assurance` is `reference-checked` only when the built-in
NIST PSTAR water table matches `data/advanced/dose/tables.lock.toml`.
`--table` is always `user-table`. `--estimator exploratory` with `--preset`
calls the legacy estimator and is `exploratory`.

```bash
gumol dose compute \
  --spectrum data/advanced/dose/spectra/monoenergetic_proton.toml \
  --material water \
  --output-format json
gumol dose compare --output-format json
```

`--material` must be `water` in this phase. `--quadrature` defaults to 200 and
values below 20 are exit 3. `--equivalent` adds `equivalent_dose_rate_sv_per_day`
from the ICRP 60 quality factor; otherwise that field is null.
`--validate` parses the spectrum and checks the lock, writes nothing, and
returns null dose fields. A lock mismatch is exit 4 even under `--validate`.
`--output` writes `.dose.json`, which is the stdout object plus
`spectrum_sha256`, `integral_relative_remainder`, `citations`, and, when
`--attestation` was passed, `attestation_sha256`. The binary stores that hash
and does not decide that a signature is valid.

`gumol dose compare` runs the shipped hand-integrated fixture. Exit 4 if
`failures` is not zero. `dose compare --validate` only checks that each
built-in table matches `tables.lock.toml` and does not integrate.

A simulation may add `[dosimetry]` without removing `[radiation]`. The pre-run
log keeps the exploratory `dose_rate_gy_per_day` line and adds a
`dosimetry assurance=...` line. The simulation result stays schema 3 and gains
a `dosimetry` object only when that block is present.

## Ionize

`gumol ionize` fires one or more tracks through a native PDB structure and
lists direct ionizations on non-solvent atoms. It does not move atoms, delete
atoms, or break bonds. Direct counts and indirect water-radiolysis yields stay
in separate objects and are not added into one damage total. The family is
`advanced-radiation`, `schema_version` is 1, and the operation is `ionize`.

```bash
gumol ionize \
  --structure protein.pdb \
  --particle proton \
  --energy-mev 10 \
  --seed 7 \
  --report protein.ionization.json \
  --view protein.view.pdb \
  --track protein.track.json \
  --output-format json
```

`--particle` is `proton`, `alpha`, `electron`, or `gamma`. `--w-ev` defaults to
30 and `--radius` defaults to 3 Å. `--events` defaults to 1. `--seed` is
required unless `--deterministic` is set. A zero or non-finite `--direction`
is exit 3. A negative or non-finite `--energy-mev` is exit 4. A missing
structure is exit 3. `--validate` parses the PDB and the flags, writes
nothing, and returns `direct` and `indirect` as null.

Counts use λ = deposited eV / W on each segment midpoint. Stochastic runs name
`rng` as `rand::StdRng` (`rand` 0.8 ChaCha12, seeded with `seed_from_u64`).
Segment counts are Poisson. Each ionization samples one non-solvent atom
inside the radius, with replacement, weighted by atomic number. Solvent
residues `HOH`, `WAT`, and `SOL` are not direct targets; their deposited
energy still feeds the indirect column. `--deterministic` sets the count to
`round(λ)` (half away from zero), picks the largest atomic number, and breaks
ties toward the smaller PDB serial. It uses no random numbers. The same seed
repeats the same `hits` array.

Atom names `N`, `CA`, `C`, and `O` are `backbone`. Every other assigned atom
is `side_chain`. A residue does not need a full backbone quartet. Hits with
no protein atom in the radius increment `direct.unassigned` and do not invent
a residue. `direct.ionizations` is `backbone + side_chain`.

The indirect object is the existing `WaterRadiolysis` yield on the same
tracks. Its `model` is `water-radiolysis-g-value`. `--no-indirect` leaves
`indirect` null and does not call that function. `--dose` copies
`absorbed_dose_rate_gy_per_day` and `assurance` into `dose_assurance`. It
does not recompute the dose. Without `--dose`, `dose_assurance` is null.

`--report` writes `.ionization.json`: the stdout object plus `hits` and
`charge_deltas`. Each hit has `event`, `atom_serial`, `atom_name`,
`residue_name`, `chain`, `sequence`, `x`, `y`, `z`, `energy_ev`, and
`class`. `charge_delta` is the number of direct hits on that atom.
`--track` writes `.track.json` with segment midpoints
(`event`, `x`, `y`, `z`, `deposited_ev`, `let_kev_per_um`).

`--view` writes a structure PDB with the same coordinates and residue
columns. Occupancy is 1. B-factors are 0 (no event), 2 (side chain), or 3
(backbone). The larger code wins. Input B-factors are not copied. Code 1 is
reserved for an unclassified ionization; this command always classifies.
`--apply-charges` requires `--charged-pdb` and writes a structure PDB whose
particle charge is the input charge plus the hit count. An integer formal
charge from 1 to 9 is also written in PDB columns 79–80 (`2+`, `1-`). The
input file is not modified.

A simulation may add `[ionization]` with `structure_from_system = true` and
`pdb_reader = "native"`. The block runs once before the propagator. Charges
enter the running system only when `apply_charges = true` (default false).
A run without the block is unchanged. `--validate` on that simulation does
not create the report, view, track, or charged PDB.
## Named hydrogen-bond occupancy

An `Analysis` output can measure the geometric occupancy of an explicitly
chosen bond. In its selection file, add an observable such as:

```toml
[[observable]]
name = "example-bond"
kind = "hbond_occupancy"
donor = 10
hydrogen = 11
acceptor = 24
```

These are zero-based system atom indices, and the example numbers are not a
study selection. The donor must be N, O or S bonded to H, the acceptor must be
N, O or S, and the donor and acceptor may not be one or two bonds apart. The
topology and indices are checked against the system during `--validate` and
before opening the analysis output. These checks do **not** determine chemical
donor or acceptor suitability; review each triplet and its model-specific atom
mapping. The calculation assumes a fixed topology.

Each sampled frame contains `1` when the minimum-image donor–acceptor distance
is at most 3.5 Å and the donor–hydrogen–acceptor angle is at least 120 degrees,
and `0` otherwise. The final `# hbond_occupancy` line identifies the triplet,
number of present frames, number sampled, and their ratio; zero samples produce
`NA`. Block means for this column are sampled-frame fractions. Frames are
equally weighted, and no equilibration period is excluded automatically. Use a
predeclared sampling schedule and analysis window; these values are not an
uncertainty estimate. Independent comparison and chemical validation remain
required before using the metric for the study.

Completed analysis output finalization writes `# gumol analysis end` as the
last line. This marker does not establish that the requested simulation length
was reached or that the output was durably stored. Check the run status and
provenance separately. Analysis reports written before this marker was added
do not contain it.

## Physical time in trajectory outputs

For molecular dynamics and cascade runs, GRO, XTC and TRR trajectory frames
now contain the accumulated physical time in picoseconds. Adaptive steps use
the duration actually applied to each step. Analysis reports use the same
physical clock rather than multiplying the step number by a fixed timestep.
When starting a new CLI run from a structure file, its initial configuration is
the zero of this run's clock; this does not restore the time, integrator state,
random state or step counter of an earlier run. Restart fidelity remains an
open production requirement. Older trajectory files produced without frame
times are not repaired by this change.

Monte Carlo and minimization have no physical clock. Configuration validation
rejects `Analysis` outputs and GRO/XTC/TRR trajectory outputs for these
propagators; use a time-free trajectory format for coordinate snapshots. At the
library level, an existing system with a nonzero step and unknown time is not
assigned a guessed time; a caller with a verified origin may set
`System::set_simulation_time_fs`. Format precision, other trajectory formats,
checkpoint restoration and long adaptive runs need separate validation.
