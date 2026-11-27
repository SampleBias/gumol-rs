# Phase 5 local execution and recovery contract v1

Phase 5 opens with a Linux engineering runner for Amber systems. The runner expands the approved Phase 1 matrix, executes a selected cell with explicit engineering settings, and publishes each segment in a new private attempt directory. The Phase 4 local-only direction carries forward. The original study acceptance criteria remain in the [Phase 5 tracker](phase-05-execution-and-recovery.md). [Runner](../../scripts/study_attempt.py) · [Native worker](../../examples/study_segment.rs)

## Cells, settings and identities

- The Phase 1 CSV provides 16 pilot and 80 screen rows. The planner joins each row to the manifest by construct, temperature and replicate, regenerates the two Phase 1 seeds and collision counters, and checks screen coverage. Stage is part of the cell identity. The cell ID includes the manifest and CSV digests. The five integers in the draft TOML identify the replicate when joining to the approved CSV. [Planning matrix](study-matrix-v0.1.csv) · [Seed algorithm](phase-01-working-protocol-v0.2.md)
- Each engineering specification declares its source cell, actual topology, coordinates, selections, execution temperature, ensemble, backend, step budget, frame cadence, wall deadline, virtual-address limit and per-file limit. Each file and the worker executable has a SHA-256 pin. The specification digest binds the run parameters across segments. A new attempt name identifies an execution or retry. Selections are retained for later analysis. The native worker records temperature, volume and constraint error at each step, plus proposal outcomes and random variates when pressure is active.
- The engineering profiles use an orthorhombic Amber box with each edge longer than 20 Å, hydrogen-bond and rigid-water constraints, velocity Verlet, a seeded Boltzmann initializer and seeded CSVR with 100 fs relaxation. The default profile uses 1 fs steps for fixed-cell NVT and molecular NPT. For fixed-cell NVT, explicitly selecting `--timestep-fs 2` writes the separate `phase5-engineering-nvt-2fs-v1` profile and applies CSVR over 50 steps. The integrator timestep and thermostat relaxation are checked against their saved bits on verification. Both ensembles use order-six PME with 0.5 Å target spacing, accuracy 10⁻⁹, a 10 Å cutoff, unshifted LJ and analytical dispersion correction. NPT adds the Phase 2 semi-isotropic molecular Monte Carlo barostat at 1 bar, proposal magnitude 100 Å³ and interval four. The separate engineering barostat seed uses the first eight bytes, big endian, of the SHA-256 digest of the runner's canonical JSON array containing the cell ID and `engineering-barostat`. All stream values are collision-checked. Study production, temperature ramps, changing controls within a run, and other integrators require separate qualification.
- The CPU force, energy and virial calculations traverse bonded terms in atom-index order. Spatial neighbor pairs are also sorted by atom index, so rebuilding cells at a restart preserves the order of active pairs. For neighbor-list energies and virials, parallel workers evaluate bounded batches of pair terms and sum all terms in the same atom order as a single thread. Rebuilding the list can add zero-contribution skin pairs without regrouping active terms. Earlier multi-threaded results can differ in their last bits. CPU segments use one Rayon thread. A strict-GPU request requires a worker compiled with PME and GPU support. Both device channels must advance every integrated step with zero fallback and error counters. Source, executable and library hashes identify the tested build. The native receipt records build features, Gumol version and Linux file-backed shared libraries observed at completion. The supervisor records the host CPU, platform, relevant environment, its own source and interpreter identities, elapsed wall time and child peak resident memory. Dependencies or drivers supplied outside the recorded files remain part of the host trust assumption.

## Publication and recovery

Each invocation starts by exclusively creating an attempt directory with mode 0700. The supervisor copies the specification, matrix, study manifest, executable and actual inputs to fresh names, syncs the copies, and checks their bytes against the supplied pins. The native process consumes these copies and computes its control binding from the exact retained JSON. Original files may be replaced after snapshotting. A replacement during the copy must produce the pinned bytes to pass. The worker and supervisor share an advisory lock, so reconciliation waits for both writers to exit. Use a trusted executable and an operator-controlled directory and parent. Another process with the same identity or elevated privileges can change permissions, records and hashes. An independently held terminal digest supplies the trust anchor for later integrity checks. Hashes alone provide neither authentication nor an atomic multi-file snapshot.

Each segment starts immediately after its parent step. Each endpoint must fall on the common frame cadence. The worker closes and syncs a fresh TRR and reads back frame count, atom count, positions, velocities, cell lengths, step and time. It writes an exclusive checksummed checkpoint. The supervisor verifies the full step series, checkpoint envelope and boundary, snapshot identities and artifact hashes. It publishes the completion record with same-directory replacement and file and directory sync. The successful command returns the terminal record digest after synchronization. If synchronization fails after replacement, the file may still be visible. Treat a success receipt retained outside the attempt as the publication evidence. The engineering tests cover observed filesystem behavior and simulated errors. Device power loss and storage-service guarantees require deployment tests.

NVT checkpoints store fixed-cell phase space, exact physical clock, constrained velocity-Verlet accelerations and target binding, and the CSVR random stream. NPT uses the existing variable-cell checkpoint and also restores molecular-barostat state and proposal counters. Resume creates a new segment, validates the pinned parent, restores the state and continues the integrator without reinitializing velocities or applying another setup projection. The child binds the previous record digest and checkpoint digest. Resume checks the parent host and the observed device, build and shared libraries. The archived TRRs contain the new scheduled frames at physical time `step × timestep_fs`. Native readback verifies the time in picoseconds at TRR float or double precision. At very long times a single-precision TRR timestamp may represent several steps. The exact step index and double-precision checkpoint clock are checked separately. Supply the complete ordered chain and the independently retained terminal pin to certify completion of a multi-segment run.

A failed or interrupted attempt never supplies a resume boundary. Failures retain the stage, diagnostic message, available child status and hashes of partial output. After a supervisor disappears, `reconcile` can mark an abandoned prepared or running attempt interrupted once the lock is free. A crash before the first record or a storage failure that prevents recording the failure leaves an unverified directory. Retry with a new name from the last successfully published checkpoint. Preserve failed attempts for diagnosis.

## Local commands

For a segment on the 96 GB RTX PRO 6000, build the worker with `--features pme,gpu-coulomb-neighbors` and add `--backend strict-gpu --target-host rtx-pro-6000` to the specification command. This opt-in version 2 specification binds the target to the checkpoint controls and selects four Rayon threads. The worker checks the GPU model, available device count, installed memory and CUDA compute capability before admitting the bound atom count. Each completed segment records these values and its observed thread count. Version 1 specifications retain their original controls. [Phase 7 host qualification](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md)

From the repository root, build the worker and inspect the matrix.

```sh
cargo build --locked --offline --release -p gumol --example study_segment --features pme
worker=$(realpath "${CARGO_TARGET_DIR:-target}/release/examples/study_segment")
python3 -B scripts/study_attempt.py plan "$worker" examples/study_panel_draft.toml
```

The following reproduces the reference engineering configuration. It uses the Phase 4 topology and fixed-cell coordinates that passed CPU readback. It explicitly selects 50 K and two steps from the source cell assigned to the physiological screen. These settings exercise recovery only. Run in a fresh scratch directory on a local filesystem that supports file and directory sync, advisory locks, hard links and atomic same-directory rename.

```sh
work=$(mktemp -d)
model=research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/membranes
tar -xJf "$model/reference.tar.xz" -C "$work" --wildcards 'CXCR4_reference-41001/*'
xz -dc "$model/conditioned/CXCR4_reference-41001/conditioned.inpcrd.xz" > "$work/conditioned.inpcrd"
pkg=$work/CXCR4_reference-41001
python3 -B scripts/study_attempt.py specification "$worker" examples/study_panel_draft.toml \
    "$pkg/system.prmtop" "$work/conditioned.inpcrd" "$pkg/tm-amber-indices.txt" \
    --stage screen --protein CXCR4_reference --condition physiologic --replicate-seed 1 \
    --ensemble nvt --backend cpu --temperature-k 50 --frame-every 1 --total-steps 2 \
    --wall-seconds 900 --address-space-mib 16000 --file-limit-mib 1600 > "$work/spec.json"
python3 -B scripts/phase5_membrane_preflight.py "$work/spec.json" --model-start 41001 > "$work/model-binding.json"
pin=$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["spec_sha256"])' "$work/model-binding.json")
python3 -B scripts/phase5_recovery_probe.py "$worker" "$work/spec.json" "$work/live" "$work/backup" \
    --spec-sha256 "$pin" --splits 1
```

The membrane preflight matches the construct named in the specification and its explicit Phase 4 coordinate seed to the archived topology, conditioned coordinates and transmembrane selection. Seeds 41001 and 41002 share a topology within each construct. Their conditioned coordinate hashes distinguish them. The model binding records the specification digest and the Phase 4 evidence digests, so it can also be checked on a restored specification after the original input paths are gone. The runner checks the bytes of its input snapshots against those specification pins. [Prepared-model preflight](../../scripts/phase5_membrane_preflight.py)

The probe runs each segment in a separate process, verifies their chain, runs the uninterrupted control and compares concatenated TRR bytes, every sample and final checkpoint bytes exactly. It syncs a local backup, restores the segments preceding the final boundary, and uses the pinned parent to generate a new final segment. It compares that segment with the original, then restores the archived final segment and verifies the complete original chain. The pin in the example is calculated locally. Operational use requires an independent means of retaining the expected digest.

The 2 fs control can be reproduced using the portable water fixture. To exercise the thermal condition, use `--condition thermal --temperature-k 330` in a fresh directory.

```sh
work=$(mktemp -d)
tar -xJf tests/data/phase5-recovery/water.tar.xz -C "$work"
python3 -B scripts/study_attempt.py specification "$worker" "$work/water.toml" \
    "$work/tip3p.prmtop" "$work/water.inpcrd" "$work/water-selection.txt" --matrix "$work/matrix.csv" \
    --stage screen --protein recovery_water --condition physiologic --replicate-seed 1 \
    --ensemble nvt --backend cpu --temperature-k 310.15 --timestep-fs 2 --frame-every 4 --total-steps 48 \
    --wall-seconds 900 --address-space-mib 6500 --file-limit-mib 300 > "$work/spec.json"
pin=$(sha256sum "$work/spec.json" | cut -d' ' -f1)
python3 -B scripts/phase5_recovery_probe.py "$worker" "$work/spec.json" "$work/live" "$work/backup" \
    --spec-sha256 "$pin" --splits 12 36
```

To advance from a backup after losing the original inputs, use `resume WORKER RESTORED_PARENT NEW_ATTEMPT --parent-sha256 PIN --end STEP`. The supervisor obtains the specification digest from the pinned parent record and reads the matrix, study definition, coordinates and other inputs from the restored directory. Use the worker whose digest the original specification records. The original host and runtime checks apply. The returned digest identifies the new child. Pass the restored prefix and new child to `verify-chain` to establish the new terminal boundary.

For routine execution, `run WORKER SPEC ATTEMPT --spec-sha256 PIN --end STEP` publishes one segment. Add `--parent DIRECTORY --parent-sha256 PIN` to resume. Use `verify-chain WORKER FIRST [NEXT ...] --record-sha256 TERMINAL_PIN` in a separate process. Use `replay WORKER ORIGINAL NEW --record-sha256 PIN` to reproduce a segment entirely from its retained inputs, supplying the original parent and its pin for a continuation. Use `verify-failure DIRECTORY --record-sha256 PIN` to recheck a terminal failure. These commands return a single JSON result on stdout and exit nonzero on error. The runner lives alongside the existing diagnostic CLI and uses separate schemas.

## Transfer and restore a published chain

Supply the terminal record SHA-256 retained from the successful attempt and list the source segments in chronological order. The destination must be new. The following example uses a two-segment run. [Backup tool](../../scripts/study_backup.py)

```sh
python3 -B scripts/study_backup.py create "$backup" "$first" "$second" --record-sha256 "$terminal_pin"
python3 -B scripts/study_backup.py verify "$backup" --record-sha256 "$terminal_pin"
python3 -B scripts/study_backup.py restore "$backup" "$restored" --record-sha256 "$terminal_pin"
python3 -B scripts/study_attempt.py verify-chain "$worker" "$restored/segment-1" "$restored/segment-2" \
    --record-sha256 "$terminal_pin"
```

The first three commands need Python 3 on Linux and the repository scripts. They read the pinned records and artifact bytes without executing the archived worker. The last command uses the matching native worker to verify the matrix, physical clock, samples, trajectory and checkpoint. `resume` can then continue a restored prefix using the prefix's own pin. A prefix retains its actual end step and reports `run_complete: false`. A failed attempt can be transferred separately and checked with `verify-failure` using its failure-record digest.

The backup writer syncs the files, segment directories and destination parent and publishes `chain.json` last. A copy interrupted before publication has no manifest. Retry in a fresh destination. A final directory-sync error can leave the manifest visible. The successful command receipt records the completed sync, and a later verification checks the currently readable bytes. Deployment still requires storage-specific durability evidence, independent custody of the expected pin and access from another machine.

The water regressions use a 342-atom Phase 2 TIP3P fixture with an explicitly enlarged 32 Å cell for the 10 Å cutoff. The fixture is a numerical recovery control. The pressure probe crosses proposal boundaries and compares accepted and rejected decisions. [Fixture](../../tests/data/phase5-recovery/water.tar.xz) · [Fault and continuity tests](../../scripts/test_study_attempt.py) · [Recorded local results](../../research-results/20261030-sod3-cxcr4/gates/20261123/phase-05-recovery/README.md)
