# Phase 7 — Pilots and capacity

The receptor-bound membrane criteria now have a prospective engineering freeze. Both model families still await release for scientific pilots. [Current model decisions](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md)

**Local engineering closed on 25 November 2026.** The user selected local engineering closeout with the scientific gates open. Zero of 16 planned one-nanosecond pilots qualify. Pilot execution awaits acceptance of Phases 1–6 for the pilot scope. The intended-host benchmark, allocation and resource-budget decision remain open. [Dated closeout and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/LOCAL_CLOSEOUT.md) · [Phase index](README.md)

Pilots test readiness under a reviewed protocol. They are not production
candidate comparisons and do not by themselves establish adequate sampling.

## Trajectory storage projection

On 25 November 2026 Codex sized the proposed runs against the Phase 1 matrix and the archived full-system atom counts at revision `51e13f1`. The calculation uses the proposed 2 fs step, one frame every 10 ps starting at 10 ps, and the Phase 5 writer's single-precision periodic TRR with positions and velocities. It checks the SHA-256 of the matrix and both model inventories before reporting. [Planning criteria](phase-01-approval-v0.3.md) · [Rust planner and tests](../../examples/study_capacity.rs)

| Planned work | Replicas | Simulated ns | Steps | Saved frames | TRR bytes, one copy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pilots | 16 | 16 | 8,000,000 | 1,600 | 11,068,713,600 |
| Screen | 80 | 1,600 | 800,000,000 | 160,000 | 1,106,801,280,000 |

Each eligible construct also has a conditional estimate for extending its ten screen replicas from 20 to 100 ns. At most one lead per family can continue. Two leads would add 1,600 ns and at most 1,106,891,520,000 trajectory bytes across the eligible pairs. Preparation, equilibration, logs, checkpoints, failed attempts, backup copies, analysis scratch space and filesystem overhead require separate allowances. Sustained throughput and wall time still require measurements on the intended host. [Lead continuation rule](phase-01-working-protocol-v0.2.md)

The four retained E343D engineering segments each contain one 266,962-atom frame and occupy 6,407,208 bytes, matching the projection of `120 + 24 × atoms` bytes per frame. These files came from the Phase 5 CPU recovery checks. [Archive identity](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-05-recovery/deployment-restore.json) · [Frame identities and readback](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/primary-reference.json)

From the repository root, generate the JSON breakdown by construct or run its regression checks.

```sh
cargo run --locked --offline --release -p gumol --example study_capacity
cargo test --locked --offline --release -p gumol --example study_capacity
```

### Full-panel local storage and recovery check, 27 November

The local disk test wrote one synthetic trajectory for each of the 16 planned replicas, using the four archived atom counts. It saved 100 frames per file at the planned steps from 5,000 to 500,000. Each file was copied to backup, restored and reopened. The first pass recovered all 1,600 frames and measured **11,068,713,600 logical bytes per copy**, exactly the projection. The largest replica occupied 742,879,200 bytes. Processing replicas one at a time required at most 2,228,637,600 logical trajectory bytes for live, backup and restore together. These figures cover positions, velocities, cell and frame headers. Checkpoints, logs, filesystem overhead and other retained files need separate space. [First measurement](../../research-results/20261030-sod3-cxcr4/gates/20261127/phase-07-capacity/pilot-io-first.json)

A second full pass regenerated the fixtures from the matrix seeds. All 16 file digests matched the first pass. After restore, every one of the **2,767,130,400 position and velocity components** matched the expected single-precision TRR value exactly. The native reader checked the cell, step and time of every frame. Across the panel, backup copying, hashing and file synchronization took 67.49 seconds. The restore copy took 97.41 seconds, followed by 110.91 seconds to hash and inspect the restored files. [Second measurement and per-replica timings](../../research-results/20261030-sod3-cxcr4/gates/20261127/phase-07-capacity/pilot-io-verified.json)

The pilot readout now reports completion of the 1 ns schedule separately from completion of the submitted job. A repeat of the 342-atom water control exercised the normal worker, restart, backup, restore and monitor. The readout reported 20 ps, two frames and incomplete pilot coverage. All 10,000 step samples, both trajectory frames and the final checkpoint were byte-identical to a fresh uninterrupted run. Worker time for the two segments totaled 220.47 seconds, compared with 300.27 seconds in the previous local run. These are observations of the water fixture under uncontrolled host load. [Repeat and continuous-control digests](../../research-results/20261030-sod3-cxcr4/gates/20261127/phase-07-capacity/water-repeat.json) · [Earlier water control](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/water-cadence-control.json)

To repeat the storage measurement, supply a scratch directory on the filesystem being measured. The planner removes each temporary replica after verification and writes its report to stdout. The run used a local Btrfs SSD with Zstandard compression at level 3, uncontrolled page-cache state and some overlap with the CPU water control. Copies used ordinary reads and writes with file synchronization. The clocks measure local file operations, generation and verification. [Measurement code](../../examples/study_capacity/pilot_io.rs)

```sh
cargo run --locked --offline --release -p gumol --example study_capacity -- --measure-pilot-io "$scratch"
python3 -B research-results/20261030-sod3-cxcr4/gates/20261127/phase-07-capacity/check_measurements.py
```

The water repeat used the repository's Amber fixture and its embedded matrix, screen row `recovery_water`, physiologic condition, replicate 1, thermostat target 303.15 K, one CPU thread and fixed-cell NVT. The specification used 2 fs, 10,000 steps and output every 5,000 steps. The two sample logs added 1,520,236 bytes to this fixture's retention requirement. A study-GPU allowance needs measurements with the device counters enabled. [Fixture](../../tests/data/phase5-recovery/water.tar.xz) · [Benchmark runner](../../scripts/phase7_sustained_benchmark.py)

Nine Rust tests and five Python monitor and backup tests passed. The Rust readback regression rejected a finite coordinate with an incorrect value. A separate check rejected a changed per-replica digest in the repeated panel. For the Rust development checks, run

```sh
cargo test --locked --offline --release -p gumol --features pme --example study_capacity --example study_segment
cargo clippy --locked --offline --release -p gumol --features pme --example study_capacity --example study_segment -- -D warnings
```

## E343D checkpoint and recovery costs

On 25 November 2026 Codex measured the two archived 266,962-atom E343D CPU chains. Each has two segments and four 2 fs steps. The inventory tool rechecks the terminal pins, lineage and artifact identities with the Phase 5 verifier. It counts logical file bytes including both attempt records and the chain manifest. The failed parent check retained another 95,120,568 bytes before propagation. A failure later in a run can retain different artifacts. [Per-file inventory and original worker measurements](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/recovery-inventory.json)

| Engineering chain | Uncompressed backup bytes | Restore and verify while copying | Subsequent verification |
| --- | ---: | ---: | ---: |
| 310.15 K | 359,236,260 | 3.15 s | 0.86 s |
| 330 K | 359,236,245 | 3.26 s | 0.98 s |

Each timing covers one local Btrfs-to-Btrfs operation on the same host with uncontrolled page-cache state. Restore includes source verification, synchronized copy and destination chain checks. The separate verification used a fresh Python process. At local closeout, deployment storage, independent digest custody and recovery on another host were open. The subsequent cloud test below covers one archived chain on a second host. [Timing receipts and environment](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/restore-control.json)

The optional storage scenario uses the largest observed input snapshot (95,118,676 bytes) and checkpoint (52,058,879 bytes) from those four segments as planning coefficients. Each segment carries its inputs and a new checkpoint. Every continuation also carries its parent checkpoint. The planner rounds up segment counts separately for each replica. Choose a frame limit per segment and the number of additional uncompressed copies. The study has yet to adopt a retention policy. [Scenario implementation](../../examples/study_capacity/recovery.rs)

```sh
cargo run --locked --offline --release -p gumol --example study_capacity -- \
    --segment-frames 100 --backup-copies 1
```

| E343D example at 100 frames per segment | Segments per replica | Live plus one backup, subtotal | Extra space to restore one replica, subtotal |
| --- | ---: | ---: | ---: |
| Four pilot replicas | 1 | 6,303,186,840 bytes | 787,898,355 bytes |
| Ten screen replicas | 20 | 334,941,716,020 bytes | 16,747,085,801 bytes |

These subtotals include TRR, snapshots, current checkpoints and parent copies for E343D only. The TRR bytes are already included in the panel projection above. Sampling logs, manifests, failures, equilibration, analysis scratch and filesystem overhead need separate allowances. The eight-femtosecond chains do not establish a sustained simulation rate. New segment receipts record monotonic seconds for setup, the step loop with scheduled output, and finalization including sync, trajectory readback and checkpoint writing. A representative benchmark on the intended backend is still needed.

To reproduce the inventory, point `received` at the extracted `phase5` directory from the verified archive. The comparison uses the checked-in measurement. The archive receiving procedure also gives the restore and verification commands used for the timing control. [Archive receiving procedure](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-05-recovery/DEPLOYMENT_RESTORE.md)

```sh
set -o pipefail
python3 -B scripts/phase7_recovery_inventory.py "$received" | \
    cmp - research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/recovery-inventory.json
```

## Local engineering closeout

- [x] Expand the matrix and retain the identities and seeds for all 16 planned pilots. Project panel trajectory bytes and size an explicit E343D backup, restore and analysis-staging scenario.
- [x] Repeat the bounded, full-size E343D CPU control. Record setup, step-loop and finalization time, peak worker memory and the sample and trajectory checksums.
- [x] Verify the backup and read both engineering frames through the Phase 6 structural analysis. Check the readout against both older split chains whose native timing fields are absent.
- [x] Exercise the proposed temperature rule across a restart with a synthetic one-nanosecond record. Check acceptance at the exact temperature and constraint limits, and rejection of corrupted or incomplete samples.

The local control advanced four steps (8 fs) in 196.06 seconds of worker time. It ended before the first 1 ps temperature sample. The synthetic record supplied 20 complete 50 ps blocks and triggered a pause at step 50,000. The per-replica analysis input staging estimates are 727,771,598 bytes for a 1 ns E343D pilot and 12,901,466,798 bytes for a 20 ns E343D screen. [Control, diagnostic and capacity receipts](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/local-closeout.json)

## Cloud engineering benchmarks

On 25 November 2026 a single Hugging Face RTX PRO 6000 job restored the 359,236,260-byte E343D backup on a second host and verified its two segments. A benchmark-only worker then ran 64 strict-GPU steps on the full 266,962-atom input, including a checkpoint restart after step 4. Both force channels advanced every step with zero fallbacks and errors. The 60-step continuation measured 0.01859 ns/day inside the integration loop and 0.01746 ns/day including worker setup and finalization. The two segments cover 0.128 ps. Sustained rates, scientific pilots and the full resource budget remain open. [Cloud measurements, billing estimate and artifact identities](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/hf-engineering-benchmark.json) · [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b0710ead91f621b93087772)

A second job compared one and four Rayon threads on the same RTX PRO 6000, with the same worker binary, E343D input and four-step frame interval. Each arm restarted from its own step-four checkpoint. The planned timing endpoint covered steps 5–28 (0.048 ps). Four threads reduced loop time by 12.1%. Neighbor-list updates explained 25.88 of the 26.10 seconds saved. The GPU real-space Coulomb path still took 99.35 seconds, or 52.2% of the four-thread loop. Its kernel visits all atoms for each central atom. This makes the real-space search the next performance question. The measurements include transfers and synchronization in the calling-thread wall time. [Timings, protocol, checksums and numerical comparison](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/thread-profile-comparison.json) · [Coulomb kernel](../../gumol-gpu/src/kernels.rs) · [Comparison job](https://huggingface.co/jobs/S4MPL3BI4S/6b071fcad91f621b9308a0e3)

| Steps 5–28 | One thread | Four threads |
| --- | ---: | ---: |
| Integration loop | 216.53 s | 190.43 s |
| Neighbor-list update | 41.07 s | 15.18 s |
| GPU real-space Coulomb path | 99.37 s | 99.35 s |
| CPU PME mesh | 43.24 s | 43.55 s |
| Whole worker including setup and finalization | 252.28 s | 213.07 s |

Both checkpoint chains verified against the terminal hashes in the job log. The two arms produced identical per-step samples and byte-identical trajectories across all seven frames. They also matched the corresponding first 28 steps of the earlier GPU run. Both GPU force channels advanced on every step with zero fallbacks and errors. Four threads merit a longer benchmark. The single ordered comparison covers 0.056 ps per arm and supplies no sustained rate for pilot budgeting.

To build the section-timed CPU worker, run the following command from the repository root. The default worker omits the section profile. The readout sums exclusive wall times only when every segment has a profile. It reports how many segments supplied one in mixed archives. [Verified backup readout procedure](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/LOCAL_CLOSEOUT.md)

```sh
cargo build --release --offline --locked -p gumol --features pme,step-profiling --example study_segment
```

### Real-space Coulomb neighbor search

The opt-in GPU Coulomb path reuses the same device neighbor list as the pair forces and checks the physical cutoff on every evaluation. All-pairs remains the default reference. On a local GTX 1050 Ti, both GPU searches agreed with CPU forces, energy and virial for Wolf, Ewald and PME fixtures. Tests exercised periodic boundaries, exclusions, an empty list, motion between updates and replacement with another system of equal size. [GPU configuration](../../gumol-gpu/README.md) · [Agreement tests](../../tests/gpu-coulomb-agreement.rs)

For an 8,000-ion static PME lattice, median real-space wall time fell from 117.68 ms to 6.76 ms over four paired measurements. This includes GPU transfers and synchronization. The fixed coordinates allowed list and reciprocal-mesh reuse. The timing covers a single force evaluation and provides no molecular dynamics throughput estimate. [Measured times, source identities and reproduction command](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/coulomb-neighbor-comparison.json)

The full-size E343D comparison used the same worker, RTX PRO 6000 and four Rayon threads in both arms. Each arm ran four steps, restarted and timed the same 24-step continuation. Using the shared neighbor list cut loop time by 52.2%. CPU PME mesh work took 41.59 seconds, the largest share of the resulting 90.19-second loop. The search stays opt-in pending longer measurements at the intended settings.

| E343D steps 5–28 | All pairs | Neighbor list |
| --- | ---: | ---: |
| GPU real-space Coulomb path, including transfers | 99.33 s | 1.69 s |
| Integration loop with scheduled output | 188.55 s | 90.19 s |
| Whole worker including setup and finalization | 211.24 s | 112.88 s |

All 28 step samples, both checkpoint files and all seven trajectory frames matched between arms. Both device force channels advanced at every step with zero fallbacks or errors. The first cloud submission exited before running the worker because its command lost a shell option. The authorized replacement completed in 10 minutes 6 seconds. Estimated combined compute was $0.55 at the listed rate, rounding each job up to a minute. The billing statement has yet to be verified. [Archive hashes, checks, protocol and timings](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/coulomb-neighbor-comparison.json) · [Completed job](https://huggingface.co/jobs/S4MPL3BI4S/6b07322cd91f621b9308c0f0) · [Provider pricing](https://huggingface.co/docs/hub/en/jobs-pricing)

## Pilot qualification on 26 November

All four reduced SOD3 comparators have replayable static disulfide repairs. The two Cys107–Cys189 bonds now pass the unchanged Phase 6 geometry guard in every package. The hydrated zinc force gate remains open. A replacement reference protocol is available for scientific review. The CXCR4 reference completed eight full-system CPU pressure trials and passed the bounded 2,000-step heating readback on the RTX PRO 6000. The 16 scientific pilot starts still await release. [Measurements, input identities and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md)

E343D 41001 passed pre-heating grid convergence. After a pair-energy summation repair, reference 41001 passed all GPU pressure and restart checks at both thermostat settings. Each of the two startups covered 0.032 ps. The membrane stability screen and scientific pilot release remain open. Estimated compute for the initial CPU and GPU jobs and the approved GPU rerun totaled $3.40. [Qualification and returned evidence](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/MODEL_QUALIFICATION.md#gpu-verification-after-ordered-summation)

## Scientific pilot and resource tasks

- [ ] Before running, approve representative pilot systems, conditions, seeds,
  length, acceptance thresholds, stop rules, monitoring and the handling of
  failures and any exploratory outcome data.
- [ ] Prepare, minimize and equilibrate representative SOD3 and CXCR4 systems
  using the reviewed configurations and retain all preparation provenance.
- [ ] Run independently seeded pilots covering the selected execution paths
  and scientifically relevant conditions; record deviations and failures.
- [ ] Evaluate stability, energy/temperature, constraint behavior, SOD3
  metal-site and assembly geometry, receptor integrity, membrane properties,
  equilibration and selected sampling indicators against prospective criteria.
- [ ] Exercise the production-intended output, analysis, interruption, restart,
  verification and restoration workflow on pilot artifacts, including failed
  attempts and independently retained identity records.
- [ ] Benchmark the actual prepared systems and intended host: sustained
  throughput, wall time, memory, device/fallback behavior, storage per
  simulated time, I/O and recovery overhead, and tool versions.
- [ ] Estimate the full approved screen and any extensions, equilibration,
  replicas, repeat failures, backups and analysis cost; identify hardware,
  storage, budget, ownership and capacity reservations.
- [ ] Review pilot and sampling results without changing prospective criteria
  retroactively; record any protocol/model revisions and repeat the affected
  validations or pilots under newly approved criteria.

## Scientific pilot and resource acceptance gate

- [ ] Record pilot evidence for each intended system and production execution
  path; resolve failures or document their disposition. Reviewer selection is
  deferred throughout the build and no independent validation is claimed.
- [ ] Required compute, storage, backup and personnel are allocated, and the
  measured resource estimate is accepted by the user.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Pilot prerequisites remain open.** SOD3 needs metal-force qualification and repeat geometry checks on the selected chemistry. CXCR4 needs the two successive 4 ns membrane windows for each required start and temperature. Once a representative E343D start is released, its specified two-interval, 20 ps RTX benchmark can measure sustained throughput under the intended settings. The 16 scientific pilots and the resource decision still await their required evidence. [Model decisions](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md) · [Membrane criteria](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/MODEL_QUALIFICATION.md) · [Benchmark protocol](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#sustained-benchmark)
