# Phase 8 application workflow audit

Preparation began on 26 November 2026 from commit `efe450c`. The study's production decision is **no-go**. The local rehearsal exercises the software on a 342-atom water fixture. It supplies zero scientific pilots. Independent application review and the user's production decision are outstanding. [Phase 8 acceptance](phase-08-production-readiness.md) · [Build and validation policy](BUILD_VALIDATION_POLICY.md)

## Workflow and outstanding evidence

| Phase | Application capability available for testing | Outstanding study decision or evidence |
| --- | --- | --- |
| 1. Protocol | The planner checks the manifest, matrix coverage and deterministic seeds for 16 pilots and 80 screen replicas. | Freeze model-specific limits, equilibration, sampling and the applicable decision rules before examining production outcomes. [Approved planning criteria](phase-01-approval-v0.3.md) |
| 2. Engine | CPU and optional strict GPU execution, constrained integration, pressure proposals and parity checks have runnable controls. | Qualify the exact ensemble, backend and settings selected for the study. [Engine tracker](phase-02-engine-and-reference-validation.md) |
| 3. SOD3 | The reader can use all four archived atom mappings from a clean checkout. Each static disulfide repair has a replay record. | Resolve the hydrated zinc force discrepancy and revalidate the selected chemistry and geometry. [Qualification results](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md) |
| 4. CXCR4 | Eight starts have static and CPU startup evidence. Reference 41001 passed the pressure trial comparison and the bounded 303.15 K heating readback. The 2 ps state passed the saved-state pressure and force checks. The conditioned state passed the refined force comparison on both grid origins. | Compare the conditioned-state pressure derivatives on the refined pair and qualify membrane properties, pressure and restart at both study temperatures. E343D still has 11 force components outside the mesh-convergence limit. [Reference and E343D results](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#conditioned-force-refinement) |
| 5. Execution and recovery | The supervisor pins inputs, publishes segments, resumes checkpoints and verifies restored chains. The segment verifier and structural reader now check the same orthorhombic cell geometry. | Demonstrate the released settings, independent terminal-digest custody and restoration on the intended deployment. [Execution contract](phase-05-local-execution.md) |
| 6. Analysis and reporting | The restored-backup adapter supports conditioned SOD3 and CXCR4. The manifest assembler verifies the origin, terminal record and trajectory files. The reader measures structures across segment boundaries and the reporter retains missing and failed replicas. | The execution specification currently has engineering purpose. A real screen needs an approved equilibration record, normalized segment lineage and a separate scientific review of each measurement. [Screen and report formats](phase-06-input-and-reporting.md) |
| 7. Pilots and capacity | The monitor checks step logs across restarts. The benchmark measures recovery and readback as well as integration. | All 16 scientific pilots await qualification. Measure sustained throughput using released inputs, establish backup capacity and accept the resource budget. [Pilot and resource tracker](phase-07-pilots-and-capacity.md) |

## Local engineering rehearsal

Use a Linux checkout with Python 3.11 or newer, the Rust toolchain and native Cargo build prerequisites. Cargo needs the locked dependencies available locally when using `--offline`. Use a fresh output directory. The script pins the fixture-derived inputs, native worker and terminal record. It restarts at step 4, compares the two-segment result to uninterrupted integration through step 12, advances a restored prefix, and reads the fully restored trajectory with the structural reader and pilot monitor.

```sh
cargo build --locked --release -p gumol --features pme \
    --example study_segment --example study_core_rmsd --example study_pilot_monitor
work=$(mktemp -d)
python3 -B scripts/phase8_rehearsal.py "$work/water" \
    --bin-dir "${CARGO_TARGET_DIR:-target}/release/examples"
```

A successful call prints `status=ok` in JSON and the terminal SHA-256. Inspect `water/rehearsal.json` for steps 4, 8 and 12 at 0.008, 0.016 and 0.024 ps (TRR float precision). The three-atom water fit must agree across both runs and the monitor must report `insufficient_duration`. In `water/live/comparison.json`, check the byte comparisons for the samples, TRR and final checkpoint, and the restored continuation. Preserve the receipts with any discrepancy.

For comparative reporting, the existing synthetic 80-replica control exercises the Phase 6 report command. This step needs NumPy and SciPy in the same Python environment. It intentionally uses synthetic input for the study matrix.

```sh
python3 -B -c 'import json,sys; sys.path.insert(0,"scripts"); from test_phase6_statistics import synthetic_screen; json.dump(synthetic_screen(),sys.stdout,allow_nan=False)' > "$work/synthetic.json"
pin=$(sha256sum "$work/synthetic.json" | cut -d' ' -f1)
python3 -B scripts/phase6_report.py "$work/synthetic.json" --sha256 "$pin" > "$work/report.json"
```

Expect the evidence label `Synthetic statistics exercise`, 80 replica rows, four contrast rows and an interval figure. [Phase 6 reference results](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/reporting-reference.json)

## Conditioned SOD3 readback

On 26 November, the four disulfide-conditioned SOD3 replays reproduced the archived primary measurements with the Phase 6 engineering reader. Each replay loaded 307,539–311,606 atoms and used the 2,624-atom core. All 136 site distances agreed with a separate minimum-image calculation from the rounded Amber coordinates. The largest difference was 0.00000211 Å against the 0.0001 Å replay tolerance. Each case contains one static frame. SOD3 trajectory propagation remains gated by the hydrated zinc-force comparison. [Input and measurement digests](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-08-handoff/sod3-static.json)

To reproduce, restore the four reduced Phase 3 packages under `dev_archive/generated/phase-03-sod3/20261120-reduced` and use a Python environment with NumPy. The checker applies the archived coordinate patches in temporary storage, verifies the resulting coordinates, topology and backbone selection, and runs the same native measurement path used after backup verification. [Replay checker](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-08-handoff/check_sod3_handoff.py)

```sh
python -B research-results/20261030-sod3-cxcr4/gates/20261126/phase-08-handoff/check_sod3_handoff.py \
    --reader target/release/examples/study_core_rmsd
```
