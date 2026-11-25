# Phase 7 local engineering closeout

On 25 November 2026 the user selected **local engineering closeout, with scientific gates open**. Codex completed the local pilot-monitoring, recovery, timing and capacity checks against the working tree based on `51e13f1`. The matrix contains 16 planned 1 ns pilots across four constructs, two temperatures and two seeds. **Zero pilots qualify.** The scientific pilot gate and resource decision remain open. Phase 8 remains at no-go. The machine-readable record contains all 16 run identities, seeds, protocol and source hashes, and measured results. [Closeout record](local-closeout.json) · [Phase 7 tracker](../../../../../docs/study-readiness/phase-07-pilots-and-capacity.md)

## Full-system CPU and analysis control

One worker thread advanced the 266,962-atom E343D start 41002 for four 2 fs steps under the Phase 5 control specification, with a 310.15 K target and a 900 s worker limit. The retained trajectory and all four per-step samples matched the earlier uninterrupted control byte for byte. Native chain verification passed. The verified backup yielded both expected frames at steps 2 and 4. [Prior control](../../20261124/phase-05-recovery/prepared-comparator.json) · [Measured timing and hashes](local-closeout.json)

| Measurement | Observed |
| --- | ---: |
| Native setup | 81.53 s |
| Native step loop including scheduled output | 90.32 s |
| Native finalization including sync, readback and checkpoint | 23.47 s |
| Whole worker process | 196.06 s |
| Peak worker resident memory | 9,314,156 KiB |
| Separate verified Phase 6 analysis command with secondary observables | 7.46 s |

The worker advanced 8 fs, before the first 1 ps temperature sample. Its temperature disposition was `insufficient_duration`. The observed maximum relative constraint error was 7.12 × 10⁻¹¹. The analysis read both frames, selected 592 core atoms and wrote 21,762 bytes of JSON. The analysis time includes verification and process overhead. Sustained simulation and analysis throughput on the intended host remain unmeasured. [Analysis protocol](../../../../../docs/study-readiness/phase-06-secondary-protocol-v1.md)

## Monitoring across a restart

The post-run reader verifies the digest of each segment's sample log and checks the step, clock, temperature, volume and constraint limit of every record. It takes a temperature sample every 1 ps and carries partial 50 ps blocks across segment boundaries. Two consecutive block means more than 5 K from the target flag the first step requiring review. The flag persists if later temperatures recover. This implements the temperature readout for use on a released post-equilibration origin. [Criteria](../../../../../docs/study-readiness/phase-01-criteria-proposal-v0.3.md) · [Verified backup reader](../../../../../scripts/phase7_pilot_readout.py)

The synthetic 500,000-step trace split at step 37,501, inside its second 50 ps block. It produced 1,000 sampled temperatures and 20 block means. The first pause occurred at step 50,000 (100 ps). Additional cases covered the exact ±5 K boundary, missing or duplicate steps, extra bytes, invalid numerical values, constraint violations and digest mismatch. Both original four-step split backups verified with native timing reported as unavailable. [Regression cases](../../../../../scripts/test_phase7_pilot_readout.py) · [Monitor and boundary test](../../../../../examples/study_pilot_monitor.rs)

## Storage and resource disposition

The single-copy trajectory projection is 11,068,713,600 bytes for the 16 pilots and 1,106,801,280,000 bytes for the 80-replica screen. The local filesystem had 103,965,954,048 bytes available when checked. Each of the two measured split E343D backups occupied about 359 MB, and their single-host restores took 3.15 and 3.26 s. The measured failed parent attempt occupied 95,120,568 bytes. Storage on a second host and independent custody of terminal digests remain open. [Recovery inventory](recovery-inventory.json) · [Restore timings](restore-control.json)

With 100 frames per segment and one additional uncompressed copy, the E343D subtotal is 6,303,186,840 bytes for four pilots and 334,941,716,020 bytes for ten screen replicas. If trajectory and static inputs are staged separately for analysis, one E343D replica requires 727,771,598 bytes at 1 ns or 12,901,466,798 bytes at 20 ns for trajectory and static inputs. Logs, analysis outputs, failure reserves, equilibration and filesystem overhead require separate allowances. This scenario carries no resource allocation or budget approval. [Capacity assumptions and commands](../../../../../docs/study-readiness/phase-07-pilots-and-capacity.md#e343d-checkpoint-and-recovery-costs)

Scientific acceptance still requires SOD3 disulfide geometry and metal-force qualification, CXCR4 heating, pressure and membrane qualification, reviewed pilot origins and stop criteria, and evaluation of the seeded pilots on the intended backend. Sustained throughput, production recovery, storage and personnel allocations, and the user's acceptance of the measured budget remain open. Independent review is deferred under the study policy. [Scientific acceptance gate](../../../../../docs/study-readiness/phase-07-pilots-and-capacity.md#scientific-pilot-and-resource-acceptance-gate) · [Review policy](../../../../../docs/study-readiness/BUILD_VALIDATION_POLICY.md)

## Reproduce locally

From the repository root, build the examples. Use the Phase 5 receiving and preparation instructions for the physiologic condition, stopping after writing the specification and verifying its model binding. The commands below use the resulting `run`, `worker` and `pin` shell variables and fresh attempt and backup directories. Each new attempt returns its own terminal record digest. Preserve that receipt separately for later use. [Input preparation and specification](../../20261124/phase-05-recovery/README.md#reproduce-locally)

```sh
cargo build --locked --offline --release -p gumol --features pme \
    --example study_segment --example study_core_rmsd --example study_pilot_monitor --example study_capacity
monitor=$(realpath "${CARGO_TARGET_DIR:-target}/release/examples/study_pilot_monitor")
reader=$(realpath "${CARGO_TARGET_DIR:-target}/release/examples/study_core_rmsd")
python3 -B scripts/study_attempt.py run "$worker" "$run/spec.json" "$run/attempt" \
    --spec-sha256 "$pin" --end 4 > "$run/run.json"
terminal=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["attempt_sha256"])' "$run/run.json")
python3 -B scripts/study_backup.py create "$run/backup" "$run/attempt" --record-sha256 "$terminal"
python3 -B scripts/phase7_pilot_readout.py "$run/backup" --record-sha256 "$terminal" --monitor "$monitor"
python3 -B scripts/phase6_core.py "$run/backup" --record-sha256 "$terminal" \
    --model-start 41002 --worker "$worker" --reader "$reader" --secondary
PHASE7_MONITOR="$monitor" python3 -B -m unittest discover -s scripts -p 'test_phase7_pilot_readout.py'
cargo test --release --locked --offline -p gumol --features pme \
    --example study_capacity --example study_pilot_monitor --example study_segment --test agent-cli
```
