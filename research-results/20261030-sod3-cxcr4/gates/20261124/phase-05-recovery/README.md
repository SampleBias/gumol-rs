# Phase 5 recovery on the prepared CXCR4 comparator

E343D is the CXCR4 comparator in the Phase 1 pilot matrix. This engineering check uses the same conditioned start (41002) at both planned thermostat targets, with the velocity and thermostat seeds assigned to replicate 2 of each matrix cell. The Phase 4 model contains 266,962 atoms. Its transmembrane selection has 592 backbone atoms. [Pilot matrix](../../../../../docs/study-readiness/study-matrix-v0.1.csv) · [Prepared coordinates and prior checks](../../20261122/phase-04-cxcr4/PANEL_CONDITIONING.md)

Each fixed-cell CPU control advances four 2 fs steps and writes a frame every two steps. The split run starts a fresh worker at step 2. The backup test restores that prefix, generates steps 3 and 4 again, and verifies the recovered chain. All three runs use the same per-cell input, force settings, temperature target and stream assignments. These eight femtoseconds per cell exercise startup and recovery. Equilibration, pressure qualification and the planned 1 ns pilots remain open. [Numerical settings and recovery contract](../../../../../docs/study-readiness/phase-05-local-execution.md)

## Measured results

The segmented trajectory, all four per-step samples and the terminal checkpoint matched the uninterrupted control byte for byte at both targets. Starting from a restored prefix reproduced the final segment exactly in both cases. A fresh process verified each restored chain against its terminal digest. Every step monitored 235,149 constraints. [Comparisons, input bindings, samples and resource measurements](prepared-comparator.json)

| Thermostat target (K) | Velocity seed | Thermostat seed | Temperature at 8 fs (K) | Maximum relative constraint error | Peak worker RSS (GiB) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 310.15 | 428683693 | 953800833 | 139.35 | 7.12e-11 | 8.89 |
| 330 | 356643134 | 1685141408 | 148.57 | 4.24e-11 | 8.89 |

The temperatures at 8 fs are startup measurements. The simulations began from the conditioned coordinates with newly drawn velocities. The peak memory includes the split, uninterrupted and regenerated segments on one local host. Both backups used the same Btrfs filesystem.

Fifteen runner regressions and the native trajectory-clock test passed. All eight Phase 4 model bindings passed the preflight. The E343D negative checks covered a seed swap, original unconditioned coordinates, a mismatched topology and a mismatched transmembrane selection. [Runner regressions](../../../../../scripts/test_study_attempt.py)

## Reproduce locally

Run from the repository root. The two cases run in sequence. Use disk-backed scratch space for the live directories and backups.

```sh
set -eu
cargo build --locked --offline --release -p gumol --example study_segment --features pme
worker=$(realpath "${CARGO_TARGET_DIR:-target}/release/examples/study_segment")
model=research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/membranes
name=CXCR4_E343D-41002
scratch_parent=${XDG_CACHE_HOME:-$HOME/.cache}
mkdir -p "$scratch_parent"
work=$(mktemp -d "$scratch_parent/phase5-cxcr4-XXXXXXXX")
tar -xJf "$model/E343D.tar.xz" -C "$work" "$name/system.prmtop" "$name/tm-amber-indices.txt"
xz -dc "$model/conditioned/$name/conditioned.inpcrd.xz" > "$work/conditioned.inpcrd"
for condition in physiologic thermal; do
    case "$condition" in
        physiologic) temperature=310.15 ;;
        thermal) temperature=330 ;;
    esac
    run=$work/$condition
    mkdir "$run"
    python3 -B scripts/study_attempt.py specification "$worker" examples/study_panel_draft.toml \
        "$work/$name/system.prmtop" "$work/conditioned.inpcrd" "$work/$name/tm-amber-indices.txt" \
        --stage pilot --protein CXCR4_E343D --condition "$condition" --replicate-seed 2 \
        --ensemble nvt --backend cpu --temperature-k "$temperature" --timestep-fs 2 \
        --frame-every 2 --total-steps 4 --wall-seconds 900 --address-space-mib 16000 \
        --file-limit-mib 1600 > "$run/spec.json"
    python3 -B scripts/phase5_membrane_preflight.py "$run/spec.json" --model-start 41002 > "$run/model-binding.json"
    pin=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["spec_sha256"])' "$run/model-binding.json")
    python3 -B scripts/phase5_recovery_probe.py "$worker" "$run/spec.json" "$run/live" "$run/backup" \
        --spec-sha256 "$pin" --splits 2
done
```

The specification includes absolute input paths, and attempt records contain timestamps and resource use. A new scratch location or binary can therefore produce different record digests. Compare the segmented outputs with the uninterrupted and restored controls **within each run**. Preserve the terminal digest separately when an independent integrity check is required.
