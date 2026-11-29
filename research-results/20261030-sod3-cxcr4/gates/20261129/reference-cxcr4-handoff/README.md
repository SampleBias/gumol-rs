# Reference CXCR4 manuscript RMSD rehearsal

The local native CPU worker advances conditioned reference CXCR4 preparation 41001 for eight 2 fs steps at 310.15 K in fixed-cell NVT. The manuscript assignment supplies the streams for screen replica 1. The synthetic origin binds the 266,965-atom starting structure to its topology before launch. The fit uses 592 backbone atoms from the seven receptor helices, with the first saved frame at step 2 as the reference for all four frames. The rehearsal mean covers 0.004–0.016 ps. A production replica covers 20 ns and requires 2,000 frames. [Declared origin](origin.json) · [Primary measurement protocol](../../../../../docs/study-readiness/phase-06-primary-protocol-v1.md) · [Manuscript design](../../../../../docs/study-readiness/manuscript-amendment-v1.md)

## Result and replay

On 29 November the restored native readout exactly matched the uninterrupted control at all four steps. Its mean was **0.02622919 Å**. The largest absolute difference from the separate NumPy fit was **4.51 × 10⁻¹⁵ Å**. Restart and restored continuation passed all three byte comparisons. Both substitutions exited with code 1, and the genuine restore reproduced the table afterward. The work used local CPU time and contributed zero scientific pilots. [Four measured frames and mean](rmsd.csv) · [Numerical comparison and segment lineage](rmsd.json) · [Acceptance and rejection receipts](rehearsal.json)

From the root of a clean checkout, use the separately retained `reference-cxcr4-handoff-20261129.tar.zst` archive (120,382,434 bytes). It supplies the trajectory, restored model inputs and pinned Linux executables. The checkout supplies the replay scripts, custody receipt and expected outputs. Byte-for-byte comparison of the JSON also uses the archived NumPy version, 2.5.4, on a compatible Linux host. Set `bundle` to the archive's location before running these commands. [Pinned build and custody receipt](custody.json)

```sh
set -eu
bundle=/path/to/reference-cxcr4-handoff-20261129.tar.zst
gate=research-results/20261030-sod3-cxcr4/gates/20261129/reference-cxcr4-handoff
printf '%s  %s\n' 71d832b7ca4a90e0c772f794105f4d865495fdd4f8b177d51b840db850b0e832 "$bundle" | sha256sum -c -
run=$(mktemp -d)
tar --zstd -xf "$bundle" -C "$run"
for format in json csv; do
  python3 -B scripts/phase8_cxcr4_readout.py "$run/restored" "$gate/custody.json" \
    --sha256 bd8c354ea155f7bdd796e49dfeea84be7d519438f0568ea6fa33178b67f412ac \
    --bin-dir "$run/tools" --format "$format" > "$run/rmsd.$format"
  cmp "$run/rmsd.$format" "$gate/rmsd.$format"
done
```

## Run the experiment

Run the following command from the repository root with Python 3, NumPy, Cargo and the locked dependencies cached locally. Supply a fresh private output directory on a disk with several GiB free. The model directory contains the conditioned `system.prmtop`, `system.inpcrd` and one-based `selections` used for the sustained reference benchmark. The last argument is the earlier, preconditioning Amber coordinate file for the same preparation. The runner checks their digests against the archived records. [Benchmark input identities](../../20261128/reference-throughput/spec.json) · [Preconditioning input identity](../../20261122/phase-04-cxcr4/membranes/conditioned/CXCR4_reference-41001/conditioning.json)

```sh
python3 -B scripts/phase8_cxcr4_rehearsal.py NEW_DIRECTORY CONDITIONED_MODEL_DIRECTORY PRECONDITIONING.inpcrd
```

The runner checks the native sources against revision `57330f3f2f389d56c64b0294565649f1bf1ffdd6` and builds the release CPU worker and reader offline with PME. It saves their hashes, compiler versions and build arguments. Two native processes advance steps 1–4 and 5–8. An uninterrupted control uses the same specification. A separate process advances the restored step-4 checkpoint. The acceptance check compares the concatenated TRR and step samples and the final checkpoint byte for byte.

The readout process uses the restored archive, repository analysis code and model mapping, pinned binaries, and an external custody receipt. The receipt binds the origin, execution specification, terminal record and uninterrupted measurements. The producer removes its private launch inputs and moves the live run and backup away from their original paths before invoking the readout. NumPy separately decodes the single-precision TRR positions, checks compact periodic images and fits a proper rotation. Every frame must agree with the native RMSD to within 0.01 Å.

The runner tests two disposable restores against the original custody digest. One receives the valid preconditioning coordinates. The other receives the first TRR segment from a separately propagated replica 2 with the same topology, cadence and step range. Each replay must exit with an integrity error before emitting any RMSD. A final process rereads the genuine restore and must reproduce the earlier output. [Rehearsal runner](../../../../../scripts/phase8_cxcr4_rehearsal.py) · [Replay and independent fit](../../../../../scripts/phase8_cxcr4_readout.py)

An additional check replaced the entire first segment directory with replica 2's files, including its valid attempt record. The original terminal record still named replica 1's parent. Replay rejected the substituted record before emitting a CSV row. Separate JSON and CSV replays from the genuine restore then matched the archived files byte for byte. [Whole-segment rejection](whole-segment-control.json)
