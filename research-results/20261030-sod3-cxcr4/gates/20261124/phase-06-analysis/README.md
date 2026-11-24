# Phase 6 primary analysis build

The fixed-cell CXCR4 reader reconstructed the bonded receptor, fitted the 592 common transmembrane backbone atoms to the first saved frame, and measured the next frame after a restart. Each input had 266,962 atoms. An independent calculation in the same development session read the single-precision TRR records directly, mapped the selections from chain, residue and atom names, and fitted them with NumPy SVD. The largest absolute difference across the four measurements was below 5.4 × 10⁻¹⁵ Å. These 8 fs engineering histories test continuity. The 20 ns screen requires 2,000 post-equilibration frames per replica. [Locked protocol](../../../../../docs/study-readiness/phase-06-primary-protocol-v1.md) · [Frame values, input hashes and all twelve mapping checks](primary-reference.json)

| E343D thermostat target | Step 2 RMSD (Å) | Step 4 RMSD (Å) |
| --- | ---: | ---: |
| 310.15 K | 0 | 0.01849012 |
| 330 K | 0 | 0.01868626 |

The first development run declined the orthorhombic TRR boxes because the writer encoded right angles with cos(π/2), leaving off-diagonal terms around 10⁻¹⁵ nm. The reader now allows four double-precision machine epsilons times the corresponding box length for those terms and requires the full decoded matrix to stay fixed. A generated water trajectory exercises an atom crossing a periodic boundary, a changed box, a tilted box, and incorrect steps and times. A double-precision tetrahedron with a known 1.73 × 10⁻⁶ Å displacement checks sensitivity below the 0.01 Å screen. [Reader and precision test](../../../../../examples/study_core_rmsd.rs) · [Trajectory regressions](../../../../../scripts/test_phase6_core.py)

The statistics command processed a generated 80-replica panel with 2,000 frames per replica. Controls and comparators were retained as descriptive rows. One synthetic family exercised the tie decision and the other the single-eligible-candidate decision. Separate cases cover incomplete families, failed replicas, degenerate variance, unequal arm variances, Holm monotonicity, invalid frames and the precision limit. The synthetic results identify their input digest and exact library versions. [Statistics receipt](synthetic-reference.json) · [Generator and numerical checks](../../../../../scripts/test_phase6_statistics.py)

## Reproduce

Run the commands below from the repository root. Set `backup_parent` to a directory containing the two verified Phase 5 E343D backups named `physiologic` and `thermal`. Set `work` to an empty scratch directory. The pinned native Phase 5 worker must be the build recorded in those backups. The coordinate entry point requires Python 3 on Linux. The comparison script requires NumPy. The synthetic statistics and their tests used NumPy 2.5.5 and SciPy 1.18.1. [Phase 5 receiving procedure](../phase-05-recovery/DEPLOYMENT_RESTORE.md)

```sh
set -eu
cargo build --locked --offline --release -p gumol --example study_core_rmsd
reader=${CARGO_TARGET_DIR:-target}/release/examples/study_core_rmsd
worker=${CARGO_TARGET_DIR:-target}/release/examples/study_segment
for condition in physiologic thermal; do
    case "$condition" in
        physiologic) pin=8413e0b8111f052d2ccd2921dbea0b9a78ba97f41bd8489c915e17c2615f435b ;;
        thermal) pin=b9eb5a12620e7aa7a0af1a5e2354a0cda766f84020f73a1691c19eea3358e671 ;;
    esac
    python3 -B scripts/phase6_core.py "$backup_parent/$condition" --record-sha256 "$pin" \
        --model-start 41002 --worker "$worker" --reader "$reader" > "$work/$condition.json"
done
python3 -B research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/check_primary.py \
    "$backup_parent" "$work" > "$work/primary-reference.json"
```

Use the Python environment containing NumPy and SciPy for the following commands.

```sh
python3 -B -c 'import json,sys; sys.path.insert(0,"scripts"); from test_phase6_statistics import synthetic_screen; print(json.dumps(synthetic_screen(),separators=(",",":"),allow_nan=False))' > "$work/synthetic-panel.json"
pin=$(sha256sum "$work/synthetic-panel.json" | cut -d' ' -f1)
python3 -B scripts/phase6_statistics.py "$work/synthetic-panel.json" --input-sha256 "$pin" > "$work/synthetic-result.json"
PHASE6_READER="$reader" python3 -B -m unittest discover -s scripts -p 'test_phase6*.py' -v
cargo test --locked --offline --release -p gumol --example study_core_rmsd
```

The coordinate command reads an operator-controlled, stable Phase 5 backup, verifies its complete segment lineage with the trusted Phase 5 worker, and binds the analysis to the prepared model and reader. Its JSON records each TRR and attempt digest, the reference step, units, implementation hashes and per-frame values. The statistics command accepts the synthetic v1 format. Each replica supplies matrix identity, a failed state and reason or a complete set of [step, time in ps, RMSD in Å] records and explicit model, sampling, chemistry and safety gate values. Duplicate identities fail. Missing and failed replicas appear in the output. Production ingestion and secondary observables remain open. Independent review is deferred to final project QC.

## SOD3 tetramer imaging

The reader uses the two disulfide-bonded dimers and fits all 2,624 common backbone atoms together. The four original solvent-relaxed packages failed the 2.5 Å guard before the first fit. Direct decoding of both Amber bond lists located the same Cys107–Cys189 S–S distances in all four inputs, 2.603741 Å in chain B and 2.512889 Å in chain C. The receipt records the one-based atom indices for each construct. [Static test specification](../../../../../docs/study-readiness/phase-06-sod3-imaging-v1.md) · [Package results](sod3-imaging-reference.json)

A separate synthetic test used temporary frames with both dimers' coordinates scaled by 0.8. Each topology contained 307,539 to 311,606 atoms. Across the twelve frames, the largest absolute difference from the unwrapped NumPy SVD fit was 0.00000679 Å. A 1 Å displacement of B–C gave 0.46183 Å of fitted RMSD. All four 30 Å displacement controls and all four off-dimer selections were rejected. These checks contribute zero study replicas. [Synthetic test specification](../../../../../docs/study-readiness/phase-06-sod3-synthetic-control-v1.md) · [Verification script](check_sod3_imaging.py)

Reproduce from the repository root with NumPy and the local Phase 3 reduced packages. Pass `--panel DIRECTORY` if the packages are stored elsewhere. The script verifies each staged input against the project receipts and writes the original rejection and the synthetic measurements to stdout.

```sh
cargo build --locked --offline --release -p gumol --example study_core_rmsd
python3 -B research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/check_sod3_imaging.py \
    --reader "${CARGO_TARGET_DIR:-target}/release/examples/study_core_rmsd"
```

## Local Phase 6 closeout

The final build adds mapped secondary observables, sampling diagnostics, screen ingestion and traceable comparison tables and figures. [Local results, original-model limitations and reproduction](LOCAL_CLOSEOUT.md) · [Phase 6 tracker](../../../../../docs/study-readiness/phase-06-analysis-and-statistics.md)
