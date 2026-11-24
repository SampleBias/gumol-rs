# Phase 6 local development closeout

On 24 November 2026 Codex completed the local implementation and numerical comparisons for the fixed-cell study protocol. The tests supplied zero qualified study replicas. The four original SOD3 models retain their geometry and metal-model blockers. The two retained CXCR4 E343D chains cover 8 fs of CPU engineering work each. Independent scientific, statistical and application review remains assigned to final project QC. [Phase tracker](../../../../../docs/study-readiness/phase-06-analysis-and-statistics.md)

| Local comparison | Observations | Result |
| --- | --- | --- |
| Secondary atom mapping | Eight CXCR4 starts and four SOD3 models | All sites resolved in the pinned Amber maps, including the two R334X starts |
| Core Rg and fitted RMSF | Four retained CXCR4 frames and 12 explicitly synthetic SOD3 frames | Largest differences from NumPy were below 0.00000016 Å for Rg and 0.0000044 Å for per-atom RMSF |
| Named distances, hydrogen bonds and site areas | Two partner distances, one triplet and one surface site per CXCR4 frame. For SOD3, 34 distances, four triplets and four surface sites per frame | Distance and sampled area matched the alternate calculation on these cases. Every triplet decision and occupancy matched. Separate positive and boundary fixtures exercise the geometric criteria. |
| Screen ingestion | Two segments of 1,000 single-precision TRR frames each, 266,962 atoms per frame | All step/time identities and measurements matched the two alternating geometries across the segment boundary. The final clock was 20,000 ps. |
| Reporting | 80 synthetic replica summaries and four primary contrasts, plus a measured rehearsal with one failed, one unqualified and 78 missing cells | The figure and table values matched the archived contrasts. The rehearsal produced no eligible comparison. |

The SOD3 controls scale both dimers by 0.8 and impose prescribed movements. Chemistry and occupancy in these manufactured coordinates carry no scientific interpretation. The full-length CXCR4 file rehearsal repeats two pinned engineering frames on the planned grid. It tests the full read, fit and reporting workload. Actual equilibration, mixing and independent sampling still require study trajectories. The original source coordinate and metal-model failures are recorded separately. [Per-model and per-observable checks](secondary-reference.json) · [SOD3 source evidence](sod3-imaging-reference.json) · [2,000-frame rehearsal](screen-rehearsal.json) · [Report comparison](reporting-reference.json) · [Synthetic interval plot in Vega-Lite](synthetic-intervals.vl.json)

## Reproduction

Use the repository root, an offline release build, the four Phase 3 reduced Amber packages, and the two local Phase 5 E343D backups. Set `backups` to their common parent, `work` to a private scratch directory and `py` to a Python interpreter with NumPy and SciPy. Allow at least 14 GB of free scratch space for the full two-segment rehearsal. The numerical comparison scripts write JSON to stdout. Re-running the rehearsal can yield a different executable digest with a different build. The trajectory digests and numerical expectations allow a comparison across builds.

```sh
set -eu
gate=research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis
export TMPDIR="$work"
cargo build --locked --offline --release -p gumol --example study_core_rmsd
reader=${CARGO_TARGET_DIR:-target}/release/examples/study_core_rmsd
"$py" -B "$gate/check_secondary.py" "$reader" "$backups" > "$work/secondary.json"
"$py" -B "$gate/check_screen_rehearsal.py" "$backups/physiologic" "$reader" \
    "$work/measured.json" > "$work/rehearsal.json"
"$py" -B "$gate/check_reporting.py" "$work/measured.json" "$work/intervals.vl.json" > "$work/reporting.json"
PHASE6_READER="$reader" "$py" -B -m unittest discover -s scripts -p 'test_phase6*.py' -v
cargo test --locked --offline --release -p gumol --example study_core_rmsd
cargo test --locked --offline --release -p gumol-sim --lib analysis::
```

Use `scripts/phase6_core.py --secondary` with the original backup and worker for engineering measurements. For a released study screen, the adapter accepts the versioned manifest, ordered TRRs, equilibration evidence and reviewed model mapping. The comparative report requires a separate review disposition bound to each successful measurement. Supported trajectories have a fixed orthorhombic cell. [Screen and report formats](../../../../../docs/study-readiness/phase-06-input-and-reporting.md) · [Locked secondary methods and thresholds](../../../../../docs/study-readiness/phase-06-secondary-protocol-v1.md)
