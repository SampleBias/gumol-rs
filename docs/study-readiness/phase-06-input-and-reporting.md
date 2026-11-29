# Phase 6 segment and report formats

The production-format adapter reads a normalized post-equilibration NVT trajectory. It takes a manifest path, its expected SHA-256 and the locally built `study_core_rmsd` reader. A run uses one fixed orthorhombic cell, 2 fs steps, 5,000 steps per frame and 10,000,000 total steps. The production clock starts at the accepted equilibration boundary. The copy and checksum checks use private temporary storage. Set `TMPDIR` to a volume with room for the complete set of segments. Existing Phase 5 engineering backups have a separate verified entry point. [Screen adapter](../../scripts/phase6_screen.py) · [Engineering adapter](../../scripts/phase6_core.py)

## Screen manifest v1

For structural measurements from a restored Phase 5 version 3 specification, supply the pinned origin digest to the engineering adapter as well as the terminal record digest. Its readout includes the release identity and the checkpoint, step interval and TRR digest for each segment. Version 1 and 2 backups retain their existing conditioned-model checks. [Origin-bound execution and analysis procedure](phase-08-application-audit.md#local-engineering-rehearsal)

The manifest is a JSON object. File references have a `path` (relative to the manifest or absolute) and the SHA-256 of its bytes in `sha256`. Obtain the expected manifest digest from the producer through the project's accepted evidence process. A checksum identifies bytes. The scientific review supplies their authority.

| Field | Required content |
| --- | --- |
| `kind`, `ensemble` | `phase6-post-equilibration-screen-v1`, `fixed-cell-nvt` |
| `cell` | The exact Phase 1 screen `protein`, `construct`, `temperature_K` string and integer `replicate` |
| `matrix_sha256`, `velocity_seed`, `thermostat_seed` | The approved matrix digest and both streams for that row |
| `model_start` | CXCR4 coordinate seed 41001 or 41002. Omit for SOD3. |
| `timestep_fs`, `frame_every` | 2 and 5000 |
| `topology`, `coordinates`, `selection` | File references for the Amber topology, released coordinates and the ordered one-based backbone indices |
| `equilibration` | File reference to the release record with `kind=phase6-equilibration-release-v1`, the same `cell`, `accepted=true`, `topology_sha256` and `coordinates_sha256` |
| `segments` | Ordered array. Each entry has file references named `record` and `trr`. |

A segment record has `kind=phase6-screen-segment-v1`, the same `cell`, `equilibration_sha256`, `trr_sha256`, `previous_record_sha256`, and integer `start` and `end` steps. The first starts at zero and has a null predecessor. Every subsequent record names the preceding record's SHA-256 and starts at its end. Each segment includes the next scheduled frame through its own end, inclusive. Native readback checks all times, step identities, atom counts, frame counts and fixed cells. The supplied topology and atom selection must match the mapped study model. Any future replacement model needs updated mapping evidence. The rehearsal uses distinct manifest, origin, segment, measurement and review kinds. The complete executable example creates a 2,000-frame synthetic stream. [Rehearsal and manifest writer](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/check_screen_rehearsal.py)

On a clean checkout, the screen reader obtains each SOD3 site map from the checksum-pinned Phase 6 reference record. It checks the protocol, topology, selection and source atom-map identities. To recompute the map from a Phase 3 solute atom table, supply the package directory with `--panel DIRECTORY`. [Archived mappings](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/secondary-reference.json)

### Assemble and read a screen

Obtain the expected origin and terminal record digests from the producer's retained receipts. Supply the normalized record and TRR pairs in chronological order. A new CXCR4 origin can carry its integer `model_start`. For an older CXCR4 origin, supply the start from its preparation record using `--model-start`. The two starts can share a topology and selection. SOD3 uses the construct identity alone.

```sh
python3 -B scripts/phase6_screen_manifest.py screen.json \
    --origin origin.json --origin-sha256 "$origin_pin" --terminal-sha256 "$terminal_pin" \
    --topology system.prmtop --coordinates system.inpcrd --selection selections \
    --segment part-1.json part-1.trr --segment part-2.json part-2.trr > manifest-receipt.json
pin=$(python3 -c 'import json; print(json.load(open("manifest-receipt.json"))["sha256"])')
python3 -B scripts/phase6_screen.py screen.json --sha256 "$pin" \
    --reader target/release/examples/study_core_rmsd > measurement.json
```

The assembler verifies file digests, chain order and the 20 ns schedule before publishing to a new path. It records relative file references and looks up the planned random streams in the approved matrix. The origin determines the evidence class. The measurement step performs native frame and geometry checks. The run producer retains responsibility for evidence of the streams and settings actually used. Engineering attempt records have their own backup format. [Manifest assembler](../../scripts/phase6_screen_manifest.py)

### Read a restored engineering backup

Use the same trusted Phase 5 worker that produced the backup and its separately retained terminal record digest. Pass `--model-start 41001` or `41002` for CXCR4. For SOD3, the adapter checks all three input pins against the archived disulfide-conditioned construct, maps the two dimer anchors and uses the 2,624-atom fit. Add `--secondary` for the mapped structural observables. Every result from this entry point carries `screen_eligible=false`. The four SOD3 models have static replay evidence. A propagated SOD3 backup awaits metal qualification. [Replay and measurements](phase-08-application-audit.md#conditioned-sod3-readback)

```sh
python3 -B scripts/phase6_core.py "$backup" --record-sha256 "$terminal_pin" \
    --worker "$original_worker" --reader target/release/examples/study_core_rmsd --secondary
```

## Comparative reports

Run `python scripts/phase6_report.py INDEX.json --sha256 DIGEST` using an environment with NumPy and SciPy. The index kind is `phase6-screen-index-v1`. Each item of `replicas` contains `cell` and `state`. A completed cell supplies `measurement`, `manifest` and `review` file references. A review record has `kind=phase6-screen-review-v1`, the same `cell`, the `measurement_sha256` and four Boolean `gates` for model, sampling, chemistry and safety. A failed cell supplies its reason. An absent cell appears as missing. Keep each attempt and its lineage in the execution archive. The index contains the disposition of each planned replica. Select the disposition before comparing outcomes. [Report command](../../scripts/phase6_report.py)

The JSON contains the 80-row replica table, four primary contrast rows, family decisions, and a standalone Vega-Lite interval figure under `interval_figure`. Each measured row traces to its input, origin and review digests and includes the mean secondary values, occupancies and ordered RMSF table. Point estimates, pointwise intervals, Holm-adjusted tests and bootstrap sensitivities come from the primary protocol. The figure omits unassessable contrasts and the table retains their reasons. Synthetic statistics and rehearsal reports identify their evidence class. Only a qualified study screen can furnish a scientific comparison. [Secondary and sampling protocol](phase-06-secondary-protocol-v1.md)

### Four-construct manuscript

Pass `--design manuscript-v1` to the manifest assembler, trajectory reader and reporter for SOD3 reference/C195S and CXCR4 reference/E343K. Omitting the option selects the historical eight-construct workflow. The manuscript screen has five production replicas per construct at each of two temperatures. Its matrix SHA-256 is `b9291cdf2b5e8727dbf083aa9318e6cb8f1f9dac3e96d8e3ffc113b219fd0c9d`. [Run assignments](manuscript-matrix-v1.csv) · [Statistical amendment](manuscript-amendment-v1.md)

For manuscript runs, include `matrix_sha256`, `velocity_seed` and `thermostat_seed` in the producer's equilibration release (or synthetic origin) along with the fields above. Use the values assigned to the matching **screen** row. The manifest and reader check those fields before accepting the segment chain. Include `matrix_sha256` in the report index. For each completed replica, supply the pinned measurement, manifest and review as in the historical format. The reporter verifies the design, the streams recorded in the manifest and the evidence class. Failed attempts carry their reason. The replica table includes the planned streams even for missing attempts.

With Python, NumPy, SciPy and `vl-convert-python` (tested with 1.9.0.post1), these commands reproduce the synthetic manuscript example from the repository root. Choose a new output directory.

```sh
python -B docs/study-readiness/check_manuscript_amendment.py emit-synthetic > synthetic-input.json
python -B scripts/phase6_report.py synthetic-input.json --design manuscript-v1 \
    --sha256 8b45b3da2a5b8233432f974e372981a448618c6a8e33c8bfb7c45bd73bf291e0 \
    --output-dir synthetic-report > /dev/null
```

For a measured index, use the same report command with its path and independently retained digest. The command writes `replicas.csv`, `contrasts.csv`, `figure.pdf`, its `figure.vl.json` source and the full `report.json`. Each figure mark comes from a replica or contrast row. The input digest and cell identity trace synthetic values back to the rehearsal. Measured rows also retain the measurement, manifest and review digests. Omitting `--output-dir` writes the JSON report and figure specification to stdout and requires only NumPy and SciPy.

Each replica with 2,000 valid RMSD frames has two sampling diagnostics in the JSON replica row and in `replicas.csv`. `temporal_slope_angstrom_per_ps` is the signed ordinary least-squares slope of RMSD against recorded time (ps), fitted with an intercept over all frames. `within_replica_variance_angstrom2` is the sample variance of those RMSDs in Å², with denominator 1,999. A constant trace yields zero for both. A complete valid trace retains both values if a qualification gate fails. Missing, failed, short or invalid traces omit the values in JSON and have empty CSV cells. The four-arm inference continues to use the means of qualified replicas. [Manuscript sampling assessment](manuscript-text-v1.md)

The PDF shows usable replica means and the two variant-minus-reference differences in thermal response, with pointwise 95% intervals in Å. The complete synthetic fixture yields −0.400 Å for SOD3 C195S and 0.000 Å for CXCR4 E343K. A missing, failed or unqualified replica makes its comparison unassessable. The reports retain any assessable descriptive estimate and withhold both Holm-adjusted p-values and directional decisions when either comparison is unassessable. Synthetic outputs identify their evidence in the tables and figure title.
