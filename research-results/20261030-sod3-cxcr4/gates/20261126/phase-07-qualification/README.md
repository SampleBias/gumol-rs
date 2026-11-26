# Phase 7 pilot qualification, 26 November 2026

## SOD3 static geometry

All four reduced comparator packages now have recoverable coordinates that pass the Phase 6 tetramer reader. Each repair changed 16 side-chain atoms. The remaining coordinates, including the metals, solvent, backbone and box, matched the frozen input exactly. The full-system energy decreased on every package. The 2,624-atom native fit completed under the original covalent and assembly-link limits. On replay all four patches reproduced the recorded Amber file hashes. A 0.001 Å edit to a stored coordinate failed the replay hash check. [Conditioning protocol](DISULFIDE_PROTOCOL.md) · [Saved coordinate patches and measurements](disulfides)

| Construct | Starting B / C disulfides (Å) | Conditioned B / C (Å) | Largest mobile force (kJ/mol/nm) |
| --- | --- | --- | ---: |
| Reference | 2.604 / 2.513 | 2.042 / 2.047 | 11.13 |
| C195S | 2.604 / 2.513 | 2.042 / 2.048 | 8.13 |
| R213G | 2.604 / 2.513 | 2.045 / 2.047 | 6.47 |
| N180A/R186A | 2.604 / 2.513 | 2.049 / 2.052 | 11.88 |

To reconstruct a coordinate file, use the Phase 3 input packages at their original paths, NumPy, and the release PME reader. Run from this evidence directory. Use a fresh output directory for each call. Omitting the replay option repeats the minimization with OpenMM 8.6.1 and the CPU platform.

```sh
repo=$(git rev-parse --show-toplevel)
reader="$repo/target/release/examples/study_core_rmsd"
python -B condition_disulfides.py SOD3_reference /tmp/sod3-reference-replay \
    --reader "$reader" --replay disulfides/SOD3_reference.json
```

The reduced hydrated zinc gate remains infeasible at the current joint force tolerance. The user authorized drafting a reference change and on 26 November elected to keep it pending review. It requires adoption and new evidence before changing the SOD3 qualification decision. [Independent arithmetic from archived force vectors](zinc-feasibility.json) · [Prospective reference proposal](ZINC_REFERENCE_PROPOSAL.md)

## CXCR4 reference pressure trial

The Phase 4 conditioned reference start 41001 completed eight CPU steps and eight semi-isotropic volume proposals at 303.15 K. The 266,965-atom system had 235,151 constraints. Six proposals were accepted and two rejected, with both lateral and normal changes represented. Wall time was 501 seconds. This exercises the full-system pressure calculation before the heating ramp. [Native results, command, source and input hashes](cxcr4-native.json) · [Prospective comparison protocol](CXCR4_TRIAL_PROTOCOL.md)

OpenMM agreed on all eight decisions and the pressure-cost and energy-change limits on both meshes. The initial fine mesh still disagreed with Gumol on 368–1,072 force components per step. The reference meshes also failed their force convergence criterion. Larger independent meshes brought every first-frame native force component inside its limit, while the 384 × 400 × 525 and 448 × 480 × 600 reference forces still differed beyond tolerance on 11,190 components. [Eight-trial comparison](cxcr4-pressure-comparison.json) · [First-frame refinement](cxcr4-first-frame-largest.json)

The final 672 × 720 × 900 and 768 × 810 × 1024 reference meshes passed the eight-trial comparison. All 6,407,160 force components passed both the native-to-fine and mesh-to-mesh criteria. On the fine mesh the largest energy-change error was 0.00014341 kJ/mol, and the largest dimensionless proposal-cost error was 0.00005710. This releases the reference start for the bounded 303.15 K heating job. [Complete refined pressure checks](cxcr4-pressure-refined.json)

To reproduce the native capture and reference calculations, use the same input hashes as the native receipt. The `work` directory holds the archived reference topology and decompressed conditioned coordinates as `system.prmtop` and `system.inpcrd`. Use the Phase 4 reference archive and the conditioned restart, then verify both SHA-256 values before running. The two mesh evaluations use separate output directories and the pinned OpenMM environment.

```sh
repo=$(git rev-parse --show-toplevel)
mem="$repo/research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/membranes"
work=$(mktemp -d)
tar -xJOf "$mem/reference.tar.xz" CXCR4_reference-41001/system.prmtop > "$work/system.prmtop"
xz -dc "$mem/conditioned/CXCR4_reference-41001/conditioned.inpcrd.xz" > "$work/system.inpcrd"
python -B -c 'from pathlib import Path; from check_cxcr4_trials import inputs; import sys; inputs(Path(sys.argv[1]))' "$work"
mkdir "$work/native"
(cd "$repo" && cargo build --release --locked --offline -p gumol --features pme --example phase2_membrane_trials)
RAYON_NUM_THREADS=4 timeout 1200 "$repo/target/release/examples/phase2_membrane_trials" \
    "$work/system.prmtop" "$work/system.inpcrd" "$work/native" --expect-atoms 266965
for level in coarse fine; do
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 OPENMM_CPU_THREADS=2 \
        timeout 1800 python -B check_cxcr4_trials.py "$work" "$level" || exit 1
done
python -B check_cxcr4_trials.py "$work" compare
```

For the dense refinement use `dense` and `dense-check` in the same loop, allow 4,500 seconds per mesh, then run `compare-dense`. For E343D use its own work directory, archive `E343D.tar.xz`, construct `CXCR4_E343D-41001`, atom count 266962 and the matching `--construct` option for every Python stage. The original failed comparison is retained above.

### E343D pressure comparison

For E343D start 41001, all eight fine-mesh checks agreed with the native forces, proposal costs and decisions. The two dense reference meshes differed beyond tolerance on four force components in step 1, four in step 2 and three in step 3. Repeating the comparison from the retained force arrays reproduced both the reference pass and the E343D failure. The prescribed 864 × 900 × 1152 follow-up produced no completed frame in either local attempt. The workstation journal recorded out-of-memory terminations at 10:00 and 10:09 Panama time on 26 November. E343D heating and its sustained benchmark remain on hold pending convergence and the subsequent starting-state checks. [E343D comparison](e343d-pressure-comparison.json) · [Follow-up mesh and limits](CXCR4_TRIAL_PROTOCOL.md#e343d-benchmark-preparation)

### Receptor and membrane measurements

The two conditioned starts have 213 POPC phosphorus atoms in each leaflet and 592 mapped receptor transmembrane backbone atoms. The script fixes leaflet membership from the starting coordinates and uses periodic distances. It measures projected box area per lipid including the protein footprint, phosphorus plane separation, six signed C–H order parameters and insertion depth. Insertion depth is the signed distance along the box z axis from the bilayer midplane to the circular mean of the transmembrane backbone z coordinates. These are baseline measurements for following the ramp and subsequent pressure segments. [Reference baseline](cxcr4-membrane-initial.json) · [E343D baseline](e343d-membrane-initial.json) · [Measurement code](membrane_observables.py) · [Periodic translation control](membrane-periodic-control.json)

For a returned reference heating run, `check_heating.py MODEL_DIR HEATING_DIR` checks all 2,000 constraint records, 200 ten-step samples, both native device counters, the final 500-step temperature screen and the minimum intermolecular heavy-atom contact in both saved frames. Use `membrane_observables.py MODEL_DIR CXCR4_reference-41001 --heating HEATING_DIR` to compare the starting bilayer with the 1 ps and 2 ps structures.

At 310.15 and 330 K, assess the receptor-bound system separately at each temperature and starting model. Retain per-step constraint and device records, proposal axes and acceptance statistics, cell dimensions, temperature blocks and structural time series. Use autocorrelation-aware uncertainty for differences between successive equilibration windows. Before examining study-temperature runs, the protocol owner must freeze the window lengths, precision and scientifically meaningful drift margins for these observables, plus the disposition for insufficient sampling. Three isolated NVT snapshots cannot establish stationarity. The pure-POPC area criterion measures a different system. [Phase 1 criteria](../../../../../docs/study-readiness/phase-01-criteria-proposal-v0.3.md) · [Grossfield et al., sampling quality](https://www.nist.gov/publications/best-practices-quantification-uncertainty-and-sampling-quality-molecular-simulations)

## Resources and decision

Read-only Hugging Face access on 26 November confirmed that the previous RTX PRO 6000 job completed and the private bucket lists its segment archive and terminal receipt. The provider lists one RTX PRO 6000 at $2.75/hour. Availability for a particular start time and the account's final bill are unverified. [Completed job](https://huggingface.co/jobs/S4MPL3BI4S/6b07322cd91f621b9308c0f0) · [Provider pricing](https://huggingface.co/docs/hub/jobs-pricing)

The user approved one CXCR4 reference 41001 heating run after all eight local pressure checks pass. The ceiling is $11 for one RTX PRO 6000 and four hours, with no automatic retry. The scope covers staging the verified inputs and worker in the existing private bucket, a 1 ps ramp from 50 to 303.15 K and a 1 ps hold. Equilibration, E343D heating and the 16 pilots require separate allocation. The staged bundle passed checksum readback. Hugging Face accepted job `6b0846b6d91f621b930b53b2` with a 14,100-second timeout. [Heating worker](heat_reference.sh) · [Job and input pins](hf-heating-job.json) · [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b0846b6d91f621b930b53b2)

For one prospective E343D benchmark, use the qualified input, four CPU threads, strict GPU, the opt-in neighbor search and the planned output cadence. Two consecutive 5,000-step intervals would yield two 10 ps frames at a 2 fs step with a checkpoint/restart between them. Verify counters, temperatures, constraints, frame contents, checkpoint lineage, restore and analysis readback. Record both interval rates, worker wall time, memory, retained bytes and restart overhead. The prior 90.19 s / 24 steps gives a scheduling estimate of 10.44 GPU-hours for these 10,000 steps. The user approved a $33 compute ceiling on 26 November for one 12-hour job on the existing private bucket after a representative E343D start is qualified. The authorization covers one attempt with no automatic retry. Runtime, storage charges and scientific suitability remain unmeasured for a qualified origin. The other constructs and temperatures still need representative capacity evidence before budgeting the 16 pilots. [Short benchmark](../../20261125/phase-07-capacity/coulomb-neighbor-comparison.json)

### Sustained benchmark

The sustained benchmark runner consumes a pinned engineering specification. Create the E343D specification from the released coordinates using the normal Phase 5 `specification` command with `--backend strict-gpu --target-host rtx-pro-6000 --ensemble nvt --timestep-fs 2 --total-steps 10000 --frame-every 5000`. The specification records the worker and all input digests. Build `study_segment` with `pme,gpu-coulomb-neighbors` and build `study_pilot_monitor` for the restored readback. Use the following command from the repository root.

```sh
python -B scripts/phase7_sustained_benchmark.py "$spec" --spec-sha256 "$approved_spec_sha256" \
    --worker target/release/examples/study_segment --monitor target/release/examples/study_pilot_monitor \
    --output "$new_benchmark_directory"
```

The runner times each interval and measures end-to-end wall time, peak worker RSS, backup, restore, monitoring and logical bytes on disk. It prints the terminal attempt digest before backup so it can also be kept outside the bucket. The two intervals cover 20 ps. The 50 ps pilot temperature-block rule first becomes evaluable on a longer trajectory. Fixed-cell timing covers the NVT path. Semi-isotropic pressure qualification and throughput require their own measurements. [Segment specification and recovery](../../../../../docs/study-readiness/phase-05-local-execution.md) · [Sustained measurement runner](../../../../../scripts/phase7_sustained_benchmark.py)

The local 342-atom water control completed the 10,000-step schedule. Its concatenated samples and both TRR frames were byte-identical to continuous integration. The final checkpoint also matched exactly. Both restored frames passed the native reader, and the monitor ingested 20 one-picosecond samples. The continuous-control verifier rejected a rebuilt executable and passed with the original digest-bound worker. [Cadence and recovery control](water-cadence-control.json)

### Pilot release

The frozen planning matrix identifies SOD3 reference and C195S, plus CXCR4 reference and E343D, at 310.15 and 330 K with two seeds per construct and temperature. All 16 entries prescribe 1 ns after equilibration. The matrix supplies a run identity for each entry. No entry yet has a scientifically released origin. [Run identities and seeds](../../20261125/phase-07-capacity/local-closeout.json)

| Scope | Evidence available | Decision still needed for pilot release |
| --- | --- | --- |
| Phase 1 protocol | Planning matrix, temperatures, seeds and engineering stop rules | Freeze model-specific limits and accept the exact equilibrated starts. |
| Phases 2 and 4, CXCR4 | Static import, CPU startup and the passing converged eight-trial comparison on reference 41001 | Complete and assess the heating ramp and hold, then qualify membrane properties, pressure and strict-device restart at both study temperatures on the pilot path. |
| Phase 3, SOD3 | All four static disulfide repairs and the quantified hydrated zinc incompatibility | Adopt a justified state and force reference, pass transfer tests, incorporate parameters and revalidate geometry on the study topologies. |
| Phases 5 and 6 | Engineering restart, backup/restore, monitored temperature blocks and analysis controls | Exercise the released inputs, actual ensemble, backend, cadence and analysis. Verify against a separately retained terminal digest and review the sampling plan. |
| Phase 7 resources | Pilot trajectory size of 11.07 GB for one copy and a bounded GPU benchmark proposal | Measure throughput and operational overhead, allocate storage and backup, and obtain acceptance of the measured budget. |

For a released run, a relative constraint error above 0.0001, non-finite state, required log or output missing, failed projection, incompatible inputs or detected corruption stops the attempt. Two consecutive 50 ps mean temperatures more than 5 K from target, using 1 ps samples, trigger a pause. A reviewed SOD3 donor distance displaced by more than 0.30 Å for five consecutive 10 ps frames triggers inspection. Receptor-bound membrane stationarity criteria at both temperatures and accepted donor identities remain open. [Prospective criteria](../../../../../docs/study-readiness/phase-01-criteria-proposal-v0.3.md)

There are zero qualified scientific pilots. Release requires accepted equilibrated origins and thresholds for the intended systems, passing production-path checks including recovery, scientific pilot evidence and acceptance of the full resource budget. Independent application validation remains deferred to final project QC. [Scientific acceptance](../../../../../docs/study-readiness/phase-07-pilots-and-capacity.md#scientific-pilot-and-resource-acceptance-gate)
