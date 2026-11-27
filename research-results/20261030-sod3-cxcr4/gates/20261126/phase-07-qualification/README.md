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

### Completed reference heating

Reference 41001 passed the bounded fixed-cell heating checks. The provider finished at 17:15 UTC on 26 November. The native worker took 8,687 s and returned both endpoint states. Its pair-force and Coulomb channels each recorded 2,001 device evaluations with zero fallbacks and errors. Across 2,000 steps with 235,151 constraints, the largest relative distance error was 1.00 × 10⁻¹⁰. The closest intermolecular heavy atoms were 0.21724 nm apart at 1 ps and 0.21494 nm at 2 ps, above the 0.20 nm limit. [Archive readback](cxcr4-heating-return.json) · [Job receipt](hf-heating-job.json)

The native mean over steps 1,501–2,000 was 299.3647 K, within 5 K of 303.15 K. The returned v1 capture preserved that mean and every tenth temperature. Recomputing the two endpoint temperatures from all saved velocities and the Amber masses gave 256.7646 K at 1 ps and 300.8060 K at 2 ps. The reader checks reconstructed temperatures and kinetic energies at one part per million to accommodate unit-conversion precision. The v2 worker also preserves the 500 consecutive temperatures so future audits can recalculate the full-window mean. [Heating worker](../../../../../examples/phase2_membrane_heating.rs) · [Temperature readback](../../../../../scripts/phase2_membrane_heating.py)

| Reference 41001 | Initial | 1 ps | 2 ps |
| --- | ---: | ---: | ---: |
| Projected area per lipid including receptor footprint (nm²) | 0.8000 | 0.8000 | 0.8000 |
| Distance between leaflet phosphorus planes (nm) | 3.8049 | 3.9307 | 4.1872 |
| Signed backbone depth relative to the membrane midplane (nm) | −0.0061 | 0.0291 | 0.0437 |

Using the initial 213-lipid leaflet assignments, zero phosphorus atoms were nearer the opposite leaflet mean in any of the three snapshots. The phosphorus plane separation grew by 0.3822 nm over the ramp and hold. Study-temperature membrane stationarity remains open.

To reproduce the combined result, use the reference model directory prepared above, the returned `heating.tar.gz` from the job's bucket prefix under `results/`, and the Python environment with NumPy and OpenMM 8.6.1. The archive SHA-256 matched the worker log, provider log and returned checksum file. The checker takes a private copy, verifies the supplied pin and exact six-file inventory, and uses those same bytes for both heating and membrane readback.

```sh
model="$work"
python -B check_heating.py "$model" "$archive" \
    --archive-sha256 ab9c333b7ff005731f15b70338a8afbc8d96ef9a821bb091aee88cc0e8639e73 \
    > reproduced-heating.json
cmp reproduced-heating.json cxcr4-heating-return.json
```

At 310.15 and 330 K, assess the receptor-bound system separately at each temperature and starting model. Retain per-step constraint and device records, proposal axes and acceptance statistics, cell dimensions, temperature blocks and structural time series. Use autocorrelation-aware uncertainty for differences between successive equilibration windows. Before examining study-temperature runs, the protocol owner must freeze the window lengths, precision and scientifically meaningful drift margins for these observables, plus the disposition for insufficient sampling. Three isolated NVT snapshots cannot establish stationarity. The pure-POPC area criterion measures a different system. [Phase 1 criteria](../../../../../docs/study-readiness/phase-01-criteria-proposal-v0.3.md) · [Grossfield et al., sampling quality](https://www.nist.gov/publications/best-practices-quantification-uncertainty-and-sampling-quality-molecular-simulations)

### Saved-state pressure diagnostic

The conditioned reference passed the pressure comparison on all three axes after applying the dispersion convention. Its largest pressure error was 0.01952 bar. All 800,895 native force components passed against the finer reference. Between the two reference meshes, 20 components exceeded the force-convergence limit (5 x, 4 y, 11 z). The largest margin above a limit occurred on the x component of zero-based atom 53,851, where 0.001465 kJ/mol/nm exceeded the 0.001008 limit. This held saved-state pressure qualification on the original grid pair.

The heated 2 ps state passed the full diagnostic. Its largest pressure error was 0.01890 bar. All 800,895 force components passed both the native-to-fine and reference-to-reference checks. Both states passed the dispersion toggle and strain checks. The original pair therefore failed the combined two-state comparison. The archived comparison contains the pressure errors and limits for all six axes and the individual failed force components. [Two-state comparison](cxcr4-saved-state-pressure.json)

Use the same model, the audited heating result, and the step-2,000 geometry file with the SHA-256 recorded in that result. The native worker evaluates each state with dispersion correction on and off. The OpenMM Reference calculation uses whole-molecule scaling, cutoff-crossing adjustments and the two prespecified meshes. Run one mesh at a time with NumPy, SciPy and OpenMM in the same Python environment. [Prospective protocol](CXCR4_TRIAL_PROTOCOL.md#molecular-pressure-on-two-reference-configurations) · [Comparison code](check_pressure_frame.py)

```sh
repo=$(git rev-parse --show-toplevel)
(cd "$repo" && cargo build --release --offline --locked -p gumol --features pme --example phase2_membrane_pressure)
worker="$repo/target/release/examples/phase2_membrane_pressure"
scratch=$(mktemp -d)
tar -xzOf "$archive" heating/state-2000.json > "$scratch/state-2000.json"
python -B check_pressure_frame.py "$model" "$scratch/conditioned" capture --worker "$worker"
python -B check_pressure_frame.py "$model" "$scratch/heated" capture --worker "$worker" \
    --heating "$scratch/state-2000.json" --audit cxcr4-heating-return.json
for state in conditioned heated; do
    for mesh in dense dense-check; do
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 OPENMM_CPU_THREADS=2 \
            timeout 4500 python -B check_pressure_frame.py "$model" "$scratch/$state" "$mesh" || exit 1
    done
    python -B check_pressure_frame.py "$model" "$scratch/$state" compare > "$scratch/$state-comparison.json"
done
```

### Conditioned force refinement

The conditioned reference passed the follow-up force comparison. All 20 original discrepancies fell within the existing limits on the finer grid. All five comparisons passed every one of the 800,895 force components. The original two-grid result remains available. The subsequent comparison passed the finite-difference derivatives on all three axes and all force components on the refined grid pair. [Refined saved-state pressure](cxcr4-conditioned-pressure-refinement.json) [Refined force results and resource measurements](cxcr4-conditioned-force-refinement.json) · [Original pressure results](cxcr4-saved-state-pressure.json)

| Comparison | Components outside tolerance | Highest fraction of a component’s tolerance |
| --- | ---: | ---: |
| Archived fine grid to new grid | 0 | 91.81% |
| Archived fine grid to translated new grid | 0 | 86.88% |
| New grid to its half-cell translation | 0 | 99.08% |
| Gumol to new grid | 0 | 40.45% |
| Gumol to translated new grid | 0 | 36.12% |

The closest component was z on zero-based atom 71,941 in the translation check. Its absolute difference was 0.0009933694 kJ/mol/nm against a limit of 0.001002631. The split OpenMM control reproduced the full-system archived fine forces to 4.10 × 10⁻¹² kJ/mol/nm. Both refined runs used 11.13 GiB peak RSS. The smaller observed memory reserve was 716 MiB. The stock Reference PME implementation stores a complex double per grid entry. [OpenMM source at the measured revision](https://github.com/openmm/openmm/blob/b399af4/platforms/reference/src/SimTKReference/ReferencePME.cpp)

The follow-up uses the conditioned force capture and archived grids from the saved-state procedure above. In a new output directory, prepare the two direct-force arrays and run the three stock OpenMM Reference workers sequentially. The final command rechecks the original archive pins and all five component comparisons from the retained arrays. A nonzero comparison exit preserves the failed components in its JSON output. Timings and memory depend on the workstation. [Prespecified grid, control and limits](CXCR4_TRIAL_PROTOCOL.md#conditioned-reference-force-refinement) · [Force comparison program](refine_conditioned_forces.py)

```sh
out="$scratch/conditioned-refinement"
python -B refine_conditioned_forces.py prepare "$model" "$scratch/conditioned" "$out" || exit 1
for stage in control refined translated; do
    OPENBLAS_NUM_THREADS=1 python -B refine_conditioned_forces.py measure "$model" "$scratch/conditioned" "$out" "$stage" || exit 1
done
python -B refine_conditioned_forces.py compare "$model" "$scratch/conditioned" "$out" > "$scratch/force-refinement.json"
```

The study-temperature engineering criteria, archived short-trajectory controls and SOD3 zinc decision are recorded in the [model qualification assessment](MODEL_QUALIFICATION.md).

E343D 41001 passed the prescribed finer-grid comparison on all eight trials. The first reference GPU run reproduced the trajectories, checkpoints and pressure decisions but exposed differences in its physical sample logs. After correcting the order of pair-energy summation, both study-temperature runs passed the full engineering restart comparison, including all 64 physical step records. [Qualification results and compute use](MODEL_QUALIFICATION.md#gpu-verification-after-ordered-summation)

## Resources and decision

Read-only Hugging Face access on 26 November confirmed that the previous RTX PRO 6000 job completed and the private bucket lists its segment archive and terminal receipt. The provider lists one RTX PRO 6000 at $2.75/hour. Availability for a particular start time and the account's final bill are unverified. [Completed job](https://huggingface.co/jobs/S4MPL3BI4S/6b07322cd91f621b9308c0f0) · [Provider pricing](https://huggingface.co/docs/hub/jobs-pricing)

The user approved one CXCR4 reference 41001 heating run after all eight local pressure checks pass. The ceiling is $11 for one RTX PRO 6000 and four hours, with no automatic retry. The scope covers staging the verified inputs and worker in the existing private bucket, a 1 ps ramp from 50 to 303.15 K and a 1 ps hold. Equilibration, E343D heating and the 16 pilots require separate allocation. The staged bundle passed checksum readback. Hugging Face accepted job `6b0846b6d91f621b930b53b2` with a 14,100-second timeout. [Heating worker](heat_reference.sh) · [Job and input pins](hf-heating-job.json) · [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b0846b6d91f621b930b53b2)

The completed job used one attempt. Its creation-to-finish interval was 8,821.37 seconds. Rounding that interval up to 148 minutes at the recorded $2.75/hour gives a compute estimate of $6.78. Final billing remains unverified. The bundled heating worker source matches that file at revision `85f0dbd`. The cloud-built executable SHA-256 was `4b3cb5e28fb22b12829159acfdf70b3fd086dcb0af4ad699cdc363846041708f`. [Completed run](https://huggingface.co/jobs/S4MPL3BI4S/6b0846b6d91f621b930b53b2)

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
| Phases 2 and 4, CXCR4 | Static import, CPU startup, converged eight-trial comparison and bounded 303.15 K heating on reference 41001 | Qualify membrane properties, pressure and strict-device restart at both study temperatures on the pilot path. |
| Phase 3, SOD3 | All four static disulfide repairs and the quantified hydrated zinc incompatibility | Adopt a justified state and force reference, pass transfer tests, incorporate parameters and revalidate geometry on the study topologies. |
| Phases 5 and 6 | Engineering restart, backup/restore, monitored temperature blocks and analysis controls | Exercise the released inputs, actual ensemble, backend, cadence and analysis. Verify against a separately retained terminal digest and review the sampling plan. |
| Phase 7 resources | Pilot trajectory size of 11.07 GB for one copy and a bounded GPU benchmark proposal | Measure throughput and operational overhead, allocate storage and backup, and obtain acceptance of the measured budget. |

For a released run, a relative constraint error above 0.0001, non-finite state, required log or output missing, failed projection, incompatible inputs or detected corruption stops the attempt. Two consecutive 50 ps mean temperatures more than 5 K from target, using 1 ps samples, trigger a pause. A reviewed SOD3 donor distance displaced by more than 0.30 Å for five consecutive 10 ps frames triggers inspection. Receptor-bound membrane limits have a prospective engineering freeze. Their scientific acceptance, adequate trajectories at each temperature and the SOD3 donor decisions remain open. [Prospective criteria](../../../../../docs/study-readiness/phase-01-criteria-proposal-v0.3.md)

There are zero qualified scientific pilots. Release requires accepted equilibrated origins and thresholds for the intended systems, passing production-path checks including recovery, scientific pilot evidence and acceptance of the full resource budget. Independent application validation remains deferred to final project QC. [Scientific acceptance](../../../../../docs/study-readiness/phase-07-pilots-and-capacity.md#scientific-pilot-and-resource-acceptance-gate)
