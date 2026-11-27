# Study-model qualification, 26–27 November 2026

## CXCR4 membrane screen

Freeze CXCR4-MEM-20261126-v1 for engineering use on the receptor-bound POPC systems. Its SHA-256 is `a693bb056b6d194b18e40a86c08ecd4099852b85625b144a0dbb7ac110ec15b2`. The conditioned coordinates, the 303.15 K heating diagnostics and earlier short recovery results were already known. The freeze preceded analysis of the study-temperature membrane trajectories in this assessment. The numerical margins are engineering choices. Independent scientific review can assess their suitability before study release. [Frozen values](cxcr4-membrane-criteria-v1.json) · [Change control](../../../../../docs/study-readiness/phase-01-change-control-v0.2.md)

Assess each construct, starting preparation, seed and temperature separately. Begin each qualification chain at its declared origin and omit step zero. Use semi-isotropic molecular NPT at 1 bar, a 1 fs step and 10 ps output. Compare frames 1–400 with 401–800, corresponding to two consecutive 4 ns windows. Use those windows even if more data become available. A revised origin or window definition needs a new version and the earlier result remains available.

| Observable | Maximum between-window drift |
| --- | --- |
| Projected box area divided by 213 lipids per leaflet, including the receptor footprint | 0.020 nm² per lipid |
| Distance between the periodic phosphorus leaflet means | 0.10 nm |
| Signed displacement of the 592 transmembrane backbone atoms' center from the midplane | 0.10 nm |
| Signed C–H order at positions 4, 8 and 12 on each POPC chain, six separate channels | 0.020 per channel |

These limits bound changes within one receptor-containing preparation. Assign each phosphorus to its starting leaflet. A phosphorus closer to the opposite mean triggers inspection. The six order channels use the same named C–H bonds, sign convention and bilayer normal in every frame. Validation against experiment would need a matched composition, temperature, observable definition and uncertainty. [Lipid21 validation](https://pubs.acs.org/doi/10.1021/acs.jctc.1c01217) · [POPC simulations containing a GPCR](https://academic.oup.com/bcsj/article/94/10/2569/7334943)

Estimate statistical inefficiency separately per window by the existing positive-pair estimator. Require at least 20 effective frames and inefficiency at most 10 frames. For each of nine channels, use eight 50-frame block means per window. Form two-sided Student intervals with seven degrees of freedom and per-tail probability 0.05/36 across the 18 window means. Sum the two half-widths for a conservative interval on the difference, without assuming the adjacent windows are independent. Its half-width must be at most half the stated margin, and the entire interval must lie within that margin. Constant series, unresolved correlations and insufficient precision keep the screen open. The interval is approximate and depends on the block means adequately sampling the process. [Sampling diagnostics](https://pubs.acs.org/doi/10.1021/acs.jctc.5b00784)

The evaluator verifies worker and input digests, segment ancestry, trajectory clocks, cell geometry and atom mappings. Run from the repository root with a Python environment containing NumPy, SciPy and OpenMM. Supply the terminal receipt saved separately from the segments. It reports each channel and a separate eligibility decision.

```sh
cargo build --locked --release --features pme --example study_membrane_frames
python -B "$gate/check_membrane_stationarity.py" --reader target/release/examples/study_membrane_frames \
  --worker "$worker" --model-start 41001 --terminal-sha256 "$terminal" "$segment1" "$segment2"
```

Passing this structural screen covers the measured windows. Study qualification additionally requires compatible pressure and finite-difference force results, a verified device checkpoint and backup continuation, and the temperature monitor. The existing monitor pauses after two consecutive 50 ps block means more than 5 K from target using 1 ps samples. Keep the original constraint, integrity and stop rules. [Study pilot and resource rules](README.md#pilot-release)

## Pressure and restart controls

The archived E343D 41002 CPU NVT chains at 310.15 K and 330 K each contain two frames at 0.004 and 0.008 ps. Both pinned chains and selections passed readback. The evaluator rejected both for study qualification. The proposed RTX PRO 6000 engineering control uses conditioned reference 41001, replicate one at each temperature, one pressure proposal every four steps, 32 steps, a checkpoint at step 16, an uninterrupted comparator and a fresh continuation from the backed-up prefix. Record both axes, signed work, independently recomputed Metropolis costs, physical samples, TRR and checkpoint hashes. Process-local device counters are checked on every integration step. The reference molecule count is 64,426. A 0.032 ps trajectory can demonstrate restoration and pressure work. Assess pressure stationarity over the full study windows. [Archived readback](study-temperature-membrane-controls.json) · [Restart runner](../../../../../scripts/phase7_study_temperature_probe.py)

Two additional full-size CPU runs used the same conditioned 41001 reference, a 1 bar semi-isotropic barostat, 1 fs steps and the matching temperature-specific seed assignments. Both resumed at step 4 and ended at step 8. Each TRR segment supplied its scheduled frame. All four reconstructed proposal costs agreed with the recorded native costs to within 1.38 × 10⁻⁷. At 310.15 K the lateral and normal proposals were both rejected. At 330 K both proposals were normal and both were accepted. The largest relative constraint error stayed below 1.01 × 10⁻¹⁰. [Pinned NPT chains, membrane frames and pressure decisions](cxcr4-study-temperature-npt-controls.json)

| Thermostat target | Temperature at step 8 | Phosphorus separation at steps 4 and 8 | Phosphorus crossing counts |
| --- | --- | --- | --- |
| 310.15 K | 138.71 K | 3.80504 and 3.80515 nm | 0, 0 |
| 330 K | 147.44 K | 3.80502 and 3.80513 nm | 0, 0 |

These 0.008 ps controls started from conditioned coordinates and initialized velocities. Their snapshots provide startup measurements. Each contributes zero complete 50 ps temperature blocks or 4 ns membrane windows. A separate byte-level read of four archived TRR frames reproduced 74,532 sampled coordinate components from the Rust reader exactly in nm, together with cell diagonals and timestamps.

The pinned native diagnostic read the final positions, velocities and cell from each verified NPT checkpoint. It applied the original diagnostic half-kick and velocity projection. At the 310.15 K setting the diagonal pressures were -1,976.7, -1,805.3, -1,900.7 bar (x, y, z). At the 330 K setting they were -1,845.0, -1,683.9, -1,792.1 bar. Both single-state tensors are far from 1 bar. The trajectories are too short for an ensemble pressure estimate. [Saved endpoint tensors and hashes](cxcr4-study-temperature-pressure.json) · [Checkpoint measurement](measure_checkpoint_pressure.py)

The provider lists the 96 GB RTX PRO 6000 at $2.75/hour. The approved engineering budget covered one attempt with a two-hour ceiling ($5.50 compute), including compilation, both temperatures and archive return. The approved 32 GB CPU allocation at $0.03/hour covered the eight-trial E343D mesh comparison for at most $0.09 over three hours. The two compute ceilings totaled $5.59. There are no reserved host-hours for the complete membrane screen. One 8 ns arm at each temperature entails 16 million steps in total. As an order-of-magnitude comparison, extrapolating the earlier 303.15 K heating worker's 8,687 s for 2,000 steps gives about 19,305 GPU-hours and $53,089 for that single preparation across two temperatures. NPT throughput, infrastructure overhead, storage and additional study preparations can change this substantially. Use sustained NPT measurements for a funding decision. [Job pricing](https://huggingface.co/docs/hub/en/jobs-pricing) · [Heating timing](cxcr4-heating-return.json)

### GPU return on 27 November

The RTX PRO 6000 ran reference 41001 for 32 steps at each thermostat setting. The split at step 16, the uninterrupted control and a continuation from the restored checkpoint all reached step 32. At each setting, the trajectory and final checkpoint matched byte for byte across both comparisons. The physical sample records differed even after removing process-local device counters. The engineering restart criterion therefore failed at both settings. An independent download verified each archive against the provider log, restored its two segments and checked every artifact against the terminal record. [Per-arm hashes, comparisons and measurements](cxcr4-rtx-npt-restart.json) · [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b098be96c5d61fff1892e02)

| Thermostat setting | Accepted / rejected proposals | Final sampled temperature | Phosphorus leaflet separation across eight frames |
| --- | ---: | ---: | ---: |
| 310.15 K | 5 / 3 | 152.61 K | 3.80504–3.80548 nm |
| 330 K | 7 / 1 | 162.17 K | 3.80502–3.80539 nm |

Both lateral and normal proposals occurred in each arm. All 16 decisions reproduced from the returned split segments. The largest absolute Metropolis cost discrepancy was below 1.38 × 10⁻⁷ against the 0.001 limit. Both GPU force counters advanced on every step with zero fallbacks and errors. No mapped phosphorus crossed the opposite leaflet mean in the 16 frames. Each 0.032 ps startup provides zero complete temperature blocks or membrane-stability windows.

The returned backups contain the split sample logs. Only hashes and pressure summaries were retained for the other sample streams, which prevents locating the first differing physical field from this run. The updated worker saves the uninterrupted and restored-continuation sample files and prints their hashes for that comparison on a future run. [Archive wrapper](temperature_restart.sh)

A local control held the returned starting coordinates and neighbor list fixed and evaluated the same pair energy eight times per process. The original four-thread evaluation produced five distinct floating-point values. The ordered reduction reproduced the original single-thread result bit for bit in all eight four-thread evaluations. The regression also exercises a rebuilt list with different zero-contribution pairs. This isolates one source of numerical variation. The repaired worker was then tested on the RTX PRO 6000. [Control inputs, probe source and 64-bit results](cxcr4-pair-energy-repeatability.json)

### GPU verification after ordered summation

Reference 41001 passed the frozen engineering restart criterion at both thermostat settings with the repaired worker. The independent replay matched all 64 physical step records against uninterrupted integration. Both 16-step continuations from a restored checkpoint reproduced their original sample files byte for byte. The continuous and split runs produced identical trajectories and final checkpoints at each setting. Both returned two-segment backups verified against their provider-published terminal hashes. [Results, hashes and membrane frames](cxcr4-rtx-ordered-restart.json) · [Repaired GPU job](https://huggingface.co/jobs/S4MPL3BI4S/6b09a9f354072e8b716a16fb)

| Thermostat setting | Accepted / rejected proposals | End temperature | Uninterrupted 32-step loop |
| --- | ---: | ---: | ---: |
| 310.15 K | 5 / 3 | 152.61 K | 372.3 s |
| 330 K | 7 / 1 | 162.17 K | 354.4 s |

All 16 pressure decisions reproduced with a maximum cost discrepancy of 1.37e-07 against the 0.001 limit. Both GPU force channels advanced on every step without fallbacks or errors. No phosphorus crossed the opposite leaflet mean in the 16 frames. Each startup lasted 0.032 ps, yielding zero complete 50 ps temperature blocks or 4 ns membrane windows.

The single rerun took 38 provider minutes rounded up, an estimated $1.74 against its $2.75 ceiling. Total estimated compute for the three attempts was $3.40 against $8.34 approved. These estimates use the provider clock and catalog rates.

For local replay of a run with all three sample streams, use the terminal record and the two sample hashes printed in the provider log. The checker verifies the backup, validates GPU counters within each process and compares every physical field with the uninterrupted control. It also compares the restored continuation's sample bytes with the original second segment. [Sample replay checker](check_rtx_restart_samples.py)

```sh
python -B "$gate/check_rtx_restart_samples.py" "$backup" "$uninterrupted" "$continued" \
    --terminal-sha256 "$terminal_pin" --uninterrupted-sha256 "$uninterrupted_pin" \
    --continued-sha256 "$continued_pin"
```

### E343D mesh and conditioned pressure derivatives

The original E343D 41001 comparison reproduces byte-for-byte. The two reference meshes disagree on four, four and three force components in steps 1–3, respectively. All 11 occur on the same four POPC phosphorus atoms across the three steps (Amber atoms 24235, 34687, 41923 and 72877). The largest excess over its component limit is 0.0001691 kJ/mol/nm. [Per-component replay](e343d-grid-components.json)

The native forces, pressure proposal energies, costs and decisions pass on the prior fine mesh for every step. The prescribed follow-up compares all eight trials on 768 × 810 × 1024 and 864 × 900 × 1152, with both old and proposed energies. Keep the original absolute and relative force limits. For the separate CXCR4 reference pre-heating pressure frame, compare 768 × 810 × 1024 and 800 × 840 × 1050 at both prescribed finite-difference strains on each axis, using the archived on/off native pressure states. [Original tests](CXCR4_TRIAL_PROTOCOL.md) · [E343D discrepancies](e343d-pressure-comparison.json) · [Reference pre-heating force convergence](cxcr4-conditioned-force-refinement.json)

The conditioned CXCR4 reference 41001 passed the refined pair on all 800,895 native and reference force components, both strains and all three pressure axes. Absolute native pressure errors were 0.01919, 0.01951 and 0.01836 bar. The full stock OpenMM Reference run took 892 s with 11.49 GiB peak RSS. [Saved-state pressure refinement](cxcr4-conditioned-pressure-refinement.json)

A stock OpenMM Reference complex-double mesh requires about 13.35 GiB at the E343D follow-up size before any topology, trajectory or runtime workspace. A Linux launcher can retain the first 8 GiB of the grid in anonymous RAM and map the excess onto a private scratch file. All reference energies and forces still come from the installed OpenMM library. Verify a small mesh against ordinary allocation and reproduce the full archived first trial on the fine mesh before trusting the new allocation path. Use a fresh work directory on a disk-backed filesystem. Build against the headers and shared library for the same Python version as the pinned OpenMM environment. Both local allocation variants matched the small control exactly. Both reached the 20-minute full-size control limit before producing a reference force array. Use ordinary allocation on a 32 GB worker for the prescribed eight trials. The commands below preserve the local experiment for replay. [Measured memory and time limits](e343d-local-grid-attempts.json)

```sh
c++ -O2 -std=c++17 -Wall -Wextra -Werror -I/usr/include/python3.12 "$gate/disk_grid_reference.cpp" \
  -Wl,--export-dynamic -lpython3.12 -o "$work/disk-grid"
"$work/disk-grid" "$work" extra "$python" -B "$gate/check_cxcr4_trials.py" "$e343d" extra --construct CXCR4_E343D-41001
"$python" -B "$gate/check_cxcr4_trials.py" "$e343d" compare-extra --construct CXCR4_E343D-41001
"$python" -B "$gate/check_pressure_frame.py" "$reference" "$conditioned_state" compare-refined
```

### E343D finer grid on 27 November

The 32 GB CPU worker ran all eight pressure trials on the prescribed 864 × 900 × 1152 grid using stock OpenMM Reference. Comparing the returned force arrays with the archived 768 × 810 × 1024 arrays resolved all 11 original discrepancies. Across 6,407,088 force components there were zero failures for mesh convergence and zero for Gumol versus the finer reference. The closest mesh comparison used 87.50% of its component tolerance. Both axes occurred, all eight pressure decisions matched (six accepted, two rejected), and the largest cost error was 0.00004340 against the limit of 0.001. E343D 41001 passed its pre-heating pressure-trial criterion. [Worker and independent component recount](e343d-finer-grid.json) · [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b099cc254072e8b716a0857)

The worker used 15.18 GiB peak child RSS. For the first two approved jobs, rounding each provider runtime up to a minute gives 36 GPU minutes and 17 CPU minutes, about $1.66 total compute against the approved $5.59. The estimate uses the provider clock and catalog rates. The final invoice remains unverified. [GPU receipt](cxcr4-rtx-npt-restart.json) · [CPU worker](e343d_reference_worker.py)

## SOD3 zinc disposition

**Hold all SOD3 study origins.** Under the user's delegation of scientific judgment, retain the published failures and select the proposed embedded, oxidized-state reference for feasibility work only. On the two archived reduced, hydrated Zn sites the minimum possible worst error against both force methods is 0.011180 and 0.005739 hartree/bohr. Both exceed 0.005. This follows directly by taking half the Euclidean distance between the original force vectors. No parameter adjustment can satisfy that joint criterion at either site. The dry reduced MP2 projection supplies one directional control. The 2JLP structure supplies a ligand geometry for the human protein. Selection of a hydrated oxidized Cu(II)/Zn(II) target still requires state, protonation and water evidence. [Recomputed bounds and resource estimate](sod3-zinc-decision.json) · [2JLP deposition](https://www.rcsb.org/structure/2JLP) · [SOD3 catalytic-state calculations](https://pubmed.ncbi.nlm.nih.gov/28686842/)

The archived 104-atom oxidized, hydrated first-shell geometry has charge +2 and a doublet assignment. With a conventional dense unrestricted representation and the recorded illustrative frozen cores, one opposite-spin doubles tensor would occupy about 107 GiB with def2-SVP and 790 GiB with def2-TZVPP. Integral storage, other amplitudes, iterations, triples and uncertainty calculations require additional resources. These figures describe that implementation choice. No qualifying force calculation was performed. Release requires state-specific Cartesian Cu and Zn vectors, bounded reference uncertainty, transfer to held-out geometries, revalidation of the study topologies and the recorded independent review. [Method proposal and acceptance rule](ZINC_REFERENCE_PROPOSAL.md)
