# Phase 5 local execution and recovery

The local CPU runner passed exact restarts on water, a lipid membrane and the prepared CXCR4 reference. Each row compares fresh processes on one Linux host against an uninterrupted control. Concatenated TRR bytes, all per-step samples and the complete terminal checkpoint matched. A separate process verified the restored chain against the original terminal digest for each row. [Comparison receipts, original specifications and file hashes](local-recovery.json)

| Engineering system | Atoms | Constraints | Temperature target | Steps | Split after step | Pressure decisions, accepted / rejected | Peak native RSS, GiB¹ |
| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| TIP3P water · NVT | 342 | 342 | 303.15 K | 12 | 5 | — | 0.03 |
| TIP3P water · NPT | 342 | 342 | 303.15 K | 128 | 4, 9 | 29 / 3 | 0.04 |
| POPC membrane · NPT | 32,512 | 25,856 | 303.15 K | 8 | 4, 5 | 1 / 1 | 1.47 |
| CXCR4 reference 41001 · NVT | 266,965 | 235,151 | 50 K | 2 | 1 | — | 8.89 |

¹ Maximum Linux child high-water mark across that case’s segmented and uninterrupted runs. All cases used one Rayon thread, 1 fs steps and one frame per step. The receptor case covers two femtoseconds of fixed-cell startup. The pure lipid case uses the saved Phase 2 preparation and its actual 303.15 K target. The water case covers both accepted and rejected pressure proposals on and between restart boundaries. [Numerical settings and reproduction commands](../../../../../docs/study-readiness/phase-05-local-execution.md)

The POPC topology and starting-coordinate hashes match the Phase 2 membrane control. Its manifest, matrix and selection text are included in the machine-readable record alongside the input hashes. The portable water fixture and the reference replay commands are available in the local contract. [Phase 2 membrane input provenance](../../20261109/phase-02-build/popc-membrane-trial-reference-result.json) · [Local contract](../../../../../docs/study-readiness/phase-05-local-execution.md)

## What failed during development

Fresh processes initially wrote different terminal checkpoints for both larger systems. All TRR frames already matched, and the membrane temperatures began to differ in double precision before the first restart. Bonded forces used randomized hash-set iteration, and the neighbor-list order depended on the spatial bins at rebuild. Bonded terms and neighbor pairs now accumulate in atom-index order. With atom ordering alone, the membrane checkpoint matched exactly, but the energy change for the final pressure proposal still differed by about 2.8 × 10⁻¹⁴ internal energy units. The single-thread path now sums pair energies and virials in sequence so rebuilt lists with different numbers of zero-contribution skin pairs give the same result. The original failure hashes and the post-repair comparisons are preserved together. [Before and after](local-recovery.json)

## Execution and storage evidence

The planner reproduced the 16 pilot and 80 screen rows and all 192 approved velocity and thermostat seed assignments. Eleven runner tests exercised interrupted supervision, partial trajectories, failed writes and synchronization, OS resource caps, source replacement and restoration, bad parent digests, swapped checkpoints, isolated retries, and replay after removing the original inputs. A CPU-only worker rejected strict GPU execution. [Runner tests](../../../../../scripts/test_study_attempt.py) · [Phase 1 matrix](../../../../../docs/study-readiness/study-matrix-v0.1.csv)

The release integration suite passed 161 tests. The PME-enabled core, input and simulation libraries passed 614 tests. Their pre-existing one-nanosecond drift test is marked ignored. Formatting and CPU Clippy passed, and the PME/GPU worker passed strict Clippy compilation. The first workspace-wide check found a missing Cargo feature declaration on the new example. The corrected workspace builds with its default features, and the PME release executable has the same SHA-256 as the four measured runs. [Counts and log hashes](local-recovery.json)

Local publication, backup and restoration were exercised on Btrfs under an operator-controlled account. The full raw attempt trees, numerical controls and terminal pins are retained in the local evidence workspace. The compact record identifies the exact worker, supervisor, runtime libraries, inputs, peak memory, wall time and output hashes. [Machine-readable evidence](local-recovery.json)

## Fixed-cell 2 fs and continuation from a restored backup

Water and the 32,512-atom pure POPC control each ran at 310.15 K and 330 K with the draft fixed-cell timestep. Water completed 48 steps (96 fs) with a frame every four steps. POPC completed 12 steps (24 fs) with a frame every two steps. Each run crossed two fresh-process restarts. At both temperatures, the concatenated trajectory, every sample and the final checkpoint matched the uninterrupted control byte for byte. Restoring only the prefix and generating a fresh last segment reproduced all three artifacts again. [2 fs and backup continuation evidence](two-fs-and-backup.json)

The new `resume` command also read the original 1 fs backups with their original pinned executable. It reproduced steps 6–8 of the membrane NPT attempt and step 2 of the 266,965-atom receptor NVT startup. The fresh child matched the archived samples, TRR and checkpoint hashes. A separate water regression removed the source specification, inputs and live parent before resuming. Fourteen runner regressions passed, including rejection of a 1 fs parent for a 2 fs run and rejection of 2 fs pressure coupling. A synthetic TRR at 20 ns caught a resolvable one-step timestamp error. The long timestamp test writes a single frame. [Reproduction commands](../../../../../docs/study-readiness/phase-05-local-execution.md) · [Input and output hashes](two-fs-and-backup.json)

## Remaining acceptance criteria

Production qualification requires the selected study inputs, ensembles, timestep and temperature schedule, strict-device restart evidence, and recovery on the deployment storage with a separately held digest. Access to a second machine and independent review remain pending. The local evidence supplies no equilibrated trajectory or biological outcome. [Phase 5 acceptance gate](../../../../../docs/study-readiness/phase-05-execution-and-recovery.md)
