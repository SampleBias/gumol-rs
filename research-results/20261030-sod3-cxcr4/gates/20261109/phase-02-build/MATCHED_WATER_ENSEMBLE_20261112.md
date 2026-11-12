# Matched-momentum water ensemble continuation

**Status: longer replicated investigation running.** The
[prospective protocol](matched-water-ensemble-protocol-v1.json) retains the
previously unresolved 220 ps comparisons and starts three new replicas at
each of 1 and 2 fs. Each new case has a fixed 50 ps warmup and 400 ps analysis
window. The 1 fs cases run first, with at most three CPU workers; the 2 fs
cases follow. Each worker has a 4 GiB address-space limit and a 12-hour
controller limit. These jobs use local compute and no paid GPU.

Both engines now apply an explicit mass-weighted center-of-mass velocity
projection after initialization and after each complete step, and report
temperature using 681 internal degrees of freedom. The reference does not
also install OpenMM's center-of-mass remover. The native and reference
thermostat, integration and barostat algorithms still differ; the comparison
is statistical, not an exact trajectory replay. The original momentum and
stationarity failures remain in the
[recovery assessment](RECOVERY_20261111_ASSESSMENT.md).

## Pipeline pilot and indicative cost

Both 2 ps pilots completed, including per-step native constraint histories,
five fixed-state comparisons per engine, sampled reference geometry, and
sampled center-of-mass kinetic-energy fraction below the `1e-6` limit. The
reference recorded the expected number of step-end projections. The pilot is
too short for ensemble acceptance.

| Timestep | Native loop with pressure trials | Native loop with no trial in run | Ratio | Pressure trials / accepted |
| --- | ---: | ---: | ---: | ---: |
| 1 fs | 35.47 s | 34.68 s | 1.023 | 80 / 34 |
| 2 fs | 19.05 s | 17.31 s | 1.101 | 40 / 19 |

These local paired timings cover only a 342-atom water fixture, include the
same constraint and output diagnostics, and are sensitive to setup and machine
load. They do not predict membrane throughput or a long-run overhead. The
pilot manifest SHA-256 is
`1af346e59c1e3417eb28950d2f82c24e2a3085846106877ed142effdfc185001`;
all 38 recorded pilot output hashes matched.

A separate [full-POPC paired timing](popc-pressure-cost-protocol-v1.json)
completed with the same saved starting state and output settings for 50 steps
with scheduled pressure trials and 50 steps with no scheduled trials. The
pressure-enabled loop took 309.52 s, versus 289.01 s without trials: a ratio
of 1.071. Both pressure proposals were accepted; both complete constraint
histories passed. The cases ran sequentially on one CPU thread while the
water investigation also ran. They cover just two proposals, so the ratio is
a short, load-dependent engineering measurement rather than production
throughput or equilibrium evidence. Its manifest SHA-256 is
`853612f1bab14acb41f41b807d88e30f649c53c4ed187111fc3a7d2254fdf4bb`;
all 10 recorded output hashes matched.

The longer run keeps the original engineering margins, effective-sample-size
and first-versus-last-half stationarity screens. The complete difference
interval must lie inside each margin. Its fixed analysis windows, seeds and
failure policy are recorded before execution; no subset is discarded to
obtain a pass. Results may remain unresolved even when all workers finish.

Check the local status with:

```bash
dev_archive/generated/phase2-reference-env-20261110/bin/python scripts/phase2_matched_water_status.py
```

Before the final manifest exists, the status command reports
`running_or_interrupted` because files alone cannot prove the controller is
still alive. The run snapshots and checks the relevant source, binary and
physical inputs. Changes to those pinned inputs during execution invalidate
the attempt; unrelated project files are not part of that source lock.
This example has no exact restart for the pressure RNG/integrator state, so
an interrupted case must not be represented as a completed continuation.

A separate bounded finalizer is waiting for the controller's final manifest.
It will verify recorded case-output hashes, independently recompute the
statistical assessment when one exists, and create
`MATCHED_WATER_ENSEMBLE_FINAL_20261112.md` in this directory without
overwriting an existing file. The finalizer cannot guarantee completion if
the process or host is interrupted; its own eventual status is retained under
the generated run's `finalization-v1` directory.
