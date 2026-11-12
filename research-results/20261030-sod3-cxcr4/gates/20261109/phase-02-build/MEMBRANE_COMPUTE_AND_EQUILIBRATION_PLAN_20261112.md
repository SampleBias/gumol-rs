# Phase 2 membrane compute and equilibration plan

**Status when written: planning only; Phase 2 is open.** The matched-momentum
water [investigation](MATCHED_WATER_ENSEMBLE_20261112.md) was still running.
No replica had completed both its native and independent reference simulation,
so its original stationarity, effective-sample-size and agreement screens
could not yet be assessed. The waiting finalizer is intended to record the
assessment and will retain an unresolved result if the prescribed criteria
are not met.

## What the existing measurements mean

The full-POPC local pressure-coupled loop took 309.516 seconds for 50 steps
at a 1 fs timestep, or **6.190 seconds/step**. Both of the two pressure
proposals were accepted and the constraint checks passed. The corresponding
no-trial loop took 289.008 seconds. These measurements used one CPU thread
while the water cases were running; 50 steps and two pressure proposals are
far too few to characterize production throughput or pressure sampling. The
paired manifest SHA-256 is
`853612f1bab14acb41f41b807d88e30f649c53c4ed187111fc3a7d2254fdf4bb`.

For context, the earlier [L4 pilot](CLOUD_L4_POPC_PILOT.md) averaged 1.388
seconds/step for 1,000 steps with its diagnostics. That was a fixed-cell NVT
pilot, not a pressure-coupled benchmark. The two measurements used different
settings and hardware, and neither is a reliable prediction of a long run.

The proposed POPC screen requires five independent replicas of 50 ns analyzed
production **after separate equilibration**, or 250 ns total at 303.15 K.
At 1 fs, each 50 ns replica is 50 million steps. If the short local
pressure-enabled timing held unchanged, one replica would take about 3,582
days; five equally fast independent workers would each still take about 9.8
years. This estimate excludes equilibration, failed jobs, storage and changes
in sustained throughput. It is an illustration of the allocation gap, not a
commitment or a measured long-run rate.

| Illustrative wall-time target | Five concurrent 50 ns workers must average at most | Factor versus the short local pressure run |
| --- | ---: | ---: |
| 30 days | 0.05184 seconds/step each | 119.4× |
| 90 days | 0.15552 seconds/step each | 39.8× |

These are arithmetic targets, not claims that a particular accelerator can
achieve them. The production hardware, concurrency, validation and actual
budget are undecided. A different timestep needs its own validated settings.

## Fixed-state force-cost observation

A local, one-thread [component profile](popc-force-cost-profile-v1.json)
made three measurements at the same previously checked full-POPC state while
the water investigation was running. Median full-force time was 3.732 s,
full Coulomb force 2.435 s, non-Coulomb force 1.538 s, and potential energy
3.977 s. Each is a separate call; timings are not strictly additive. The
recomputed force differed from the captured force by at most
`7.73e-10 kJ/mol/nm`, the separately computed force components reconstructed
the full force within `9.10e-13 kJ/mol/nm`, and the constraint geometry
passed. The manifest SHA-256 is
`05028976dea17d95d7ac93347cb13058645f9619e4522f9eb92918d8e0e90aaf`.

The reciprocal-only call had a median of 0.00059 s because it followed a
full Coulomb call at unchanged coordinates and could reuse the PME mesh/force
cache. This is **not** a measurement of reciprocal PME cost on a moving
trajectory. The fixed-state timings justify examining repeated real-space
work and whole-step accounting, but cannot identify the production
bottleneck or predict a speedup. A moving-state profile is needed before
choosing an optimization.

To repeat this diagnostic with the same predeclared inputs, build
`phase2_popc_force_profile` with the `pme` feature and run the Python driver
with a **new** output directory:

```bash
cargo build --release -p gumol --features pme --example phase2_popc_force_profile
python3 scripts/phase2_popc_force_profile.py --output /tmp/phase2-popc-profile-repeat
```

The driver verifies the original input hashes, saves the source and binary
hashes and captures failures. A repeat produces a separate measurement; it
does not replace or alter the original result.

## Ordered remaining work

1. Let the six water cases finish without modifying their pinned inputs.
   Assess all replicas against the existing margins, effective sample sizes
   and first-versus-last-half stationarity rules. If any gate remains open,
   investigate the recorded failure before treating pressure-coupled membrane
   sampling as accepted. Do not discard inconvenient replicas.
2. Use the bounded fixed-state POPC component profile to select a plausible
   speed improvement. Once the water source lock is released, implement and
   independently validate any change, including forces, constraints, pressure
   and ensemble behavior. Measure actual moving POPC pressure-coupled
   throughput on the intended hardware, including output and restart costs;
   perform the corresponding WALP measurement. Fixed-state component times
   and the L4 NVT timing cannot supply these numbers.
3. Establish a restartable, staged equilibration protocol for POPC and WALP
   with declared settings and independent seeds. Track constraint health,
   temperature, volume, projected area per lipid, bilayer thickness and lipid
   order over time, with predetermined windows and stationarity/sampling
   criteria. Determine WALP-specific structural checks from a justified
   reference. A short stable trajectory or extrapolation of early dynamics
   does not establish equilibration.
4. Before production, prepare the measured hardware, wall time, cost and
   storage estimate, including equilibration and retry allowance. Obtain
   approval of the actual budget and simulation settings as required by the
   [physical-screen proposal](../../../../../docs/study-readiness/phase-01-criteria-proposal-v0.3.md).
   Then run the five POPC replicas and apply its prespecified area-per-lipid
   confidence-interval criteria; complete the separate WALP physical checks.

The independently published equilibrated POPC frames provide useful starting
structures and comparison inputs. They reduce preparation risk but cannot
substitute for demonstrating equilibration and sampling with this engine.
Retain original coordinates and report any projection or relaxation applied.
