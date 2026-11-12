# Repeated paired membrane timing

The [prospective protocol](membrane-paired-benchmark-v1.json) compared the
original and isolated Ewald candidate with the same full POPC or WALP input,
1 fs steps, thermostat and pressure settings. It ran POPC in baseline,
candidate, candidate, baseline order, then WALP in candidate, baseline,
baseline, candidate order. Each observation used one CPU thread, eight steps,
two pressure proposals, the same constraint-history output and an energy
sample on the last step. The full loop timings include these diagnostics.

| System | Baseline loop times, s | Candidate loop times, s | Baseline / candidate mean |
| --- | --- | --- | ---: |
| POPC | 78.84, 88.06 | 83.11, 79.30 | 1.028 |
| WALP/POPC | 84.73, 79.92 | 80.65, 77.98 | 1.038 |

Every full constraint history passed. Pressure decisions and final energy,
temperature and volume passed the predeclared comparisons. The completed
manifest SHA-256 is
`386466446e89d107ab6eb9d26f2814e46b3214c4b0e5a2acc6f59c3a1643b137`;
all 40 recorded outputs matched their hashes.

The order balance and identical inputs improve comparability, but these are
only two observations per version on a shared machine. The water simulations
ran throughout, and single-job restart-candidate builds and brief tests also
overlapped parts of the benchmark. Eight femtoseconds and two trials per run
cannot measure stable throughput or establish statistical significance. The
ratios are observations under these conditions, not a production speedup.
Retain the [earlier contrary whole-process timings](MOVING_PROFILE_AND_STRUCTURE_20261112.md).

## Pilot sizing illustration

At the baseline loop means, scaling the eight-step runs linearly gives about
2.90 hours for 1 ps POPC and 2.86 hours for 1 ps WALP, or roughly 5.76 hours
serially for one of each, plus process setup, checkpointing, structural frame
output, storage and retries. This is an indicative sizing input, not a
measured 1 ps run: the timing uses a pressure proposal every four steps and an
energy sample every eight steps, and machine load and long-run cost can change.

For a bounded **engineering pilot**, provision one local CPU worker per system,
1,000 steps at 1 fs, no more than six hours of simulation process time per
system, and an address-space
limit of 6 GiB per worker. Run the systems serially for at most 12 hours of
worker time, plus up to ten minutes per system for the structural-analysis
subprocess and additional small audit/setup overhead. Record constraints each step, pressure decisions at each proposal,
and at least the initial, every-100-step and final structural frames. Use the
1 bar, 303.15 K, CSVR and semi-isotropic settings from the checked controls,
with a four-step pressure interval and 100 Å³ maximum volume increment to
match the timing workload. Retain all failures. Provision at least 1 GiB per
system for diagnostic files, subject to measuring the actual format and
checking free space before launching.

This proposal does not authorize a production benchmark or guarantee that
six hours is enough. Run it only after the full-system restart checks and water
gates are assessed, with a fixed protocol and explicitly recorded source,
seeds, cadence, force field and hardware. A 1 ps pilot can detect failures and
measure cost; it cannot establish equilibration. If the gate is unresolved,
the pilot cannot turn it into a pass.

The input coordinate/velocity JSON files were approximately 5.87 MB for POPC
and 3.68 MB for WALP. During the restart checks, one experimental POPC
checkpoint occupied 7.51 MB and one WALP checkpoint occupied 7.16 MB. These
are examples only; checkpoint cadence and storage overhead must be confirmed
using the eventual implementation.
