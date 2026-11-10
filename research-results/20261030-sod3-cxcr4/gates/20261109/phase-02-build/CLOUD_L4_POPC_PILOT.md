# Bounded L4 POPC pilot

On 10 November 2026, a single one-hour L4 Job was submitted to run 1,000
one-femtosecond steps on the previously prepared 32,512-atom POPC system. Job
ID: 6af3825f9737d9a9e09193cb. It completed successfully after waiting for hardware.
This is a fixed-cell NVT engineering pilot, not a physical benchmark or
structural-equilibration acceptance.

The pilot uses the same prepared geometry, 303.15 K seeded velocity
initialization, CSVR thermostat, constrained velocity Verlet and PME settings
as the earlier capacity checks. It records every-step constraint geometry,
temperature and energy samples every ten steps, and position/velocity geometry
frames at 250-step intervals. These frames are not exact restarts. GPU usage
samples are device-wide. The worker requires GPU execution without fallback,
and its result checker retains a failed or incomplete outcome.

The submission used the L4 flavor, one attempt and a 3,600-second Job timeout.
The launch configuration and private bundle use commit
58a17c7e31d7039726796cf1c1e9d2a09c8862b2 plus the bundled working-tree
changes; the bundle manifest SHA-256 is
3bebfc3ab46b26dca9d0c045dbf51525f7f068adc9a689db89ad238a548188aa.
The bundle builder verifies the prepared topology and coordinates against the
minimization manifest, and the cloud runner verifies every bundled file.
After packaging, the local example's feature guards were cleaned up to avoid
CPU-only build warnings; the running Job uses the unchanged bundled source.

## Result

All 1,000 steps completed with 25,856 constraints checked at every step; the
largest relative constraint error was 9.999999e-11. The required GPU pair and
Coulomb counters each report 1,001 successes, zero fallbacks and zero errors.
The runner and worker exited zero. The source bundle's 2,162 files and all nine
files covered by the output manifest passed SHA-256 checks after download.

The first sampled temperature, at step 10, was 180.82 K; the final sampled
temperature was 299.77 K. The last 20 samples ranged from 298.99 to 303.34 K.
The initial temperature decrease and subsequent relaxation are observations of
this short run, not proof of thermal or structural equilibration.

The step loop including sampled energy calculations, constraints and geometry
output took 1,387.84 seconds, or 1.388 seconds per step on average. That is
approximately 0.062 ns/day at 1 fs if sustained, excluding startup and other
production overhead. This is a single short NVT run; the previous ten-step L4
capacity check omitted the pilot's sampled output and is not directly
comparable. The device-wide monitor showed 386 MiB while active, but does not
establish long-run memory requirements.

The Job input and output are private, with downloaded data retained under
dev_archive/generated/phase2-hf-popc-pilot-v2-20261110/. The one-hour
timeout bounds the Job runtime, not separately billed storage. Check actual
account billing. This completed engineering pilot does not establish NPT
pressure validation, equilibration, production readiness or Phase 2 acceptance.
