# Bounded L4 capacity check on prepared POPC

On 10 November 2026, Hugging Face Job `6af34a06ab34849891ac57df` completed
with the status `bounded_capacity_measured`. It used the previously checked
32,512-atom pure POPC topology and minimized coordinates. The [capacity
draft](../../../../../docs/study-readiness/phase-02-cloud-capacity-draft.md)
records the private bundle and launch. This is a fixed-cell engineering
measurement, not physical membrane or Phase 2 acceptance.

The environment reported an NVIDIA L4 with 23,034 MiB device memory, driver
580.178.04 and the `nvidia/cuda:12.6.3-devel-ubuntu24.04` container. The bundle
passed its complete hash check. The runner installed Rust 1.97.0, but the
repository's `stable` toolchain override selected Rust 1.99.1 for the build;
NumPy was 2.5.4. Record that compiler difference when comparing results with
the earlier local runs. The Job completed within its one-hour limit; actual
account billing must be checked separately.

Both ten-step, 1 fs CPU and required-GPU captures passed all 25,856 constraint
checks on each completed step. The maximum relative errors were 9.998e-11 and
9.999e-11, respectively. GPU pair and Coulomb counters were both `[18, 0, 0]`,
meaning the prescribed device checks observed no fallback or device error.
The final CPU/GPU comparison had zero force components above their limits;
the maximum component difference was 1.126e-6 kJ/mol/nm, and the energy
difference was 5.71e-9 kJ/mol against a 3.784 kJ/mol limit. This is backend
consistency on related trajectories, not an independent force-field reference.

The mean step times were 3.093 s CPU and 1.003 s GPU. The GPU ten-step range
was 0.739–3.272 s; all ten timings are included in the mean. Sampled
device-wide GPU memory rose from 0 to 386 MiB, and peak GPU-worker host RSS
was 1,443,972 KiB. Device-wide usage and short-run timing do not establish
exclusive long-run resource needs.

At the observed GPU mean and an illustrative 1 fs timestep, one worker would
produce approximately 0.086 ns/day. A simple extrapolation of five concurrent
workers, each sustaining this rate, gives about 580 days for 250 ns analyzed
sampling; the 30-day planning target requires about 19.35 times higher per-worker
throughput. Neither the concurrency nor long-run performance was measured.
These figures exclude pressure coupling, equilibration, restarts, production
output, failed work and contention; the selected timestep and pressure route
are not yet accepted.

The downloaded manifest is
`dev_archive/generated/phase2-hf-capacity-20261110/output/capacity/manifest.json`,
SHA-256 `ccdf3b214184c1a790c8614ba691f445e2ff0eedb20359631f6488e15109b5bb`.
All listed CPU/GPU output hashes and all 14 retained input/source snapshots
were verified after downloading; the runner exit code was zero. Preserve the
ignored downloaded files and private Job output separately from Git.
