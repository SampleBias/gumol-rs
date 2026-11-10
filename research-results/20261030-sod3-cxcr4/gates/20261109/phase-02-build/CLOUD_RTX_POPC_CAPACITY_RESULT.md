# RTX PRO 6000 POPC capacity follow-up

On 10 November 2026, Hugging Face Job `6af35898ab34849891ac7a89` completed the
separately specified 100-step resource follow-up on the 32,512-atom prepared
pure POPC system. The initial 2 GiB CPU allocation failure and subsequent CUDA
12.6 `compute_120` failure remain recorded in the [cloud capacity draft](../../../../../docs/study-readiness/phase-02-cloud-capacity-draft.md).
This run is a fixed-cell engineering measurement, not a physical membrane
benchmark or Phase 2 acceptance.

The input bundle passed its hash check. Runtime preflight reported CUDA NVRTC
12.9 with support for the RTX PRO 6000's compute capability 12.0. The build
used Rust 1.97.0; the earlier L4 check used Rust 1.99.1. The GPU ran first, then
the CPU under the explicitly increased 4 GiB virtual-address-space limit.
Both 100-step captures completed, and the runner exited zero. This successful
resource follow-up does not prove the cause of the earlier CPU allocation
failure.

All 100 steps passed the 25,856-distance constraint history for each backend;
maximum relative errors were 1.00e-10. GPU pair and Coulomb counters were each
`[108, 0, 0]`, with no reported fallback or device error. At the final states,
the CPU/GPU comparison found zero force components above their limits; the
largest component difference was 1.096e-6 kJ/mol/nm and the energy difference
was 7.80e-9 kJ/mol against a 3.543 kJ/mol limit. These are related trajectory
comparisons, not an independent force-field or ensemble reference.

All 100 GPU steps averaged 0.6702 s/step, with median 0.4264 s and range
0.4200–3.0211 s. Consecutive ten-step block means ranged from 0.6618 to
0.7014 s/step; these blocks are correlated and are not a confidence interval.
The GPU worker's observed device-wide memory rose from 0 to 783 MiB, and peak
host RSS was 1,471,560 KiB. The CPU mean was 2.9971 s/step and peak RSS was
1,501,280 KiB. Device-wide memory and a short run do not establish long-run
resource requirements.

At an illustrative 1 fs timestep, the measured GPU mean corresponds to about
0.129 ns/day per worker. Five independent workers continuously sustaining
that rate would take about 388 days for 250 ns analyzed sampling; the 180-day
planning illustration would require about 2.15 times the measured rate. At the
provider's listed $2.75/hour, the same straight-line GPU-hour calculation is
roughly $128,000 for 250 ns before storage, preparation or other overhead.
This is an extrapolation, not a quote: pressure moves, equilibration, restarts,
production output, long-run stability, concurrency, rate changes and a validated
timestep were not measured. Nor can these 100 steps predict membrane equilibrium
observables.

The final raw manifest is
`dev_archive/generated/phase2-hf-capacity-cuda129-20261110/output/capacity/manifest.json`,
SHA-256 `5700309cc22eb45df846f69d410ac988f8abd5e3e75c4f20eeb51a975edabdae`.
All listed CPU and GPU output hashes and all 18 source/input snapshots matched
after downloading. The paid Job finished within its one-hour timeout; actual
account billing must be checked separately. Keep the ignored downloaded raw
files and private output separately from Git.

The captured JSON's free-text limitation incorrectly says "10 steps" because
it retained the original example's wording. Its machine-readable `steps`
field, 100 timings and 100 constraint records confirm the actual run length;
the wording was corrected in the source after this result was produced.
