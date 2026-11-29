# Reference CXCR4 local performance and cost profile

The sustained reference run measured **0.04453 ns/day**, which projects to **$5,928 of GPU compute for four 1 ns NVT pilots**, before membrane equilibration. Changing how native Gumol reads the electrostatics grid reduced local mesh time by 4.0–4.6% on two frozen reference checkpoints. The corresponding four-pilot saving is about $110–126 if that improvement transfers to the RTX worker. This local profile used $0 of new cloud compute. [Sustained benchmark](../../20261128/reference-throughput/README.md) · [Local samples, hashes and estimates](profile.json)

## What took time

The 20 ps reference benchmark spent 38,738 of 38,804 seconds inside the step loop. Its receipts give aggregate loop time. A four-thread, 24-step RTX PRO 6000 profile of the related E343D construct provides the component breakdown below. The neighbor-search configuration was active in both benchmarks. [Reference intervals](../../20261128/reference-throughput/benchmark.json) · [E343D comparison, neighbor arm, steps 5–28](../../20261125/phase-07-capacity/coulomb-neighbor-comparison.json)

| Operation in the archived E343D run | Seconds per step | Share of step-loop time |
| --- | ---: | ---: |
| CPU reciprocal electrostatics mesh | 1.733 | 46.1% |
| Bond constraint solver | 0.651 | 17.3% |
| Neighbor list updates | 0.624 | 16.6% |
| Coulomb pair-scale corrections on the CPU | 0.310 | 8.3% |
| All remaining operations and unattributed time | 0.440 | 11.7% |

## Frozen reference checkpoints

Each run used the qualified native reference coordinates, topology charges and cell for all 266,965 atoms. Both checkpoints produced a 256 × 270 × 350 mesh with 0.5 Å target spacing and order-six interpolation. One Intel Core i7-6700 thread evaluated the mesh for forces and then read its cached energy and virial. Timings exclude solver initialization and file I/O. Each variant received one warmup, then four timed evaluations per checkpoint in balanced order. Each trial invalidated the previous mesh result and reused the FFT plans and allocated memory. [Frozen input records](../../20261128/native-cxcr4/result.json) · [Timings by stage](profile.json)

| Frozen checkpoint | Original mesh, median | Eight adjacent FFT lines, median | Time reduction | Original charge spreading and force gathering combined |
| --- | ---: | ---: | ---: | ---: |
| 310.15 K | 2.119 s | 2.021 s | 4.63% | 1.092 s |
| 330 K | 2.211 s | 2.122 s | 4.02% | 1.176 s |

The candidate gathers eight adjacent grid lines at a time on the two strided Fourier axes. It uses the same per-line transform and solver settings. All eight measured evaluations at each checkpoint returned byte-identical finite reciprocal energies, all nine virial entries and all 800,895 reciprocal force components. This checks the changed calculation at two fixed states. The existing full-force agreement record and measured trajectory throughput come from the original implementation. [Full-force qualification](../../20261128/native-cxcr4/README.md)

## Funding decision

At the listed RTX PRO 6000 rate of $2.75/hour, the measured baseline implies 2,156 GPU-hours for four pilots. Applying the local mesh-time reductions to the E343D mesh share and the reference run’s measured step-loop share gives two illustrative end-to-end savings of 1.85% and 2.13%. Applied separately to all four pilots, those scenarios cost **$5,819** and **$5,802**. They use the single sustained reference interval pair as the planning rate across preparations and temperatures. Differences in host CPUs, constructs, cadence and timing variability limit the projection. Actual GPU savings require a matched full-step measurement. Membrane equilibration requires a separate sustained NPT measurement. [Measured budget](../../20261128/reference-throughput/measured-budget.json) · [Provider pricing](https://huggingface.co/docs/hub/en/jobs-pricing)

**Recommended next approval is one local profiling experiment at $0 cloud compute.** Charge spreading and force gathering together used 52–53% of the original mesh time here. Test whether computing the wrapped grid indices once per atom and reusing them in both operations reduces median mesh time on both checkpoints. Compare every force component, energy and virial again. A subsequent same-host GPU comparison would measure the effect on full steps before revising the paper’s throughput or funding estimate.

## Verification and replay

The tested source revision is `f2f2c75a71dab766521adefc7a3c402585e1d208`. The timing patch applies to an isolated test build. The local replay directory contains the patch, fixture extractor, driver, raw timing logs and binary comparisons. The JSON record identifies the replay scripts, timing patch, logs, numerical outputs and archived inputs by SHA-256. [Local replay directory](/home/s4mpl3bi4s/.cache/rust-tmp/gumol-ref-profile.sKbsnEzf) · [Machine-readable record](profile.json)

To recompute the numerical comparisons, medians and budget from the local trial files, run the following from the repository root. Compare the regenerated file with the adjacent `profile.json`.

```sh
work=/home/s4mpl3bi4s/.cache/rust-tmp/gumol-ref-profile.sKbsnEzf
python3 "$work/summarize.py" "$work" "$PWD" "$work/replayed-profile.json"
cmp "$work/replayed-profile.json" research-results/20261030-sod3-cxcr4/gates/20261129/reference-step-profile/profile.json
```
