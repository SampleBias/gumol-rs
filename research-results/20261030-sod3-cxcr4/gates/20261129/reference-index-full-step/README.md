# Full-step benchmark of PME grid-index reuse in reference CXCR4

Index reuse reduced median full-step time on the intended RTX PRO 6000 from **3.789 to 3.669 seconds per step**, a **3.18% reduction**. Both ordered pairs favored index reuse. Every per-step sample, final trajectory frame and complete restart checkpoint matched across all four blocks. The single approved GPU attempt completed in 20 min 9 s from submission, with a conservative elapsed-time compute estimate of **up to $0.97** against the **$2.75** ceiling. Invoice confirmation is outstanding. [GPU measurements](gpu-pair.json) · [Cost and provider record](gpu-status.json)

| Adjacent GPU blocks | Original, seconds per step | Reuse, seconds per step | Time reduction |
| --- | ---: | ---: | ---: |
| Original first, then reuse | 3.7295 | 3.6352 | 2.53% |
| Reuse first, then original | 3.8490 | 3.7026 | 3.80% |

Each block ran 68 steps. Its final 64 steps contribute to the timing. The strict device worker advanced both pair and Coulomb counters on every step and recorded zero fallbacks and errors. The maximum relative constraint error was 9.90 × 10⁻¹¹. The returned archive matched the digest in the provider log. Replaying the trajectory, checkpoint and sample validation on the workstation reproduced the remote report.

## Paper and pilot budget

The result supports a short-run full-step performance claim for the 310.15 K reference NVT system. The published planning basis is the original sustained 20 ps benchmark, **0.04453 ns/day** including restart and readback. At the benchmark rate, four 1 ns pilots project to **$5,928** before membrane equilibration. If the observed 3.18% saving persists over the step-loop portion of that workload, the projection becomes **$5,740**, a saving of **$188**. This scenario holds recovery overhead fixed and transfers the one measured reference condition to all four pilots. Sustained throughput with index reuse remains unmeasured. [Sustained measurement](../../20261128/reference-throughput/benchmark.json) · [Measured budget](../../20261128/reference-throughput/measured-budget.json)

## Local CPU comparison

The local CPU worker produced identical trajectories with both implementations. On the 266,965-atom reference model, four warm full steps averaged **22.351 s/step** with the original mesh and **21.889 s/step** with index reuse, a **2.07% reduction** in this single ordered pair. The per-step samples, terminal trajectory frame and complete restart checkpoint had identical SHA-256 digests. The maximum relative bond constraint error was 1.43 × 10⁻¹² in each run. Local compute incurred $0 in cloud charges. [Local timing receipts and comparisons](local-pair.json)

Both workers started from the conditioned reference preparation 41001 with the measured benchmark’s 310.15 K NVT settings, 2 fs timestep, 235,151 hydrogen constraints, topology, coordinates and seeds. They used one Rayon thread on a single pinned CPU to make the parallel force reductions reproducible. The timing excludes setup, one initial step and checkpoint serialization, and includes the terminal trajectory write. The CPU run had one block per mode and a single terminal frame at step five. The original CPU loop spent 9.85% of its time on the reciprocal mesh across all five steps. [Sustained reference configuration](../../20261128/reference-throughput/spec.json) · [Frozen-state comparison](../reference-grid-index-reuse/README.md)

## RTX PRO 6000 comparison

The local GPU is a 4 GiB GTX 1050 Ti with compute capability 6.1. The target worker checks for an RTX PRO 6000 Blackwell with at least 90,000 MiB and compute capability 12.0. After the local trajectories matched, the user authorized one GPU attempt capped at $2.75. The worker and checksummed package were built on the workstation. The local GPU build read the study matrix and an archived 266,965-atom trajectory frame. The remote request used one attempt, a 45-minute provider timeout and a 15-minute reserve for startup and billing. [Funding calculation and prespecified protocol](gpu-proposal.json)

The GPU benchmark used the same starting conditions for four independently started blocks in original–reuse–reuse–original order. Four host threads and strict GPU force execution are required. Each block warms up for four steps, times the following 64 full steps and writes one frame at step 68. The primary comparison used the median seconds per measured step for each implementation. The native study worker records GPU force-call counters, fallbacks, errors, constraint geometry and the simulation clock. The verifier compares every step sample, the terminal trajectory and the restart state across blocks. [Runner](run_pair.py) · [Verifier](verify_pair.py)

## Reproduction

The experimental worker patch applies to source revision `f2f2c75a71dab766521adefc7a3c402585e1d208`. The same worker binary executes both modes for a given backend. Its mode selects the previously tested index table while preserving native force evaluation, integration and output. Source changes are confined to an isolated benchmark checkout. [Worker patch](worker.patch) · [Local binaries, archived inputs and raw results](/home/s4mpl3bi4s/.cache/rust-tmp/gumol-index-steps.DDngHaoP)

To replay the CPU result from the project root, run these commands.

```sh
gate=research-results/20261030-sod3-cxcr4/gates/20261129/reference-index-full-step
work=/home/s4mpl3bi4s/.cache/rust-tmp/gumol-index-steps.DDngHaoP
python3 -B "$gate/verify_pair.py" cpu "$work/cpu-worker" "$work/cpu-results" scripts > "$work/replay-cpu.json"
cmp "$work/replay-cpu.json" "$gate/local-pair.json"
```


To repeat the GPU audit locally, use the GPU-enabled worker and its local CUDA 12 runtime to read the returned data. The worker's frame reader runs on the CPU. The comparison below verifies the exact report returned by the GPU job. The archived analysis also records the two paired time reductions in `gpu-pair.json`.

```sh
LD_LIBRARY_PATH=/home/s4mpl3bi4s/.cache/uv/archive-v0/6-rgVhIUNdvsl0Pj/nvidia/cuda_nvrtc/lib \
    python3 -B "$gate/verify_pair.py" strict-gpu "$work/payload/bin/worker" "$work/returned/run" scripts > "$work/replay-gpu.json"
cmp "$work/replay-gpu.json" "$work/returned/result.json"
```
