# Performance validation and RunPod pilot

The current implementation is a hybrid FP64 engine: CUDA computes compatible
short-range pair forces; integration, bonded terms, electrostatics, observables,
neighbor construction and radiation analysis stay on the CPU. A RunPod
connection alone does not accelerate local runs. Run the binary and its input
data together on the Pod; do not send individual MD steps across the network.

## Implemented foundation

1. Correctness and visibility: conservative GPU dispatch, exact parameter-cache
   invalidation, detected GPU architecture, `--require-gpu`, actual execution
   counters, and force-parity regression tests. Unsupported interactions use
   CPU fallback (or fail in strict mode). CLI output moves to schema 2.
2. CPU hot paths: reused force scratch/output buffers, chunked pair evaluation,
   unique-kind startup validation, no duplicate potential-energy computation
   in energy output, and exact spatial nearest-site queries for orthorhombic
   and periodic-cell damage analysis. Triclinic searches use conservative
   fractional-coordinate bounds, with an exhaustive fallback for unusual
   coordinates or invalid geometry.
3. Hybrid GPU path: skin-protected CSR neighbors, uploads tied to rebuild
   generations, cached dispatch/type/parameter tables, reusable host/device
   buffers, and sparse topology corrections for common exclusions.

Neighbor lists are rebuilt before integrators evaluate moved positions, on
cell changes, and when the maximum cutoff grows. Correct skin membership may
increase list size compared with the previous incorrect cutoff-only list.
No scientific timestep, cutoff, potential, precision or output cadence default
has been relaxed to obtain performance.

## Local gates

```bash
cargo check -p gumol --bin gumol
cargo test -p gumol --test agent-cli
cargo test -p gumol-input
cargo test -p gumol-sim --lib
cargo test -p gumol-core --lib
cargo fmt --check
cargo clippy --workspace --exclude gumol-gpu --lib --bins
cargo test -p gumol --tests --release
cargo check -p gumol -p gumol-gpu --features gpu,cudarc/ci-check --all-targets
bash -n scripts/runpod-pilot.sh
python3 -B scripts/test_summarize_pilot.py
```

The final Cargo command only checks Rust types. It does not compile CUDA
source with NVRTC, link the driver, or execute a GPU kernel. A skipped test
must not be counted as a GPU pass.

## Reproducible measurements

Build the probe once, then invoke the binary directly to exclude Cargo work:

```bash
cargo build --locked --release --example performance_probe
RAYON_NUM_THREADS=4 target/release/examples/performance_probe --workload lj --atoms 10000 --steps 100
RAYON_NUM_THREADS=4 target/release/examples/performance_probe --workload cascade --atoms 10000 --steps 100
RAYON_NUM_THREADS=4 target/release/examples/performance_probe --workload charged --atoms 10000 --steps 100
```

These are deterministic synthetic tests, **not scientifically parameterized
cascades**. LJ exercises neutral dynamics; cascade adds two-species ZBL–LJ
splines, adaptive integration, electronic stopping and damage analysis;
charged adds CPU Wolf electrostatics. The short synthetic cascade is not a
substitute for a high-energy collision trajectory; explicit GPU regression
tests probe the ZBL/spline branches and boundaries separately.

Probe JSON reports startup, warmup, dynamics, observable and analysis wall
times, physical time advanced, neighbor rebuilds, initial/final energy, force
parity error and GPU counters. `elapsed_ms` is the dynamics loop, not kernel
time. `total_ms` includes setup, GPU initialization, CPU parity warmup and
final energy calculation; it is the whole probe, not a production job.
`observable_ms` is a subset of dynamics time. `--output-frequency 10` computes
energy/virial every ten steps but performs no trajectory file I/O. Measure
real configured outputs separately with the production CLI.

On a CUDA host, build with `--features gpu` and compare the same binary and
inputs with and without `--require-gpu`. Fix CPU thread counts, record CPU/GPU,
driver/toolkit/compiler, source revision, workload and output settings. Run
three repeats per backend at 1k, 10k and 100k atoms. Report medians and spread,
not a selected fastest result. Compare both milliseconds/step and wall time
per unit of physical simulation time for adaptive timesteps.

```bash
GUMOL_REQUIRE_GPU=1 cargo test -p gumol-gpu --lib --release
GUMOL_REQUIRE_GPU=1 cargo test -p gumol --features gpu --test gpu-lj-agreement --release
GUMOL_REQUIRE_GPU=1 cargo bench --features gpu --bench gpu_lj
```

The force benchmark includes position upload, kernel execution and force
download. Both CPU and GPU use neighbor lists and reusable force buffers.
Use Nsight Systems to separate transfers, launches and kernels. Assess
end-to-end speedup independently; fast pair forces do not imply fast charged
or output-heavy simulations. Check force errors, energy behavior and damage
counts before accepting throughput. Electronic stopping is dissipative, so
its energy change is not an NVE conservation test.

## RunPod preparation and budget

`scripts/Dockerfile.gpu` supplies a pinned CUDA development base and Rust
toolchain. It fetches locked dependencies; builds and tests run on the Pod.
The image has not been GPU-qualified by CPU-only checks. Build/push it only
to a registry you control, or install the same dependencies on an existing
CUDA development Pod. It idles by default; configure authenticated SSH via
the Pod template or use the provider's web terminal. No secrets are embedded.

```bash
docker build -f scripts/Dockerfile.gpu --build-arg SOURCE_REVISION="$(git rev-parse HEAD)" -t gumol-gpu:pilot .
# Run INSIDE the Pod, with results on persistent storage:
bash scripts/runpod-pilot.sh /workspace/gumol-pilot-results 3600
```

The script records hardware, source checksums, revision/dirty-tree status
when Git is available, strict test logs and the benchmark matrix. It stops
on errors and optionally records an Nsight trace when `nsys` is installed.
The matrix uses three repeats; the extra output-cadence sample is diagnostic,
not a statistically qualified result. Build/test time counts against timeout.
`scripts/summarize-pilot.py` validates all 27 CPU/GPU pairs (54 measurements)
and writes median/range comparisons to `summary.csv`. Missing results,
fallbacks, errors, or synthetic energy/time/defect mismatches fail the job.

The proposed **$25 pilot ceiling is not enforced by this script**. Before
provisioning, obtain the actual Pod/storage rates and establish an independent
stop/termination control. Reserve funds for startup, image transfer and
storage; choose runtime so the full expected bill stays below the ceiling.
`timeout` ends the workload, **not Pod billing**. Retrieve results and stop or
terminate the Pod even on test failure; persistent storage may remain billed.
Do not launch without access, a verified price and the billing safeguard.

Start with one suitable FP64-capable GPU; compare additional GPU classes only
if the first result justifies the cost. The A100/H100 profiles are available,
but GPU names or advertised arithmetic throughput do not establish this
code's price/performance. Cloud CPU speed and PCIe overhead matter too.

## Decision gates and deliberately deferred work

- Approve GPU operation only after strict tests execute with zero fallbacks
  and real production fixtures agree with CPU within justified tolerances.
- Choose cloud execution only when measured full-job runtime and cost improve
  the intended workload, including compilation/startup/output overhead.
- If transfers dominate: evaluate pinned staging/asynchronous copies, then a
  GPU-resident state/integrator. This requires redesigning CPU consumers, not
  merely changing where the current executable runs.
- If charged workloads dominate: profile Wolf/Ewald/PME and CPU neighbor work
  before selecting a separate electrostatics acceleration project.
- Evaluate mixed precision only after FP64 trajectory baselines, collision
  force tests, energy drift checks and damage statistics pass. It is not
  enabled in this change.

No GPU speedup or cloud cost saving is claimed until the pilot is executed.

## Tilted-cell damage analysis

`RAYON_NUM_THREADS=4 cargo bench --bench radiation -- triclinic --noplot`
compares complete damage analysis, including index construction, on a synthetic
tilted lattice with small displacements. On an Intel Core i7-10750H, release
build, Criterion's 10-sample estimates before and after the indexed search were:

| Atoms | Exhaustive | Indexed |
|---:|---:|---:|
| 500 | 1.42 ms | 0.275 ms |
| 2,000 | 22.03 ms | 1.32 ms |
| 5,000 | 140.53 ms | 3.44 ms |
| 10,000 | 565.12 ms | 6.97 ms |

These are measurements of analysis only, not end-to-end cascade speedups.
Highly skewed geometries can reduce pruning efficiency; unusually large
fractional coordinates use the exhaustive fallback. The comparison preserves
the existing fractional minimum-image convention.

## CPU phases 1–3 measurement protocol

`examples/cpu_baseline.rs` measures finite-cutoff MC initialization and trial
moves at two interaction cutoffs, repeated neighbor construction in tilted/thin boxes, and PME force-only
or force/energy/virial evaluation. `scripts/cpu-baseline.py` runs prebuilt
binaries serially, alternates before/after order, fixes Rayon threads, checks
matching checksums/energies/physical time/defect counts, and reports medians and
ranges over at least three repeats. Its small C helper uses Linux `wait4` to
measure each child process's peak RSS without inheriting Python's memory peak.
Building the helper and Rust binaries is outside the measured intervals.

To reproduce against the pre-change source, build in separate target directories:

```bash
GUMOL_BASELINE_ROOT=$(mktemp -d /tmp/gumol-baseline.XXXXXX)
git archive c063c0330a72f120607147b7e00003b248c7f458 | tar -x -C "$GUMOL_BASELINE_ROOT"
cp examples/cpu_baseline.rs "$GUMOL_BASELINE_ROOT/examples/cpu_baseline.rs"
cargo build --locked --release --features pme --manifest-path "$GUMOL_BASELINE_ROOT/Cargo.toml" --target-dir "$GUMOL_BASELINE_ROOT/target" --example cpu_baseline --example performance_probe
cargo build --locked --release --features pme --example cpu_baseline --example performance_probe --bin gumol
python3 -B scripts/cpu-baseline.py \
  --before-cpu "$GUMOL_BASELINE_ROOT/target/release/examples/cpu_baseline" \
  --after-cpu target/release/examples/cpu_baseline \
  --before-dynamics "$GUMOL_BASELINE_ROOT/target/release/examples/performance_probe" \
  --after-dynamics target/release/examples/performance_probe \
  --cli target/release/gumol --threads 4 --repeats 3 \
  --output /tmp/gumol-cpu-results.json
```

Run with no concurrent build/test jobs. These synthetic workloads isolate
specific costs; they do not predict every production system. PME probes include
real-space and pair terms as well as reciprocal PME, with unchanged grid spacing
and interpolation order. The pair evaluator is deliberately left on its direct
path in that probe, so its timings are not a mesh-only scaling benchmark.
The MC speedup applies to finite-cutoff pair terms; reciprocal MC electrostatics
still has its existing global cost. Retained PME grids and influence arrays trade
memory for reduced allocation and computation.

The dynamics matrix uses 2,000 atoms, 100 steps, and output-observable strides
0/10 for neutral LJ, Wolf-charged, and synthetic cascade cases. Each advances
1 fs, so dynamics milliseconds also equal milliseconds per simulated fs here.
Separate CLI runs use 1,000 argon atoms, 100 steps of 0.01 fs, and real Energy +
XYZ output at strides 1/10/100 or no outputs. These include file writes to local
temporary storage, without an explicit filesystem sync. Output cadence is a
measurement variable, not a changed simulation default.

## CPU measurements — 2026-10-23

AMD Ryzen 5 1600 (6 cores / 12 threads), Rust 1.97.1, release builds with PME,
four Rayon threads, three serial repeats with alternating before/after order.
Baseline: `c063c0330a72f120607147b7e00003b248c7f458` plus the CPU probe;
after: the phases 1–3 working tree. [All 102 observations, ranges, and binary
hashes](benchmarks/cpu-2026-10-23.json) are retained. Compared checksums, energies,
physical times, and defect counts agreed within 1e-9 relative/absolute tolerance.

Times below are milliseconds for the complete inner loop, shown as median
[minimum–maximum]. MC setup is excluded from this table and recorded separately.
Neighbor timings are construction only; PME includes the specified observables.

| Workload | Before (ms) | After (ms) | Ratio | Peak RSS before → after (MiB) |
|---|---:|---:|---:|---:|
| MC, 500 atoms / 1,000 moves | 16.53 [15.40–16.56] | 4.22 [3.86–4.45] | 3.92× | 7.43 → 6.22 |
| MC, 2,000 atoms / 1,000 moves | 51.64 [51.54–51.72] | 4.41 [3.79–4.42] | 11.72× | 36.53 → 6.83 |
| MC, 8,000 atoms / 1,000 moves | 219.68 [215.77–251.10] | 5.14 [5.11–5.16] | 42.76× | 496.55 → 9.60 |
| Tilted neighbors, 8,000 atoms / 10 builds | 10265.41 [9308.15–10280.72] | 44.39 [38.01–47.31] | 231.26× | 10.20 → 11.32 |
| Thin neighbors, 8,000 atoms / 10 builds | 5294.26 [5215.83–5337.77] | 30.73 [25.10–32.42] | 172.29× | 9.35 → 10.11 |
| PME F+E+V, 500 atoms / 10 evaluations | 201.24 [190.24–214.64] | 96.12 [91.14–126.36] | 2.09× | 6.59 → 7.64 |
| PME F+E+V, 2,000 atoms / 10 evaluations | 1030.91 [894.59–1121.94] | 583.36 [570.75–592.10] | 1.77× | 9.87 → 15.18 |
| PME forces, 500 atoms / 10 evaluations | 62.40 [62.11–70.18] | 49.76 [46.77–52.59] | 1.25× | 6.63 → 7.51 |
| PME forces, 2,000 atoms / 10 evaluations | 330.02 [309.21–349.36] | 263.48 [246.60–293.87] | 1.25× | 9.93 → 15.14 |

The first MC lattice uses 3.5 Å spacing and cutoff, so its initial pair energies
are zero at the force-shifted boundary. A second case uses a 6 Å cutoff at the
same density, storing roughly 26 nonzero neighbors per atom. This is a stronger
check of the cache's memory and update costs. [Twelve additional observations](benchmarks/cpu-dense-2026-10-23.json)
retain all repeats and binary hashes:

| Denser-interaction MC | Before ms, median [range] | After ms, median [range] | Ratio | Peak RSS before → after (MiB) |
|---|---:|---:|---:|---:|
| 2,000 atoms / 1,000 moves | 52.25 [52.03–57.07] | 20.10 [19.76–21.14] | 2.60× | 36.67 → 7.61 |
| 8,000 atoms / 1,000 moves | 219.84 [217.47–220.30] | 20.72 [19.23–20.72] | 10.61× | 496.61 → 14.06 |

At 8,000 atoms with the 6 Å cutoff, initialization is 854 → 75 ms and full
process wall time is 1,086 → 113 ms (9.6×). The smaller speedup than the sparse
case illustrates the dependence on neighbor count; both cases keep the same
cutoff and density across before/after runs.

At 8,000 atoms, MC initialization fell from 850 to 21 ms; whole-process median
wall time fell from 1,078 to 43 ms (25×), including initialization and teardown.
The much larger neighbor-construction ratios replace an exhaustive search in
geometries that previously bypassed cell bins; they are not full-MD speedups.
At 2,000 atoms, retaining PME scratch/influence data raises peak RSS from
about 10 to 15 MiB. Force-only PME improves by about 1.25× here.

Ordinary cubic MD shows overlapping timing ranges: neutral LJ without outputs
is 42.16 → 43.30 ms, charged Wolf is 106.40 → 104.87 ms, and the synthetic
cascade is 49.21 → 44.77 ms. No broad MD speedup is established by these samples.
All advance the same 1 fs; short synthetic cascades do not exercise sustained
high-energy collisions.

Actual CLI file-output cost for 1,000 atoms and 1 fs of MD:

| Energy + XYZ cadence | Process wall ms, median [range] | Median bytes written |
|---|---:|---:|
| No outputs | 38.89 [33.53–40.15] | 0 |
| Every 1 step(s) | 190.32 [187.56–192.97] | 1,474,776 |
| Every 10 step(s) | 49.06 [48.14–55.78] | 147,500 |
| Every 100 step(s) | 42.20 [40.86–49.15] | 15,001 |

### Trajectory frame reuse

On an Intel Core i7-10750H with four Rayon threads, five serial release CLI
runs of the same 1,000-atom, 100-step synthetic argon input were measured
before and after frame reuse. Both versions wrote every step; wall time
includes startup and local file writes, without explicit filesystem sync.
The runs were grouped by version, so these figures are indicative rather than
an alternating controlled comparison.

| Outputs | Before median [range] ms | After median [range] ms |
|---|---:|---:|
| None | 20.12 [20.04–20.53] | 19.58 [19.39–20.40] |
| Energy | 35.28 [33.83–36.94] | 33.70 [31.70–38.43] |
| XYZ trajectory | 100.90 [100.47–104.41] | 60.82 [60.00–65.78] |
| Energy + XYZ trajectory | 112.36 [110.22–117.07] | 71.86 [71.39–77.91] |

Trajectory frame reuse checks particle names, masses and bonds before each
write, rebuilding the frame when topology changes. Coordinates, velocities,
cell and step are refreshed on every frame. Output frequency remains an input
choice; output-heavy workloads still incur the cost of writing their data.

Local validation passed: core/input/simulation suites, thermostat integration
sampling, root release tests with and without PME, CLI contracts, and numerical
convergence/derivative tests. Formatting and Clippy pass with existing repository
configuration/lint warnings. These are CPU results; no GPU execution is claimed.

## Local validation record — 2026-09-16

- CPU core/simulation/input tests and the root release integration suite pass.
- GPU Rust libraries, binary, examples, benches and test targets type-check
  using `cudarc/ci-check`.
- Both CUDA source modules (including CSR) compile to PTX with standalone
  NVIDIA NVRTC 12.4.127 for compute 61, 75, 80, 86, 89 and 90. This was a
  compilation-only check on the CPU host, not a CUDA driver execution test.
- Synthetic CPU probes complete at 10k and 100k atoms for 100 steps in each
  workload, including an observable-cadence sample. These functional checks
  ran alongside other validation and are not qualified timing comparisons.
- Formatting and Clippy checks pass with configuration/lint warnings;
  the pilot shell syntax and four summary-validator tests pass.
- Actual GPU force/trajectory agreement, GPU throughput, Docker image runtime
  and the RunPod pilot remain unverified. No Pod was provisioned for these
  local checks. Device validation is the next gate, not an inferred success.
