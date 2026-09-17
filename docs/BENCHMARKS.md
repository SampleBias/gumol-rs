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
   and infinite-cell damage analysis. Triclinic analysis remains exhaustive.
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
