#!/usr/bin/env bash
# Run inside a provisioned CUDA Pod. This script does not provision or terminate Pods.
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: bash scripts/runpod-pilot.sh RESULTS_DIRECTORY MAX_SECONDS" >&2
    exit 2
fi
results=$1
max_seconds=$2
[[ $max_seconds =~ ^[1-9][0-9]{0,4}$ ]] && (( max_seconds <= 14400 )) || {
    echo "MAX_SECONDS must be between 1 and 14400" >&2
    exit 2
}
mkdir -- "$results"
results=$(realpath -- "$results")
if [[ -e "$results/hardware.txt" ]]; then
    echo "Choose a fresh results directory; existing results will not be overwritten" >&2
    exit 2
fi
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd -- "$repo"

nvidia-smi --query-gpu=name,uuid,memory.total,driver_version --format=csv > "$results/hardware.txt"
lscpu >> "$results/hardware.txt"
rustc --version >> "$results/hardware.txt"
nvcc --version >> "$results/hardware.txt"
if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    git rev-parse HEAD > "$results/commit.txt"
    git diff --binary > "$results/working-tree.patch"
    git status --short > "$results/git-status.txt"
else
    echo "${GUMOL_SOURCE_REVISION:-unrecorded-container-source}" > "$results/commit.txt"
fi
# Includes untracked source files and works in a Docker build without .git.
find . -type f \( -name '*.rs' -o -name '*.toml' -o -name 'Cargo.lock' \) \
    -not -path './target/*' -not -path './.git/*' -print0 \
    | sort -z | xargs -0 sha256sum > "$results/source-checksums.txt"
export GUMOL_REQUIRE_GPU=1
export RAYON_NUM_THREADS=${RAYON_NUM_THREADS:-4}
echo "RAYON_NUM_THREADS=$RAYON_NUM_THREADS" >> "$results/hardware.txt"
trap 'echo "Retrieve results and STOP/TERMINATE the Pod: exiting this script does not stop billing." >&2' EXIT

# Covers compilation, validation, and the measurements as one bounded process.
# This timeout bounds job duration, NOT the lifetime/billing of the Pod.
timeout --signal=TERM --kill-after=30s "${max_seconds}s" bash -s -- "$results" <<'PILOT'
set -euo pipefail
results=$1
cargo build --locked --release --features gpu --bin gumol --example performance_probe > "$results/build.log" 2>&1
cargo test --locked -p gumol-gpu --lib --release > "$results/gpu-unit-tests.log" 2>&1
cargo test --locked -p gumol --features gpu --test gpu-lj-agreement --release > "$results/gpu-agreement.log" 2>&1
cargo bench --locked --features gpu --bench gpu_lj > "$results/force-benchmark.log" 2>&1
for workload in lj cascade charged; do
    for atoms in 1000 10000 100000; do
        for repetition in 1 2 3; do
            for backend in cpu gpu; do
                args=()
                if [[ $backend == gpu ]]; then args+=(--require-gpu); fi
                target/release/examples/performance_probe --workload "$workload" \
                    --atoms "$atoms" --steps 100 "${args[@]}" \
                    > "$results/${workload}-${atoms}-${backend}-${repetition}.json" \
                    2> "$results/${workload}-${atoms}-${backend}-${repetition}.log"
            done
        done
    done
done
# Representative observable cadence (energy/virial computation, not disk I/O).
for backend in cpu gpu; do
    args=()
    if [[ $backend == gpu ]]; then args+=(--require-gpu); fi
    target/release/examples/performance_probe --workload cascade --atoms 10000 \
        --steps 100 --output-frequency 10 "${args[@]}" \
        > "$results/cascade-10000-observables-${backend}.json"
done
if command -v nsys >/dev/null 2>&1; then
    nsys profile --trace=cuda,nvtx --output="$results/cascade-profile" \
        target/release/examples/performance_probe --require-gpu \
        --workload cascade --atoms 10000 --steps 100 > "$results/profile.json"
fi
python3 scripts/summarize-pilot.py "$results" > "$results/summary.csv"
PILOT
echo "Pilot completed. Retrieve $results, then stop/terminate the Pod to stop compute billing."
