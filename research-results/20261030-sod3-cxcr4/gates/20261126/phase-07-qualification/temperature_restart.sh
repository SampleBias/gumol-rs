#!/usr/bin/env bash
# Run inside the pinned CUDA image with the verified input bundle mounted.
set -euo pipefail
umask 077
model=$1
results=$2
work=$(mktemp -d)
finish() {
  status=$?
  trap - EXIT
  set +e
  for arm in physiologic thermal; do
    arm_dir="$work/measurement/$arm"
    test -d "$arm_dir" || continue
    for name in spec.json result.json error.txt; do
      if test -f "$arm_dir/$name"; then cp "$arm_dir/$name" "$results/$arm-$name" || status=1; fi
    done
    # The backup holds the split samples. Return the other streams for field-by-field replay.
    for segment in uninterrupted restore/continued; do
      samples="$arm_dir/live/$segment/samples.jsonl"
      if test -f "$samples"; then
        cp "$samples" "$results/$arm-${segment##*/}-samples.jsonl" &&
          sha256sum "$results/$arm-${segment##*/}-samples.jsonl" || status=1
      fi
    done
    # Keep one complete restorable chain. Failed arms retain their available live records.
    archive=backup
    test -d "$arm_dir/backup/segment-2" || archive=live
    if test -d "$arm_dir/$archive"; then
      tar -C "$arm_dir" -cf - "$archive" | gzip -1 > "$work/$arm.tar.gz" &&
        cp "$work/$arm.tar.gz" "$results/$arm.tar.gz" &&
        sha256sum "$results/$arm.tar.gz" | tee "$results/$arm-sha256.txt" || status=1
    fi
  done
  printf '%s\n' "$status" > "$results/exit-status.txt"
  exit "$status"
}
trap finish EXIT
(cd "$model" && sha256sum --check --strict inputs.sha256)
nvidia-smi --query-gpu=name,driver_version,memory.total,compute_cap --format=csv,noheader | tee "$results/gpu.csv"
export DEBIAN_FRONTEND=noninteractive
timeout 180 apt-get update > "$work/install.log" 2>&1
timeout 300 apt-get install -y --no-install-recommends python3 build-essential cmake curl ca-certificates git pkg-config >> "$work/install.log" 2>&1
python3 -B scripts/phase2_cuda_preflight.py --nvrtc /usr/local/cuda/lib64/libnvrtc.so.12 | tee "$results/cuda.json"
export RUSTUP_HOME="$work/rustup" CARGO_HOME="$work/cargo" CARGO_TARGET_DIR="$work/target"
curl --retry 2 --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs -o "$work/rustup-init.sh"
sh "$work/rustup-init.sh" -y --profile minimal --default-toolchain 1.97.0 --no-modify-path
export PATH="$CARGO_HOME/bin:$PATH" RUSTUP_TOOLCHAIN=1.97.0 CUDA_ROOT=/usr/local/cuda
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:/usr/local/nvidia/lib64
cargo build --locked --release -p gumol --features gpu-coulomb-neighbors,pme --example study_segment
worker="$CARGO_TARGET_DIR/release/examples/study_segment"
sha256sum "$worker" | tee "$results/worker-sha256.txt"
python3 -B -u scripts/phase7_study_temperature_probe.py "$worker" "$model" "$work/measurement"
