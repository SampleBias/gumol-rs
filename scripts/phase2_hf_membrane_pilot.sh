#!/usr/bin/env bash
# One fixed-cell POPC GPU pilot, not membrane equilibration.
set -euo pipefail
workspace=/home/s4mpl3bi4s/gumol-rs
output=/outputs
mkdir -p "$output"
exec > >(tee -a "$output/runner.log") 2>&1
trap 'code=$?; printf "%s\n" "$code" > /outputs/runner-exit-code' EXIT
cd "$workspace"
uname -a
nvidia-smi --query-gpu=name,driver_version,memory.total,compute_cap --format=csv,noheader
export DEBIAN_FRONTEND=noninteractive
apt-get update
apt-get install -y --no-install-recommends build-essential cmake curl ca-certificates git pkg-config python3 util-linux
python3 - <<'PY'
import hashlib, json
from pathlib import Path
root = Path.cwd()
bundle = json.loads((root / 'phase2-capacity-bundle-manifest.json').read_text())
for name, digest in bundle['files'].items():
    path = root / name
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise SystemExit(f'bundle content differs: {name}')
print('All bundled files match the manifest.')
PY
python3 scripts/phase2_cuda_preflight.py --nvrtc /usr/local/cuda/lib64/libnvrtc.so.12
export RUSTUP_HOME=/tmp/phase2-rustup CARGO_HOME=/tmp/phase2-cargo CARGO_TARGET_DIR=/tmp/phase2-target
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs -o /tmp/phase2-rustup-init.sh
sh /tmp/phase2-rustup-init.sh -y --profile minimal --default-toolchain 1.97.0
export PATH="$CARGO_HOME/bin:$PATH" CUDA_ROOT=/usr/local/cuda RUSTUP_TOOLCHAIN=1.97.0
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:/usr/local/nvidia/lib64
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
rustc --version --verbose
cargo build --locked --release --example phase2_membrane_pilot --features gpu,pme
mkdir "$output/pilot"
nvidia-smi --query-gpu=timestamp,utilization.gpu,memory.used --format=csv --loop=30 > "$output/gpu-monitor.csv" &
monitor_pid=$!
set +e
timeout 2800s /tmp/phase2-target/release/examples/phase2_membrane_pilot \
  dev_archive/generated/phase2-build/full-popc-source/popc-pairs-normalized.prmtop \
  dev_archive/generated/phase2-build/full-popc-continuous-9/stage-2.inpcrd \
  "$output/pilot" > "$output/pilot/stdout" 2> "$output/pilot/stderr"
worker_code=$?
kill "$monitor_pid" 2>/dev/null
wait "$monitor_pid" 2>/dev/null
python3 scripts/phase2_assess_membrane_pilot.py "$output/pilot" "$worker_code"
assessment_code=$?
set -e
if [ "$worker_code" -ne 0 ] || [ "$assessment_code" -ne 0 ]; then exit 1; fi
