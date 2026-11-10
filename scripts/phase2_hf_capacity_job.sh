#!/usr/bin/env bash
# Bounded capacity measurement on a cloud GPU; not a physical benchmark.
set -euo pipefail

workspace=/home/s4mpl3bi4s/gumol-rs
output=/outputs
mkdir -p "$output"
exec > >(tee -a "$output/runner.log") 2>&1
trap 'code=$?; printf "%s\n" "$code" > /outputs/runner-exit-code' EXIT
cd "$workspace"

uname -a
cat /etc/os-release
nvidia-smi --query-gpu=name,driver_version,memory.total,compute_cap --format=csv,noheader
export DEBIAN_FRONTEND=noninteractive
apt-get update
apt-get install -y --no-install-recommends build-essential cmake curl ca-certificates git pkg-config python3 python3-venv util-linux
# The bundle is read-only and may contain private project files. Check its
# recorded hashes before building or using its scientific inputs.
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
python3 -m venv /tmp/phase2-reference-python
/tmp/phase2-reference-python/bin/python -m pip install --disable-pip-version-check numpy==2.5.4
export RUSTUP_HOME=/tmp/phase2-rustup CARGO_HOME=/tmp/phase2-cargo CARGO_TARGET_DIR=/tmp/phase2-target
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs -o /tmp/phase2-rustup-init.sh
sh /tmp/phase2-rustup-init.sh -y --profile minimal --default-toolchain 1.97.0
export PATH="$CARGO_HOME/bin:$PATH" CUDA_ROOT=/usr/local/cuda RUSTUP_TOOLCHAIN=1.97.0
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:/usr/local/nvidia/lib64
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
capacity_steps=${PHASE2_CAPACITY_STEPS:-10}
if [[ "$capacity_steps" != 10 && "$capacity_steps" != 100 ]]; then
  printf 'Unsupported capacity step count: %s\n' "$capacity_steps" >&2
  exit 1
fi
capacity_arguments=(--steps "$capacity_steps")
if [[ -n "${PHASE2_CAPACITY_RESOURCE_FOLLOWUP:-}" ]]; then
  capacity_arguments+=(--resource-followup "$PHASE2_CAPACITY_RESOURCE_FOLLOWUP")
fi
rustc --version --verbose
cargo --version
/tmp/phase2-reference-python/bin/python -m pip freeze
cargo build --locked --release --example phase2_membrane_capacity --features gpu,pme

/tmp/phase2-reference-python/bin/python scripts/phase2_membrane_capacity.py \
  --topology dev_archive/generated/phase2-build/full-popc-source/popc-pairs-normalized.prmtop \
  --coordinates dev_archive/generated/phase2-build/full-popc-continuous-9/stage-2.inpcrd \
  --preparation dev_archive/generated/phase2-build/full-popc-continuous-9/manifest.json \
  --binary /tmp/phase2-target/release/examples/phase2_membrane_capacity \
  --output "$output/capacity" --backend both "${capacity_arguments[@]}" \
  --host-load-note 'Cloud job; CPU and GPU cases run sequentially. Other host load is not established.'
