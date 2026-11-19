#!/usr/bin/env bash
# Invoked by the job watchdog after the minimal Python bootstrap.
set -euo pipefail
umask 077
: "${PHASE2_GPU_WORK_DIR:?watchdog work directory required}"
: "${PHASE2_GPU_ARTIFACT_DIR:?watchdog artifact directory required}"
: "${PHASE2_GPU_DEADLINE_SECONDS:?watchdog deadline required}"
: "${PHASE2_BUNDLE_SHA256:?pinned bundle digest required}"
: "${PHASE2_IMAGE_DIGEST:?pinned image digest required}"
start=$SECONDS
work=$PHASE2_GPU_WORK_DIR
artifacts=$PHASE2_GPU_ARTIFACT_DIR
python3 /input/source/scripts/phase2_gpu_pilot_bundle.py --materialize /input \
    --destination "$work/bundle" --expected-sha256 "$PHASE2_BUNDLE_SHA256"
export PHASE2_BUNDLE_ROOT="$work/bundle"
workspace="$PHASE2_BUNDLE_ROOT/source"
cd "$workspace"
printf '%s\n' "$PHASE2_IMAGE_DIGEST" > "$artifacts/requested-image-digest.txt"
uname -a
cat /etc/os-release
nvidia-smi --query-gpu=name,driver_version,memory.total,compute_cap --format=csv,noheader
python3 scripts/phase2_cuda_preflight.py --nvrtc /usr/local/cuda/lib64/libnvrtc.so.12
nvidia-smi --query-gpu=timestamp,memory.used --format=csv,noheader,nounits --loop=2 \
    > "$artifacts/gpu-memory-device-wide.csv" 2> "$artifacts/gpu-memory.stderr" &
sampler=$!
trap 'kill "$sampler" 2>/dev/null || true; wait "$sampler" 2>/dev/null || true' EXIT
export DEBIAN_FRONTEND=noninteractive
apt-get install -y --no-install-recommends build-essential cmake curl ca-certificates git pkg-config python3-venv
python3 -m venv "$work/python"
"$work/python/bin/python" -m pip install --disable-pip-version-check numpy==2.5.4 openmm==8.6.1
export RUSTUP_HOME="$work/rustup" CARGO_HOME="$work/cargo" CARGO_TARGET_DIR="$work/target"
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs -o "$work/rustup-init.sh"
sh "$work/rustup-init.sh" -y --profile minimal --default-toolchain 1.97.0
export PATH="$CARGO_HOME/bin:$PATH" CUDA_ROOT=/usr/local/cuda RUSTUP_TOOLCHAIN=1.97.0
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:/usr/local/nvidia/lib64
: "${PHASE2_RAYON_NUM_THREADS:=1}"
case "$PHASE2_RAYON_NUM_THREADS" in
    1|2|4|8|16) ;;
    *) echo 'PHASE2_RAYON_NUM_THREADS must be 1, 2, 4, 8 or 16' >&2; exit 1 ;;
esac
export RAYON_NUM_THREADS="$PHASE2_RAYON_NUM_THREADS" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
printf 'RAYON_NUM_THREADS=%s\n' "$RAYON_NUM_THREADS"
rustc --version --verbose
cargo --version
"$work/python/bin/python" -m pip freeze
cargo build --locked --release --features gpu,pme \
    --example phase2_membrane_gpu_pilot --example phase2_npt_checkpoint_inspect

# These exact post-build executable hashes are recorded before dynamics starts.
"$work/python/bin/python" - "$work/target/release/examples" "$work/expected.json" <<'PY'
import hashlib, json, os, pathlib, sys
examples, out = map(pathlib.Path, sys.argv[1:])
bundle = pathlib.Path(os.environ['PHASE2_BUNDLE_ROOT'])
paths = {
    'topology': bundle / 'inputs/topology',
    'coordinates': bundle / 'inputs/coordinates',
    'frame': bundle / 'inputs/frame',
    'inspector': examples / 'phase2_npt_checkpoint_inspect',
    'binary': examples / 'phase2_membrane_gpu_pilot',
    'bundle': bundle / 'bundle-manifest.json',
    'runner': bundle / 'source/scripts/phase2_gpu_pilot_run.py',
    'auditor': bundle / 'source/scripts/phase2_gpu_pilot_audit.py',
    'energy_reference': bundle / 'source/scripts/phase2_gpu_pilot_energy_reference.py',
    'segment_auditor': bundle / 'source/scripts/phase2_npt_segment_audit.py',
    'segment_helper': bundle / 'source/scripts/phase2.py',
}
def sha(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()
out.write_text(json.dumps({name: sha(path) for name, path in paths.items()}, indent=2) + '\n')
PY
remaining=$((PHASE2_GPU_DEADLINE_SECONDS - (SECONDS - start) - 10))
if (( remaining < 1 )); then
    echo 'Internal work deadline reached before pilot' >&2
    exit 1
fi
"$work/python/bin/python" scripts/phase2_gpu_pilot_run.py \
    --topology "$PHASE2_BUNDLE_ROOT/inputs/topology" --coordinates "$PHASE2_BUNDLE_ROOT/inputs/coordinates" \
    --frame "$PHASE2_BUNDLE_ROOT/inputs/frame" --inspector "$work/target/release/examples/phase2_npt_checkpoint_inspect" \
    --binary "$work/target/release/examples/phase2_membrane_gpu_pilot" \
    --bundle "$PHASE2_BUNDLE_ROOT/bundle-manifest.json" --expected-sha256 "$work/expected.json" \
    --output "$artifacts/pilot" --timeout "$remaining"
