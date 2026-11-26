#!/usr/bin/env bash
# Run from the verified source directory on the one-GPU preparation host.
set -euo pipefail
umask 077
model=$1
results=$2
scratch=$(mktemp -d)
mkdir "$scratch/heating"
started=$SECONDS
finish() {
  status=$?
  trap - EXIT
  set +e
  if test -f "$scratch/install.log"; then cp "$scratch/install.log" "$results/install.log"; fi
  tar -C "$scratch" -czf "$scratch/heating.tar.gz" heating &&
    cp "$scratch/heating.tar.gz" "$results/heating.tar.gz" &&
    sha256sum "$results/heating.tar.gz" | tee "$results/returned-sha256.txt" || status=1
  printf '%s\n' "$status" > "$results/exit-status.txt"
  exit "$status"
}
trap finish EXIT
(cd "$model" && sha256sum --check --strict inputs.sha256)
nvidia-smi --query-gpu=name,driver_version,memory.total,compute_cap --format=csv,noheader | tee "$results/gpu.csv"
export DEBIAN_FRONTEND=noninteractive
timeout 180 apt-get update > "$scratch/install.log" 2>&1
timeout 300 apt-get install -y --no-install-recommends python3 build-essential cmake curl ca-certificates git pkg-config >> "$scratch/install.log" 2>&1
python3 -B scripts/phase2_cuda_preflight.py --nvrtc /usr/local/cuda/lib64/libnvrtc.so.12 | tee "$results/cuda.json"
python3 - "$model" <<'PY'
import hashlib, json, pathlib, sys
model = pathlib.Path(sys.argv[1])
r = json.loads((model / 'release.json').read_bytes())
for name, field in [('system.prmtop', 'topology_sha256'), ('system.inpcrd', 'coordinates_sha256')]:
    digest = hashlib.sha256((model / name).read_bytes()).hexdigest()
    if any(r[level][field] != digest for level in ('coarse', 'fine')):
        raise SystemExit('pressure checks used a different model')
if (r['construct'] != 'CXCR4_reference-41001'
    or not all(r[k] is True for k in ('preheating_trial_checks_passed', 'native_vs_fine_passed',
                                      'mesh_convergence_passed', 'trial_coverage_passed'))
    or [c['step'] for c in r['fine']['checks']] != list(range(1, 9))):
    raise SystemExit('pressure trial prerequisites failed')
PY
export RUSTUP_HOME="$scratch/rustup" CARGO_HOME="$scratch/cargo" CARGO_TARGET_DIR="$scratch/target"
curl --retry 2 --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs -o "$scratch/rustup-init.sh"
sh "$scratch/rustup-init.sh" -y --profile minimal --default-toolchain 1.97.0 --no-modify-path
export PATH="$CARGO_HOME/bin:$PATH" RUSTUP_TOOLCHAIN=1.97.0 CUDA_ROOT=/usr/local/cuda
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:/usr/local/nvidia/lib64
rustc -Vv | tee "$results/toolchain.txt"
cargo build --release --locked --features gpu-coulomb-neighbors,pme -p gumol --example phase2_membrane_heating
worker="$CARGO_TARGET_DIR/release/examples/phase2_membrane_heating"
sha256sum "$worker" | tee "$results/worker-sha256.txt"
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
remaining=$((13680 - SECONDS + started))
test "$remaining" -gt 0
python3 - "$worker" "$model" "$scratch/heating" "$remaining" <<'PY'
import json, os, pathlib, resource, subprocess, sys, time
worker, model, out, remaining = sys.argv[1], pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3]), int(sys.argv[4])
start = time.monotonic()
p = subprocess.Popen([worker, model/'system.prmtop', model/'system.inpcrd', out, '--gpu-rtx-pro-6000', '266965'])
try:
    while p.poll() is None:
        left = remaining - (time.monotonic() - start)
        if left <= 0:
            p.terminate()
            try: p.wait(10)
            except subprocess.TimeoutExpired: p.kill(); p.wait()
            raise TimeoutError('heating wall limit')
        try: p.wait(timeout=min(60, left))
        except subprocess.TimeoutExpired:
            samples = out/'samples.jsonl'
            if samples.exists():
                lines = samples.read_bytes().splitlines()
                if lines: print('Heating sample', lines[-1].decode(), flush=True)
    if p.returncode: raise SystemExit(f'heating worker exit {p.returncode}')
finally:
    record = {'worker_exit':p.poll(), 'wall_seconds':time.monotonic()-start,
              'peak_rss_KiB':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}
    (out/'timing.json').write_text(json.dumps(record)+'\n')
PY
python3 - "$scratch/heating/capture.json" <<'PY'
import json, sys
r=json.load(open(sys.argv[1]))
print('Native heating receipt', json.dumps(r), flush=True)
if (r['completed_steps'] != 2000 or r['atoms'] != 266965 or r['constraints'] != 235151
    or r['device'] != {'pair':[2001,0,0], 'coulomb':[2001,0,0]}
    or r['hardware']['coulomb_neighbors_feature'] is not True or r['temperature_screen_passed'] is not True):
    raise SystemExit('native heating screen failed')
PY
