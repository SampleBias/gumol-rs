# Strict A100 CXCR4 benchmark

The benchmark exercises the bound `study_segment` worker on the repository's pinned CXCR4 membrane inputs. It compares one Rayon thread against the selected host thread count at 0.5 Å order-6 PME. Both timed segments use the same starting model, thermostat, step count and frame schedule. Reported ns/day is normalized from the native step loop, including scheduled trajectory writes and excluding setup, finalization and checkpoint replay.

## Build and test

Run from the repository root on an NVIDIA A100 host with Rust, CMake 3.x, a C++ toolchain, CUDA driver and CUDA development libraries (including NVRTC). Set `CUDA_ROOT` and `LD_LIBRARY_PATH` for the installed toolkit as needed. Python dependencies are `numpy`, `tqdm` and `openmm` (for force comparison).

```sh
cargo build --release --locked -p gumol --features gpu-coulomb-neighbors,pme,step-profiling \
    --bin gumol --example study_segment --example study_core_rmsd --example study_endpoint_forces
GUMOL_REQUIRE_GPU=1 cargo test --release --locked -p gumol \
    --features gpu-coulomb-neighbors,pme,step-profiling \
    --test gpu-lj-agreement --test gpu-coulomb-agreement -- --test-threads=1
```

## Run

Use a new node-local directory for each run. This avoids writing the live checkpoints on network storage. Replace the thread count with the number available on the host.

```sh
BIN="$PWD/target/release"
RUN="$HOME/gumol-a100-run"
python scripts/run_a100_protein_benchmark.py ablation --steps 4 --threads 12 \
    --bin-dir "$BIN" --output-dir "$RUN" --no-qualia
python scripts/archive_a100_benchmark.py ablation "$RUN" "$RUN-receipts" --threads 12
python scripts/verify_a100_benchmark_archive.py "$RUN-receipts" ablation --hashes-only
```

`smoke` runs a bounded CXCR4 reference restart and backup/restore check. `force` compares two strict GPU force reads on the same E343K endpoint with OpenMM Reference and checks convergence across the documented reference meshes (768 × 810 × 1024 and 800 × 840 × 1050). The force mode can generate an audited endpoint or accept `--audited-segment` pointing to an existing `live/uninterrupted` segment with its sibling `comparison.json`. A single `--reference-grid` override is diagnostic only. These checks do not establish sustained production throughput or energy parity.
