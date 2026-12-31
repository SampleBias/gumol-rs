![Gumol ASCII-art banner: a molecular dynamics simulation engine for radiation environments](docs/assets/gumol-banner.png)

# Gumol

Gumol is a headless classical molecular simulation engine written in Rust. It computes energies and forces, propagates molecular dynamics (MD), samples Monte Carlo moves, and minimizes structures. The CLI takes a TOML input and can emit versioned JSON for automation. The Rust crates expose the engine for programmatic use.

## Simulation methods

- **Inputs and dynamics:** Read PDB, XYZ, and other Chemfiles-supported formats with TOML interaction parameters, or import supported Amber topology and coordinate files. Configure periodic cells, thermostats, bond constraints, and pressure coupling, including constrained stochastic cell rescaling (C-rescale).
- **Electrostatics and CUDA:** CPU solvers include Wolf, Ewald, and optional particle-mesh Ewald (PME). CUDA offloads pair forces, real-space electrostatics, fully on-device Verlet cell-list neighbor construction (with warp-cooperative shared-memory Bitonic Sort), bonded interactions, LJ/Coulomb 1–4 exclusions, SETTLE/SHAKE/RATTLE constraints, GPU-resident NVT Velocity-Verlet integration, and single-pass FP64 atomic virials for constrained isotropic and semi-isotropic C-rescale NPT in orthorhombic and triclinic cells. Double-precision smooth PME (SPME) uses cuFFT with bit-deterministic fixed-point (`i64`) charge spreading by default (`GUMOL_GPU_PME_DETERMINISTIC=1`).
- **Restart and analysis:** Supported MD configurations save and resume checksummed checkpoints, including the binary `.gckpt` format. Deterministic fixed-point GPU SPME preserves byte-exact fresh-process restarts at full GPU speed (use `--no-gpu-pme` if CPU reciprocal PME is explicitly desired). Recorded-run tools support input and output verification, fitted backbone RMSD, per-atom fluctuations, radius of gyration, and selected distances.

## Build and run

From the repository root, with stable Rust, Cargo, CMake, and a C/C++ toolchain:

```sh
cargo build --release --locked --bin gumol --features pme
./target/release/gumol --validate --output-format json tests/data/md-helium/nve-verlet.toml
./target/release/gumol --steps 1 --output-format json tests/data/md-helium/nve-verlet.toml
```

The first invocation validates the input without opening configured outputs; the second runs one MD step. Omit `--steps` to use the step count in the input. In JSON mode, stdout contains one result object; diagnostics go to stderr.

On a compatible NVIDIA host, build with `--features gpu,pme`. At runtime, `--gpu` allows CPU fallback, `--require-gpu` requires device pair forces, and `--require-gpu-coulomb` requires device real-space electrostatics. Neither strict flag requires GPU reciprocal PME. Run the CPU regression smoke with `sh scripts/ci/cpu-release-smoke.sh`.

## Research scope

Gumol includes exploratory models for collision cascades, particle tracks, absorbed dose, and water radiolysis. Quantitative use requires validation for the material and exposure conditions. The [SOD3 and CXCR4 study roadmap](docs/study-readiness/README.md) treats temperature as a stress proxy; the thermal simulations do not establish radiation protection or biological efficacy.

[Engine roadmap](docs/ENGINE_ROADMAP.md) · [Input and workflow guide](docs/GUIDE.md) · [CLI reference](docs/AGENT_CLI.md) · [Benchmarks](docs/BENCHMARKS.md) · [Radiation model limits](doc/VALIDATION.md) · [Contributing](Contributing.md)

Gumol is an independent fork of [Lumol](https://github.com/lumol-org/lumol), distributed under the [BSD 3-Clause license](LICENSE). See [AUTHORS](AUTHORS) for attribution.
