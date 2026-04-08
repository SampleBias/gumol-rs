# Validation status and limitations

This document separates **what is regression-tested** in CI from **exploratory or heuristic** models. It is not a substitute for peer-reviewed dosimetry or materials validation.

## Regression-tested (automated)

| Area | What runs | Where |
|------|-----------|--------|
| Core energy & forces | Unit tests (pairs, Ewald/Wolf, etc.) | `cargo test -p gumol-core --lib` |
| Radiation module | Unit tests for tracks, environments, presets, `run_radiation_report` smoke | `cargo test -p gumol-sim --lib 'radiation::'` |
| Integration physics | NIST Lennard-Jones benchmarks, NVE drift (helium), SPCE, MC/MD suites | `cargo test -p gumol --tests --release` |
| GPU vs CPU (optional) | Homogeneous LJ pair forces vs CPU reference; **skips** without CUDA or if kernel init fails | `cargo test -p gumol --features gpu --test gpu-lj-agreement --release` |

Tolerances for the GPU agreement test are documented in [`tests/gpu-lj-agreement.rs`](../tests/gpu-lj-agreement.rs) (absolute and relative thresholds on force components).

## Exploratory / not a dosimetry product

- **Space radiation presets** (GCR, SPE, trapped belt, Mars surface) and **dose-rate estimates** are simplified schematics for simulation workflows, not certified mission dosimetry.
- **Water radiolysis, radical pools, and scavenging kinetics** are useful for mechanism exploration; calibrate against experiment for quantitative yields.
- **Collision cascades and damage metrics** depend on force fields and thresholds; compare to literature or MD codes for your material and energy range.

## Input-file integration tests

The `gumol-input` crate includes a legacy `rustc-test`–based harness (`tests/input.rs`) that may not build on current Rust toolchains. Until that is modernized, rely on manual TOML checks and library tests.
