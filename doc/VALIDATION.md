# Validation status and limitations

This document separates **what is regression-tested** in CI from **exploratory or heuristic** models. It is not a substitute for peer-reviewed dosimetry or materials validation.

## CI jobs (`.github/workflows/ci.yml`)

Every push to `main`/`master` and every pull request runs:

| Job | Command / check | Purpose |
|-----|-----------------|--------|
| `merge-markers` | `git grep '<<<<<<<'` on `*.rs`, `*.toml`, `*.md` | Block unresolved merge conflicts |
| `fmt` | `cargo fmt --check` (nightly toolchain) | Formatting |
| `clippy` | `cargo clippy --workspace --lib --bins` | Lint (stable) |
| `test` | See rows below (after fmt + clippy pass) | Core regression suite |
| `gpu-lj-agreement` | `cargo test -p gumol --features gpu --test gpu-lj-agreement --release` | GPU vs CPU LJ forces (skips without CUDA) |

The `test` job runs, in order:

1. `cargo test -p gumol-core --lib`
2. `cargo test -p gumol-gpu --lib`
3. `cargo test -p gumol-sim --lib`
4. `cargo test -p gumol --tests --release`

Integration tests under `tests/` include NIST Lennard-Jones and SPCE benchmarks, MD/MC suites (helium, water, NaCl, butane, methane, argon, ethane), documentation examples (`tests/docs.rs`), and Wolf neighbor-list agreement (`tests/wolf-neighbor-agreement.rs`).

**Not in CI today:** `gumol-input` integration tests (legacy `rustc-test` harness — Dev 02), cascade end-to-end smoke tests (Dev 08), Criterion benchmarks (Dev 06).

## Regression-tested (automated)

| Area | What runs | Where |
|------|-----------|--------|
| Core energy & forces | Unit tests (pairs, Ewald/Wolf, neighbor lists, etc.) | `cargo test -p gumol-core --lib` |
| gumol-sim (incl. radiation, output, thermostats) | Full library unit tests | `cargo test -p gumol-sim --lib` |
| Integration physics | NIST Lennard-Jones benchmarks, NVE drift (helium), SPCE, MC/MD suites | `cargo test -p gumol --tests --release` |
| Wolf cell-list vs O(N²) | Energy/force agreement on charged lattices | `tests/wolf-neighbor-agreement.rs` (in integration job above) |
| GPU vs CPU (optional) | Homogeneous LJ pair forces vs CPU reference; **skips** without CUDA or if kernel init fails | `cargo test -p gumol --features gpu --test gpu-lj-agreement --release` |

Tolerances for the GPU agreement test are documented in [`tests/gpu-lj-agreement.rs`](../tests/gpu-lj-agreement.rs) (absolute and relative thresholds on force components).

## Exploratory / not a dosimetry product

- **Space radiation presets** (GCR, SPE, trapped belt, Mars surface) and **dose-rate estimates** are simplified schematics for simulation workflows, not certified mission dosimetry.
- **Water radiolysis, radical pools, and scavenging kinetics** are useful for mechanism exploration; calibrate against experiment for quantitative yields.
- **Collision cascades and damage metrics** depend on force fields and thresholds; compare to literature or MD codes for your material and energy range.

## Input-file integration tests

| Area | What runs | Where |
|------|-----------|--------|
| TOML simulation & interactions fixtures | Good/bad fixture suites, radiation block, negative paths | `cargo test -p gumol-input` |

Fixtures live under `gumol-input/tests/simulation/` and `gumol-input/tests/interactions/`. Expected errors in `bad/` files use a `#^ message` line. A draft `[cascade]` fixture (`cascade-draft.toml`) is ignored until Dev 07 implements parsing.
