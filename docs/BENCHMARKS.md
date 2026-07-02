# Gumol performance benchmarks

Criterion benchmarks live under `benches/`. Run them in **release** mode on a quiet machine for comparable numbers.

## Hardware baseline (2026-07-02)

| Component | Value |
|-----------|-------|
| CPU | Intel Core i7-6700 @ 3.40 GHz (4 cores / 8 threads) |
| RAM | 16 GiB |
| GPU | NVIDIA GeForce GTX 1050 Ti (4 GiB) — optional, `--features gpu` |
| OS | Linux 7.0.9-arch2-1 |
| Rust | 1.93.1 (stable) |

Re-running on the same hardware should agree within **±10%** (Criterion noise, thermal throttling, background load). Treat larger swings as regressions worth investigating.

## Commands

All benchmarks:

```bash
cargo bench
```

Individual suites:

```bash
cargo bench --bench argon
cargo bench --bench water
cargo bench --bench nacl
cargo bench --bench propane
cargo bench --bench scaling
cargo bench --features gpu --bench gpu_lj   # skips GPU cases when CUDA/NVRTC unavailable
```

Filter a single case (Criterion passes arguments after `--`):

```bash
cargo bench --bench scaling -- scaling::lj::force/neighbor_list/5000
cargo bench --bench argon -- argon::force
```

HTML reports are written to `target/criterion/`.

## Baseline tables (median time)

Recorded with `cargo bench --release` on the hardware above. Values are Criterion **median** estimates.

### Argon (300 atoms, LJ, PDB + TOML)

| Benchmark | Median |
|-----------|--------|
| `argon::energy` | 368 µs |
| `argon::force` | 427 µs |
| `argon::atomic_virial` | 510 µs |
| `argon::molecular_virial` | 709 µs |
| `argon::move_molecule_cost` | 23.8 µs |
| `argon::move_all_molecules_cost` | 1.86 ms |

### Water (100 molecules, Ewald α=8 Å, kmax=7; Wolf rc=9 Å)

| Benchmark | Median |
|-----------|--------|
| `water::ewald::energy` | 514 µs |
| `water::ewald::force` | 711 µs |
| `water::ewald::atomic_virial` | 543 µs |
| `water::ewald::molecular_virial` | 1.09 ms |
| `water::ewald::move_molecule_cost` | 61.8 µs |
| `water::ewald::move_all_molecules_cost` | 1.02 ms |
| `water::wolf::energy` | 172 µs |
| `water::wolf::force` | 159 µs |
| `water::wolf::atomic_virial` | 168 µs |
| `water::wolf::molecular_virial` | 162 µs |
| `water::wolf::move_molecule_cost` | 54.6 µs |
| `water::wolf::move_all_molecules_cost` | 704 µs |

### NaCl (216 atoms, ionic)

| Benchmark | Median |
|-----------|--------|
| `nacl::ewald::energy` | 450 µs |
| `nacl::ewald::force` | 649 µs |
| `nacl::ewald::atomic_virial` | 468 µs |
| `nacl::ewald::molecular_virial` | 1.03 ms |
| `nacl::ewald::move_molecule_cost` | 23.8 µs |
| `nacl::ewald::move_all_molecules_cost` | 1.02 ms |
| `nacl::wolf::energy` | 129 µs |
| `nacl::wolf::force` | 119 µs |
| `nacl::wolf::atomic_virial` | 126 µs |
| `nacl::wolf::molecular_virial` | 169 µs |
| `nacl::wolf::move_molecule_cost` | 20.2 µs |
| `nacl::wolf::move_all_molecules_cost` | 651 µs |

### Propane (single molecule, bonded + LJ)

| Benchmark | Median |
|-----------|--------|
| `propane::energy` | 366 µs |
| `propane::force` | 402 µs |
| `propane::atomic_virial` | 283 µs |
| `propane::molecular_virial` | 387 µs |
| `propane::move_molecule_cost` | 68.7 µs |
| `propane::move_all_molecules_cost` | 660 µs |

## Scaling study (`benches/scaling.rs`)

Homogeneous LJ argon (`make_lj_argon`) and alternating-charge lattices (`make_charged_lattice`) at **N = 500, 2000, 5000, 10000**. Neighbor-list paths rebuild the cell list each call (same as Wolf/Ewald internal helpers); LJ pair forces use a persistent neighbor list on the system.

### LJ forces: naive O(N²) vs cell-linked neighbor list

| N | naive | neighbor list | speedup |
|---|-------|---------------|---------|
| 500 | 897 µs | 239 µs | 3.8× |
| 2000 | 12.4 ms | 1.52 ms | 8.1× |
| 5000 | 73.2 ms | 3.04 ms | 24× |
| 10000 | 294 ms | 6.30 ms | 47× |

### Wolf forces: direct O(N²) vs cell-linked path

Wolf cutoff 9 Å. Automatic dispatch uses the cell list when N_charged ≥ 2000; these benches call explicit APIs.

| N | direct | cell list | notes |
|---|--------|-----------|-------|
| 500 | 956 µs | 3.67 ms | direct wins (list build overhead) |
| 2000 | 11.7 ms | 8.26 ms | crossover near threshold |
| 5000 | 72.1 ms | 22.2 ms | 3.2× |
| 10000 | 286 ms | 38.7 ms | 7.4× |

### Ewald real-space forces: direct vs neighbor list (F2)

Ewald rc=8 Å, kmax=7. Real-space term only (`real_space_forces_*`).

| N | direct | neighbor list | speedup |
|---|--------|---------------|---------|
| 500 | 964 µs | 1.90 ms | direct wins |
| 2000 | 15.0 ms | 6.82 ms | 2.2× |
| 5000 | 69.1 ms | 12.5 ms | 5.5× |
| 10000 | 268 ms | 28.0 ms | 9.6× |

## GPU benchmarks (`benches/gpu_lj.rs`, feature `gpu`)

Compares CPU `Forces` vs `GpuAccelerator::compute_pair_forces` on homogeneous LJ argon.

**Skip behavior:** if no CUDA device is present, NVRTC/kernel init fails, or the probe force call returns `None`/`Err`, only CPU benches run and a message is printed to stderr (same policy as `tests/gpu-lj-agreement.rs`).

CPU-only results from baseline hardware (GPU probe skipped — NVRTC arch mismatch on default profile):

| N | CPU |
|---|-----|
| 500 | 898 µs |
| 1000 | 3.18 ms |
| 2000 | 12.9 ms |

On a working CUDA setup, also expect `gpu_lj::force/gpu/{500,1000,2000}` entries in the Criterion output.

## CI policy

Benchmarks are **not** run in CI (too noisy on shared runners). CI runs unit/integration tests only; see `.github/workflows/ci.yml`.

## Release checklist

Before tagging a release that claims performance work:

1. Run `cargo bench` on a dedicated machine; note CPU model and Rust version in the release notes if numbers change.
2. Compare medians to the tables above; investigate regressions >10% on the same hardware.
3. If neighbor-list or Ewald/Wolf code changed, re-run `cargo bench --bench scaling` and update this file.
4. With CUDA available, run `cargo bench --features gpu --bench gpu_lj` and record GPU rows.
5. Confirm `cargo test --workspace` still passes.

## Criterion settings

| Bench | sample size | measurement |
|-------|-------------|-------------|
| argon, water, nacl, propane | 100 (default) | 5 s |
| scaling | 20 | 3 s |
| gpu_lj | 15 | default |

Scaling benches use flat sampling to reduce overhead at large N.
