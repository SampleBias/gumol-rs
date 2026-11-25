# gumol-gpu

CUDA-accelerated pair force computation for [Gumol](../README.md).

## Scope

| Computed on GPU | Computed on CPU (inside `GpuForceProvider`) |
|-----------------|---------------------------------------------|
| Homogeneous Lennard-Jones pair forces | Bonds, angles, dihedrals, CMAP |
| Generalized multi-species pair potentials (LJ, ZBL, spline) | Ewald reciprocal space and the PME mesh |
| Wolf electrostatics (orthorhombic and infinite cells) | Triclinic Coulomb, and solvers without a device kernel |
| Ewald and PME real-space erfc sums | Global potentials |
| | Pair and Coulomb exclusions / 1–4 scaling |
| | Force capping |

The Coulomb kernel sums in-cutoff pairs at scale 1. The host then applies the CPU
solver's exclusion and 1–4 rule, and adds the CPU reciprocal contribution.
A triclinic cell keeps the whole Coulomb solver on the CPU. Pair-force
compatibility is unchanged: `--require-gpu` does not require Coulomb on the
device. `--require-gpu-coulomb` does.

## Requirements

- NVIDIA GPU with a working driver (`nvidia-smi` must succeed)
- CUDA toolkit (for NVRTC kernel compilation at runtime)
- Rust feature `gpu` on the root `gumol` crate

## Atom count limits

Each [`GpuProfile`](src/profile.rs) preset defines:

| Field | Meaning |
|-------|---------|
| `min_atoms_for_gpu` | Below this count the GPU path is skipped (CPU is faster) |
| `max_atoms` | Above this count the GPU path is rejected (VRAM guard) |

Preset defaults:

| Profile | min atoms | max atoms |
|---------|-----------|-----------|
| GTX 1050 | 1000 | 50 000 |
| GTX 1050 Ti | 800 | 50 000 |
| RTX 3050 Ti | 500 | 200 000 |
| RTX 3060 | 500 | 500 000 |
| RTX 4090 | 500 | 1 000 000 |
| A100 | 1000 | 2 000 000 |
| H100 | 1000 | 2 000 000 |

`GpuAccelerator::new()` detects the actual compute capability. Explicit
profiles remain available through `GpuProfile::from_name` and the TOML
`[gpu] profile` setting. Thresholds are heuristics, not measured crossover
guarantees or precise memory limits; benchmark the actual workload.

## Neighbor lists

Enable a neighbor list on the CPU before calling the GPU path:

```rust
system.enable_neighbor_list();
// After moving particles or changing the cell, and before calculating forces:
system.update_neighbor_list();
```

The main accelerator uses CSR adjacency built out to cutoff + skin. The list
is uploaded only when its rebuild generation changes; actual distances and
physical cutoffs are checked on every force call. Atom-type and parameter
buffers are updated when their contents change, not merely when sizes change.
Host staging and device allocations are reused. The old public cell-linked
kernel helpers are deprecated and now use correct all-pairs fallbacks.

The root Cargo feature `gpu-coulomb-neighbors` enables the same device adjacency
for Wolf and Ewald/PME real-space Coulomb. Ordinary GPU builds use the all-pairs
Coulomb kernel. In either build, `GpuAccelerator::set_coulomb_neighbor_list`
selects the search for an individual accelerator. If the list is absent, its
cutoff is too short, or the current geometry exceeds its skin, Coulomb uses
the all-pairs GPU kernel. Both searches use the same pair formula and host
exception corrections, including Ewald exceptions beyond the cutoff.

Without a neighbor list, the GPU falls back to an O(N²) kernel, which is only
practical for small systems.

Mixed LJ parameters, ZBL, and ZBL–LJ splines are supported. Missing pair
interactions remain zero. Unsupported pair potentials, force-shifted
interactions, triclinic cells, and intramolecular-only restrictions fall back
as a whole; no configured interaction is silently dropped. Bond exclusions,
1–4 scaling, bonded forces, Coulomb, global terms and final force caps are
applied on the CPU.

`GpuForceProvider::with_strict_mode(true)` rejects fallback with a panic (the
CLI catches it and returns exit code 4). `stats()` exposes completed GPU calls,
fallback requests, and CUDA errors. Low-level `compute_pair_forces` returns
uncorrected pair forces; use the provider for complete physical forces.

## Force capping

Force capping runs on the host after GPU pair forces are merged with CPU
contributions. In-kernel capping is not implemented. Use `System::set_force_capping`
or wrap providers with `ForceProviderWithCap` from `gumol-core`.

## Precision

All kernels use **FP64**. The `prefer_fp32` profile field is reserved for a
future mixed-precision path and currently has no effect.

## Testing

```bash
# Type-check GPU Rust code on a CPU host; does NOT compile/execute CUDA kernels
cargo check -p gumol -p gumol-gpu --features gpu,cudarc/ci-check --all-targets

# Strict tests on a CUDA host; no missing-device skips allowed
GUMOL_REQUIRE_GPU=1 cargo test -p gumol-gpu --lib --release
GUMOL_REQUIRE_GPU=1 cargo test -p gumol --features gpu --test gpu-lj-agreement --release

# Example
cargo run --example argon_gpu --features gpu
```

Never use `cudarc/ci-check` for an executable build: it suppresses CUDA linking
for type-checking only. Real kernel compilation, execution and numerical
agreement remain a separate GPU validation gate. See [benchmark protocol](../docs/BENCHMARKS.md).
