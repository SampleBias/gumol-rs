# gumol-gpu

CUDA-accelerated pair force computation for [Gumol](../README.md).

## Scope

| Computed on GPU | Computed on CPU (inside `GpuForceProvider`) |
|-----------------|---------------------------------------------|
| Homogeneous Lennard-Jones pair forces | Bonds, angles, dihedrals |
| Generalized multi-species pair potentials (LJ, ZBL, spline) | Coulomb / electrostatics |
| | Global potentials |
| | Intramolecular pair exclusions / scaling |
| | Force capping |

Electrostatics are excluded from GPU kernels by design. Systems with Coulomb
enabled may still use the GPU for pair forces when otherwise compatible.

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

Select a profile with `GpuProfile::from_name("rtx_3050_ti")` or architecture
aliases such as `"turing"`. See `GpuProfile::available_names()` for the full list.

## Neighbor lists

For systems with **more than 500 atoms**, enable a neighbor list on the CPU
before calling the GPU path:

```rust
system.enable_neighbor_list();
```

Without a neighbor list, the GPU falls back to an O(N²) kernel, which is only
practical for small systems.

## Force capping

Force capping runs on the host after GPU pair forces are merged with CPU
contributions. In-kernel capping is not implemented. Use `System::set_force_capping`
or wrap providers with `ForceProviderWithCap` from `gumol-core`.

## Precision

All kernels use **FP64**. The `prefer_fp32` profile field is reserved for a
future mixed-precision path and currently has no effect.

## Testing

```bash
# Unit tests (no GPU required; availability test skips when no device)
cargo test -p gumol-gpu --lib

# CPU vs GPU pair-force agreement (skips without CUDA)
cargo test -p gumol --features gpu --test gpu-lj-agreement --release

# Example
cargo run --example argon_gpu --features gpu
```
