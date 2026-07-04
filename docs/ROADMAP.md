# Gumol roadmap

Post-v0.2.0 work for electrostatics, GPU parity, radiation physics, and tech debt.

**Shipped on `main` (do not redo):**

- Wolf and Ewald real-space cell-list paths (threshold: 2000 charged atoms)
- Newton's-third-law neighbor-list force loop (`pairs_slice()`)
- Triclinic `NeighborList::distance2` via `cell.vector_image`
- Ewald energy/force geometry unified on `nearest_image` (CI: `tests/ewald-triclinic-force-energy.rs`)
- Cascade + force capping + GPU profile from TOML/CLI
- Criterion baselines documented in [GUIDE.md](./GUIDE.md#performance-benchmarks)

---

## Open work (prioritized)

### Tier A — High impact

| # | Item | Location | Suggested fix |
|---|------|----------|---------------|
| A4 | GPU force-field parity | `gumol-gpu/` | GPU skips 1–4 exclusions; use CPU post-process or exclusion table; wrap `GpuForceProvider` in `ForceProviderWithCap` when capping enabled |

### Tier B — Production MD accuracy

| # | Item | Location | Suggested fix |
|---|------|----------|---------------|
| B2 | PME / FFT electrostatics | New module | Optional PME via `rustfft` or `fftw`; feature flag |
| B4 | Berendsen compressibility | `gumol-sim/src/md/integrators.rs` | Wire `BerendsenBarostat::with_compressibility()` through TOML |
| B5 | Force-shifted LJ defaults | `gumol-input`, examples | Switch SPCE/LJ examples to `PairInteraction::force_shifted` |

### Tier C — Radiation physics

| # | Item | Location | Suggested fix |
|---|------|----------|---------------|
| C1 | Stochastic angular straggling | `track.rs` | Optional Gaussian θ sampling per step |
| C2 | Photon attenuation | `track.rs` | `P = 1 - exp(-μx)` instead of single half-depth interaction |
| C3 | Relativistic Bethe-Bloch | `track.rs` | Full relativistic or PSTAR tables for MeV ions |
| C4 | Spatial radical kinetics | `radicals.rs` | Compartment or diffusion model beyond uniform pool |
| C5 | Cascade phase thresholds | `cascade.rs` | Expose KE/thermal cutoffs in TOML; document sensitivity |

### Tier D — Tech debt

| # | Item | Notes |
|---|------|-------|
| D2 | `EnergyCache` MC path | O(N²) `Array2` in `gumol-core/src/sys/cache.rs`; NL for large MC |
| D3 | `prefer_fp32` | Documented as reserved in `gumol-gpu`; implement mixed precision or remove |

### Wolf / Ewald optional follow-ups

- Reuse `System` neighbor list for Wolf when NL cutoff ≥ Wolf cutoff (`gumol-core/src/energy/global/wolf.rs`)
- MC `move_molecule_cost` cell-list path (still O(N²))
- Ewald orthorhombic k-vector fast path (`ewald.rs:128`)
- Tighten Wolf NaCl brute-force tolerance with larger cutoff

---

## Architecture reference

**Electrostatics:**

```
System::potential_energy() → EnergyEvaluator::coulomb() → GlobalPotential::energy()
System::forces() → Forces::compute_into() → coulomb.forces() + globals
```

**Neighbor lists:**

```
simulations.rs → system.update_neighbor_list() → NeighborList::update()
compute.rs → pairs_slice() + Newton's 3rd law when NL present
```

Wolf/Ewald build temporary `NeighborList` at their own cutoff when N_charged ≥ 2000; they do not reuse the per-step system NL unless cutoffs match.

---

## Validation commands

```bash
cargo check --workspace
cargo test --workspace --lib --tests
cargo test --test nist-spce --test nist-lj
cargo test --test wolf-neighbor-agreement --test ewald-neighbor-agreement
cargo test --test neighbor-consistency --test ewald-triclinic-force-energy
cargo bench --bench scaling
cargo test --features gpu --test gpu-lj-agreement   # needs CUDA
```

Before changing electrostatics: compare O(N²) vs cell-list paths; use Ewald as accuracy reference on small systems (≤300 atoms).

---

## References

- Wolf et al., J. Chem. Phys. **110**, 8254 (1999)
- Yeh and Berkowitz, J. Chem. Phys. **111**, 3155 (1999)
- NIST SPCE: `tests/nist-spce.rs`
