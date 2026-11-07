# Gumol roadmap

Post-v0.2.0 work for electrostatics, GPU parity, radiation physics, and tech debt.

**Shipped on `main` (do not redo):**

- Wolf and Ewald real-space cell-list paths with skin-cached `NeighborList` (threshold: 2000 charged atoms)
- Newton's-third-law neighbor-list force loop (`pairs_slice()`) and single-pass per-step NL updates in `Simulation::run`
- Triclinic `NeighborList::distance2` via `cell.vector_image`
- Ewald energy/force geometry unified on `nearest_image` (CI: `tests/ewald-triclinic-force-energy.rs`)
- Smooth Particle-Mesh Ewald (`Pme`, `--features pme`) wired into `gumol-input` (`[coulomb] pme`) and CI
- `BerendsenBarostat` isotropic cell scaling fix ($\eta$ linear / $\eta^3$ volume), initial force setup, and TOML `compressibility`
- `zbl`, `spline` (`PotentialSpline`), and `cutoff = { force_shifted = ... }` exposed in `gumol-input` TOML and `ForceShifted` GPU kernel support
- Cached topological exclusion pairs in `GpuForceProvider` and safe static NVRTC arch flag lookup
- 3D Highland Gaussian angular straggling, Box-Muller energy straggling, bounded exponential photon attenuation, reconciled SOD3 kinetics ($k_{\text{cat}}/K_m = 2 \times 10^9\text{ M}^{-1}\text{s}^{-1}$), and radiolysis yield reporting in `[radiation]`
- Compact $O(m \cdot N)$ scratch buffer in `EnergyCache::move_molecule_cost`
- Cascade + force capping + GPU profile from TOML/CLI
- Criterion baselines documented in [GUIDE.md](../../docs/GUIDE.md#performance-benchmarks)

---

## Approved phases 1–3 implementation

- Correctness: combined velocity/acceleration timestep bound; stepwise cascade
  budgets and independent output cadence; actual steps/time and partial reports;
  validation without output/log side effects; photon transmission and bounded
  charged energy deposition; reciprocal-cell transpose and CSVR noise fixes.
- Validation: trajectory-wide energy convergence, PME grid convergence and
  energy derivatives, multi-seed thermostat distribution checks in CI, and
  serial CPU/runtime/memory/output benchmarks. See [validation](../../doc/VALIDATION.md)
  and [measurements](../../docs/BENCHMARKS.md).
- CPU performance: sparse finite-cutoff MC energy storage/local trial queries;
  cell searches for tilted and thin boxes; reusable PME mesh/FFT/stencil/influence
  storage with shared reciprocal energy/force/virial evaluation.

These changes do not extend GPU force-field coverage, add checkpoints or new
ensembles, or supply calibrated radiation transport tables.

## Advanced radiation parameters

Native PDB building, CMAP, GPU Coulomb, reference-checked dosimetry, and direct
protein ionization are specified as their own module plan in
[advanced-radiation-parameters](../../docs/advanced-radiation-parameters/README.md).
That plan is the source of truth for those five items. The open-work tables
below stay the post-v0.2.0 list and do not schedule this module.

## Open work (prioritized)

### Tier A — High impact

| # | Item | Location | Suggested fix |
|---|------|----------|---------------|
| A4 | GPU force-field parity (angles/dihedrals/coulomb) | `gumol-gpu/` | Extend GPU kernel beyond non-bonded pair + bond + CPU exclusion correction |

### Tier C — Radiation physics

| # | Item | Location | Suggested fix |
|---|------|----------|---------------|
| C3 | Relativistic Bethe-Bloch | `track.rs` | Full relativistic or PSTAR tables for GeV ions |
| C4 | Spatial radical kinetics | `radicals.rs` | Compartment or reaction-diffusion PDE beyond well-mixed pool |
| C5 | Cascade phase thresholds | `cascade.rs` | Calibrate the exposed KE/thermal cutoffs and document sensitivity |

### Tier D — Tech debt

| # | Item | Notes |
|---|------|-------|
| D3 | `prefer_fp32` | Documented as reserved in `gumol-gpu`; implement mixed precision or remove |

### Wolf / Ewald optional follow-ups

- Reuse `System` neighbor list for Wolf when NL cutoff ≥ Wolf cutoff (`gumol-core/src/energy/global/wolf.rs`)
- Incremental reciprocal electrostatics for MC (the sparse pair cache only accelerates finite-cutoff pair terms)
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
