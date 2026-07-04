# Handoff: Wolf Summation Optimization & Accuracy Roadmap

**Audience:** Next developer continuing performance and accuracy work on Gumol.  
**Last updated:** 2026-07-04  
**Baseline commit:** `f0e6c93` — *Ewald real-space neighbor list, triclinic geometry, force-loop Newton's 3rd law, cascade TOML/CLI, benchmarks*  
**Doc reconciliation:** 2026-07-04 — Wolf **and** Ewald real-space cell-list paths are **implemented**; Tier A2/A3/B1 complete; see §3–5 below.

---

## 1. Project context

Gumol is a Rust molecular dynamics / radiation simulation engine (forked from Lumol). The workspace is split into:

| Crate | Role |
|-------|------|
| `gumol-core` | Potentials, forces, neighbor lists, electrostatics |
| `gumol-sim` | MD/MC integrators, radiation cascade, thermostats |
| `gumol-gpu` | CUDA pair-force kernels (optional `gpu` feature) |
| `gumol-input` | TOML input parsing |

Electrostatics are provided by **Ewald** (accurate, expensive) or **Wolf** (fast, approximate). Non-bonded van der Waals use **cell-linked neighbor lists** when enabled. **Both Wolf and Ewald real-space now use cell-list paths** for large charged systems (N ≥ 2000 charged atoms); the force loop exploits Newton's third law via `pairs_slice()`. **PME/FFT is not implemented** — that is the main remaining electrostatics efficiency gap.

---

## 2. What was already done (do not redo)

Recent work on `main` (`ad0825a`) landed the following. Build on it; don't regress.

### Efficiency (already merged)
- **Pair forces:** eliminated double-`sqrt` (`f(r) * d / r` pattern) in [`gumol-core/src/sys/compute.rs`](../gumol-core/src/sys/compute.rs)
- **Neighbor-list force loop (F1):** NL branch iterates `pairs_slice()` with Newton's third law + `ThreadLocalVec` (no more double pair evaluation); `AtomicVirial` NL path mirrors it
- **Ewald real-space neighbor list (F2):** `EWALD_CELL_LIST_THRESHOLD = 2000`; `real_space_energy/forces/atomic_virial` dispatch to a temporary `NeighborList` at `self.rc` for large charged systems — see [`gumol-core/src/energy/global/ewald.rs`](../gumol-core/src/energy/global/ewald.rs)
- **Ewald geometry unified (F3):** `real_space_energy_*` and `real_space_forces_*` both use `configuration.nearest_image(i, j)`
- **Triclinic neighbor distances (Tier A2):** `NeighborList::distance2` uses `system.cell().vector_image(&mut dr)` (correct for triclinic cells)
- **Force buffer reuse:** `Forces::compute_into` + `System::forces_into` in [`gumol-core/src/sys/system.rs`](../gumol-core/src/sys/system.rs); integrators use `self.forces` buffers
- **Neighbor list:** auto-enabled for MD when N ≥ 500 in [`gumol-sim/src/simulations.rs`](../gumol-sim/src/simulations.rs); parallel cell-pair build in [`gumol-core/src/sys/neighbor.rs`](../gumol-core/src/sys/neighbor.rs)
- **NL rebuild trigger (F9):** `NeighborList::update` calls `refresh_max_displacement` each step so fast atoms trigger a rebuild before the skin is breached
- **NL energy/virial:** parallel `pairs_slice().par_iter()` in [`gumol-core/src/sys/energy.rs`](../gumol-core/src/sys/energy.rs) and [`gumol-core/src/sys/compute.rs`](../gumol-core/src/sys/compute.rs)
- **GPU:** persistent device buffers via `PersistentState` in [`gumol-gpu/src/lib.rs`](../gumol-gpu/src/lib.rs) and [`gumol-gpu/src/memory.rs`](../gumol-gpu/src/memory.rs)
- **Dead code removed:** `compute_old.rs`

### Accuracy (already merged)
- **Force-shifted truncation:** `PairInteraction::force_shifted()` in [`gumol-core/src/energy/pairs.rs`](../gumol-core/src/energy/pairs.rs)
- **Electronic stopping:** timestep-aware `v *= exp(-β·dt/m)` in [`gumol-sim/src/md/electronic_stopping.rs`](../gumol-sim/src/md/electronic_stopping.rs); MD driver calls `set_timestep(dt)` via [`gumol-sim/src/propagator.rs`](../gumol-sim/src/propagator.rs)
- **Bethe-Bloch:** `TrackGenerator::let_in_target()` uses `set_target_material()` fields in [`gumol-sim/src/radiation/track.rs`](../gumol-sim/src/radiation/track.rs)
- **Integrator setup:** initial force evaluation in `VelocityVerlet::setup` / `LeapFrog::setup`
- **Steepest descent:** convergence metric recomputed at accepted position

---

## 3. Wolf summation — current state

**File:** [`gumol-core/src/energy/global/wolf.rs`](../gumol-core/src/energy/global/wolf.rs)

### What it does
- Implements Wolf et al. 1999 shifted `erfc` Coulomb summation with real-space cutoff `r_c`
- Default splitting: `α = π / r_c` via `Wolf::new(cutoff)`; configurable via `Wolf::with_alpha(cutoff, alpha)`
- Self-energy correction per atom
- Supports `PairRestriction` (1–4 exclusions, scaling) via `CoulombicPotential::set_restriction`
- **Cell-list path:** when charged atom count ≥ `WOLF_CELL_LIST_THRESHOLD` (2000), `energy`, `forces`, and `atomic_virial` use a temporary or supplied neighbor list at the Wolf cutoff; below the threshold the direct O(N²) path is kept (build cost dominates)

### Hot paths

| Method | Small systems | Large charged systems (N ≥ 2000) | Notes |
|--------|---------------|----------------------------------|-------|
| `energy` | O(N²) direct | O(N) via neighbor list | Agreement tested in CI |
| `forces` | O(N²) direct | O(N) via neighbor list | Uses `nearest_image` + Newton's 3rd law |
| `atomic_virial` | O(N²) direct | O(N) via neighbor list | |
| `molecular_virial` | O(N²) | O(N²) | MC path still all-pairs |
| `move_molecule_cost` (MC) | **Serial** O(N²) | **Serial** O(N²) | Lower priority |

**Regression test:** [`tests/wolf-neighbor-agreement.rs`](../tests/wolf-neighbor-agreement.rs) — direct vs cell-list energy and forces match within 1e-10 on cubic and triclinic cells.

### Known accuracy limitations

1. **Large cutoff required.** Doc example uses 12 Å; unit tests use 8 Å with relaxed tolerances (~1e-2 vs brute Coulomb for NaCl).
2. **No reciprocal space.** Wolf is a real-space truncation; long-range error scales with `r_c` and `α`. Not suitable for highly charged / heterogeneous systems without very large cutoffs.
3. **Energy vs force geometry.** Resolved (Tier A3): all Ewald real-space paths use `nearest_image`; Wolf energy uses `nearest_image` consistently with forces. `tests/ewald-triclinic-force-energy.rs` guards this in CI.
4. **MC and molecular virial** still use O(N²) loops; cell-list optimization not wired there yet.

### Status since `f0e6c93`

The Wolf cell-list branch, `Wolf::with_alpha`, and `tests/wolf-neighbor-agreement.rs` are **merged on `main`**. The Ewald real-space cell-list path (F2), unified `nearest_image` geometry (F3), triclinic `distance2` (Tier A2), Newton's-third-law NL force loop (F1), and skin-displacement rebuild (F9) are also **merged on `main`**, with agreement tests in CI. Do not re-implement any of these.

---

## 4. Remaining electrostatics work (efficiency)

### Wolf — done ✅

The cell-list path described below is **implemented**. Validation is in CI via `tests/wolf-neighbor-agreement.rs`.

```mermaid
flowchart TD
    WolfCompute[Wolf energy/forces/virial] --> SizeCheck{n_charged ≥ 2000?}
    SizeCheck -->|No| AllPairs[O N² direct loop]
    SizeCheck -->|Yes| BuildNL[NeighborList at Wolf cutoff]
    BuildNL --> CellLoop[Iterate pairs_slice / adjacency]
    CellLoop --> WolfKernel[energy_pair / force_pair per pair]
```

### Ewald real-space — done ✅

The cell-list path mirrors Wolf. Validation is in CI via `tests/ewald-neighbor-agreement.rs` (energy/forces match within 1e-10) and `tests/ewald-triclinic-force-energy.rs` (real-space forces match energy finite differences on triclinic cells).

```mermaid
flowchart TD
    EwaldCompute[Ewald real-space energy/forces/virial] --> SizeCheck{n_charged ≥ 2000?}
    SizeCheck -->|No| AllPairs[O N² direct loop, nearest_image]
    SizeCheck -->|Yes| BuildNL[NeighborList at Ewald rc]
    BuildNL --> CellLoop[Iterate pairs_slice]
    CellLoop --> EwaldKernel[real_space_*_pair per pair]
```

`build_neighbor_list` uses `NeighborList::with_update_frequency(self.rc, 1)` so the NL cutoff always matches the Ewald real-space cutoff (it does **not** reuse the system NL, whose cutoff is driven by pair potentials).

**Optional follow-ups (not blocking v0.2.0):**

#### 4.1 Integrate with `System` neighbor list (medium effort)

When `system.neighbor_list()` exists **and** its cutoff ≥ Wolf cutoff:
- Reuse the existing list instead of rebuilding.
- Caveat: the system's NL cutoff is driven by **pair potentials** (`maximum_cutoff()`), which may differ from Wolf's cutoff. If Wolf cutoff > pair cutoff, the NL will miss long-range Coulomb pairs — **do not reuse** without verifying cutoffs match.

Suggested API addition on `System`:
```rust
pub fn coulomb_cutoff(&self) -> Option<f64> {
    self.coulomb_potential.as_ref().and_then(|p| p.cutoff())
}
```

#### 4.2 Optimize MC `move_molecule_cost` (lower priority)

Currently serial O(N·M). For MC with Wolf:
- Precompute per-molecule neighbor lists, or
- Restrict delta to pairs involving moved molecule atoms only via cell list centered on the moved COM.

#### 4.3 Micro-optimizations (quick wins)

- In `energy()`, use `nearest_image` + `norm()` consistently with `forces()`.
- Skip `sqrt` in virial where possible: `force_pair(qi*qj, r) * rij` already avoids `normalized()`.
- Consider caching `qi * qj` products per type pair for homogeneous electrolytes.

### Validation for Wolf changes

| Test | Location | Purpose |
|------|----------|---------|
| Existing Wolf unit tests | `wolf.rs` `mod tests` | Regression: energy, forces, virial, MC cache |
| NaCl brute-force comparison | `wolf.rs:365` | Accuracy gate (~1e-2 today; tighten as cutoff increases) |
| NIST SPCE (Ewald reference) | [`tests/nist-spce.rs`](../tests/nist-spce.rs) | Do **not** use for Wolf — Ewald is the reference for water |
| Wolf NL vs O(N²) agreement | [`tests/wolf-neighbor-agreement.rs`](../tests/wolf-neighbor-agreement.rs) | **In CI** — energy/forces match within 1e-10 |

Suggested benchmark:
```bash
cargo bench --bench water   # baseline
# Add a wolf_bench.rs comparing O(N²) vs cell-list at N = 2k, 5k, 10k
```

---

## 5. Accuracy roadmap (next steps, prioritized)

Ordered by impact-to-effort for the radiation + MD use case.

### Tier A — High impact, moderate effort

| # | Item | File(s) | Problem | Suggested fix |
|---|------|---------|---------|---------------|
| A1 | ~~**Wolf cell-list path**~~ | `wolf.rs` | ~~O(N²) bottleneck~~ | **Done** — see §3; optional System NL reuse in §4.1 |
| A2 | ~~**Triclinic neighbor distances**~~ | `neighbor.rs:485-492` | ~~`distance2` used orthorhombic MIC~~ | **Done** — `distance2` now uses `system.cell().vector_image(&mut dr)` |
| A3 | ~~**Energy/force geometry consistency**~~ | `ewald.rs`, `compute.rs` | ~~`distance()` vs `nearest_image()` divergence~~ | **Done** — all Ewald real-space paths use `nearest_image`; `tests/ewald-triclinic-force-energy.rs` in CI |
| A4 | **GPU force-field parity** | `gumol-gpu/src/lib.rs`, `kernels.rs` | GPU skips 1–4 exclusions and force capping | Post-process exclusions on CPU or add exclusion table to GPU kernel; wrap `GpuForceProvider` in `ForceProviderWithCap` when capping enabled |

### Tier B — Accuracy for production MD

| # | Item | File(s) | Problem | Suggested fix |
|---|------|---------|---------|---------------|
| B1 | ~~**Ewald real-space via neighbor list**~~ | `ewald.rs` | ~~Real-space sum is O(N²) despite Rayon~~ | **Done** — `EWALD_CELL_LIST_THRESHOLD = 2000`; `tests/ewald-neighbor-agreement.rs` in CI |
| B2 | **PME / FFT electrostatics** | New module | Classical Ewald is O(N² + N·k³), not O(N log N) | Add optional PME via `rustfft` or `fftw`; gate behind feature flag |
| B3 | ~~**Configurable Wolf α**~~ | `wolf.rs` | ~~`α = π/r_c` fixed~~ | **Done** — `Wolf::with_alpha(cutoff, alpha)`; document trade-offs in user docs |
| B4 | **Berendsen compressibility** | `integrators.rs:240` | `WATER_COMPRESSIBILITY = 7372.0` hardcoded | Expose via `BerendsenBarostat::with_compressibility()` (partially exists — wire through input TOML) |
| B5 | **Adopt force-shifted LJ in input defaults** | `gumol-input`, examples | Plain cutoff LJ leaks energy in NVE | Switch SPCE/LJ examples to `PairInteraction::force_shifted` |

### Tier C — Radiation physics accuracy

| # | Item | File(s) | Problem | Suggested fix |
|---|------|---------|---------|---------------|
| C1 | **Stochastic angular straggling** | `track.rs:621+` | Highland angle applied deterministically | Add optional `rand` seed; sample θ from Gaussian per step |
| C2 | **Photon attenuation** | `track.rs` | Single interaction at half cell depth | Exponential attenuation: `P = 1 - exp(-μx)` |
| C3 | **Relativistic Bethe-Bloch** | `track.rs:549+` | Non-relativistic β only | Use full Bethe-Bloch or PSTAR tabulated stopping for MeV ions |
| C4 | **Michaelis-Menten spatial kinetics** | `radicals.rs:464+` | Homogeneous pseudo-first-order; `superoxide_count` ignored | Optional spatial diffusion or compartment model |
| C5 | **Cascade phase heuristics** | `cascade.rs:107+` | KE < 10 eV → thermal is arbitrary | Document sensitivity; expose thresholds in input TOML |

### Tier D — Infrastructure / tech debt

| # | Item | Notes |
|---|------|-------|
| D1 | `gumol-input` depends on broken `rustc-test = "0.3"` | `cargo test --workspace` fails; replace with standard `#[test]` or remove dev-dep |
| D2 | `EnergyCache` MC path | Still O(N²) `Array2` in [`gumol-core/src/sys/cache.rs`](../gumol-core/src/sys/cache.rs); consider NL for large MC systems |
| D3 | `prefer_fp32` in `GpuProfile` | Never read; either implement mixed precision or remove |

---

## 6. Architecture reference

### How electrostatics plug in

```
System::potential_energy()
  └─ EnergyEvaluator::coulomb()
       └─ GlobalPotential::energy()   // trait object on System

System::forces()
  └─ Forces::compute_into()  OR  GpuForceProvider
       └─ bonded (serial) + coulomb via GlobalPotential::forces() + globals
```

Wolf implements `GlobalPotential` + `CoulombicPotential` + `GlobalCache` (MC incremental energy).

### How neighbor lists plug in

```
simulations.rs propagate loop
  └─ system.update_neighbor_list()   // every step if enabled
       └─ NeighborList::update()    // rebuild every 10 steps OR skin exceeded

compute.rs pair forces
  └─ if system.neighbor_list() → O(N) adjacency
     else → O(N²) with Newton's 3rd law
```

**Wolf uses the same `NeighborList` type** for its cell-list path when N ≥ threshold; it does not yet reuse the per-step `System` neighbor list (see §4.1).

### Key types to know

```rust
// gumol-core/src/energy/global/mod.rs
trait GlobalPotential {
    fn energy(&self, configuration: &Configuration) -> f64;
    fn forces(&self, configuration: &Configuration, forces: &mut [Vector3D]);
    fn atomic_virial(&self, configuration: &Configuration) -> Matrix3;
    fn cutoff(&self) -> Option<f64>;
}

// gumol-core/src/sys/neighbor.rs
struct NeighborList { cutoff, skin, pairs, adjacency, ... }
impl NeighborList {
    pub fn pairs_slice(&self) -> &[(usize, usize)];
    pub fn neighbors_of(&self, i: usize) -> &[usize];
}
```

---

## 7. Suggested first sprint (1–2 weeks)

### Week 1 — Wolf efficiency ✅ (complete)
1. ~~Add `tests/wolf-neighbor-agreement.rs`~~ — in CI
2. ~~Implement cell-list branch in `Wolf::energy` and `Wolf::forces`~~
3. Benchmark at N = 500, 2000, 5000 (Dev 06)
4. Fix `energy()` to use `nearest_image` consistently (Tier A3)

### Week 2 — Accuracy foundations ✅ (complete)
1. ~~Fix triclinic `distance2` in `neighbor.rs` (Tier A2)~~ — `distance2` uses `cell.vector_image`
2. ~~Add `Wolf::with_alpha`~~ — done; document cutoff/α selection in user docs
3. ~~Tighten Wolf test tolerance with 12 Å cutoff~~ — Wolf agreement test runs at 1e-10
4. ~~**Ewald real-space neighbor list** (same pattern as Wolf)~~ — done (F2); PME/FFT is Tier B2 (future)

---

## 8. Testing & CI notes

```bash
# Compiles everything
cargo check --workspace

# Full workspace tests (gumol-input harness modernized by Dev 02)
cargo test --workspace --lib --tests

# NIST accuracy gates
cargo test --test nist-spce
cargo test --test nist-lj

# Benchmarks
cargo bench --bench argon
cargo bench --bench water

# GPU (requires CUDA + --features gpu)
cargo test --features gpu --test gpu-lj-agreement
```

The historical `rustc-test` CI blocker in `gumol-input` was resolved by Dev 02 (harness modernized, lib tests enabled, in CI).

---

## 9. References

- Wolf et al., J. Chem. Phys. **110**, 8254 (1999) — original Wolf summation
- Yeh and Berkowitz, J. Chem. Phys. **111**, 3155 (1999) — Ewald vs Wolf comparison
- NIST SPCE reference calculations — [`tests/nist-spce.rs`](../tests/nist-spce.rs)
- Internal prior analysis — optimization plan in `.cursor/plans/gumol_optimization_plan_951ca142.plan.md`

---

## 10. Contact / questions

When in doubt:
1. Compare against **Ewald** on small systems (≤ 300 atoms) as the accuracy reference.
2. Compare **O(N²) vs cell-list** Wolf paths before merging any Wolf optimization.
3. Check `git log --oneline -5` on `main` for the latest merged work before starting.
