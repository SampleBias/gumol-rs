# Handoff: Wolf Summation Optimization & Accuracy Roadmap

**Audience:** Next developer continuing performance and accuracy work on Gumol.  
**Last updated:** 2026-06-10  
**Baseline commit:** `ad0825a` — *Optimize accuracy and efficiency across core, sim, and GPU*

---

## 1. Project context

Gumol is a Rust molecular dynamics / radiation simulation engine (forked from Lumol). The workspace is split into:

| Crate | Role |
|-------|------|
| `gumol-core` | Potentials, forces, neighbor lists, electrostatics |
| `gumol-sim` | MD/MC integrators, radiation cascade, thermostats |
| `gumol-gpu` | CUDA pair-force kernels (optional `gpu` feature) |
| `gumol-input` | TOML input parsing |

Electrostatics are provided by **Ewald** (accurate, expensive) or **Wolf** (fast, approximate). Non-bonded van der Waals use **cell-linked neighbor lists** when enabled. **Wolf does not use neighbor lists today** — that is the main efficiency gap this handoff targets.

---

## 2. What was already done (do not redo)

Recent work on `main` (`ad0825a`) landed the following. Build on it; don't regress.

### Efficiency (already merged)
- **Pair forces:** eliminated double-`sqrt` (`f(r) * d / r` pattern) in [`gumol-core/src/sys/compute.rs`](../gumol-core/src/sys/compute.rs)
- **Force buffer reuse:** `Forces::compute_into` + `System::forces_into` in [`gumol-core/src/sys/system.rs`](../gumol-core/src/sys/system.rs); integrators use `self.forces` buffers
- **Neighbor list:** auto-enabled for MD when N ≥ 500 in [`gumol-sim/src/simulations.rs`](../gumol-sim/src/simulations.rs); parallel cell-pair build in [`gumol-core/src/sys/neighbor.rs`](../gumol-core/src/sys/neighbor.rs)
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
- Splitting parameter fixed: `α = π / r_c` (line 70)
- Self-energy correction per atom (lines 99–103)
- Supports `PairRestriction` (1–4 exclusions, scaling) via `CoulombicPotential::set_restriction`

### Hot paths (all O(N²) today)

| Method | Lines | Parallelism | Notes |
|--------|-------|-------------|-------|
| `energy` | 180–210 | Rayon per-atom | Uses `configuration.distance(i,j)` |
| `forces` | 212–252 | Rayon + `ThreadLocalVec` | Uses `nearest_image` + `force_pair * rij` (good) |
| `atomic_virial` | 254–286 | Rayon per-atom | Same force pattern as `forces` |
| `molecular_virial` | 288–327 | `par_bridge` over molecules | O(N²) inner over atom pairs |
| `move_molecule_cost` (MC) | 122–168 | **Serial** | Double loop over molecules |

### Known accuracy limitations

1. **Large cutoff required.** Doc example uses 12 Å; unit tests use 8 Å with relaxed tolerances (~1e-2 vs brute Coulomb for NaCl, test at line 365).
2. **No reciprocal space.** Wolf is a real-space truncation; long-range error scales with `r_c` and `α`. Not suitable for highly charged / heterogeneous systems without very large cutoffs.
3. **Energy vs force geometry mismatch.** `energy()` calls `configuration.distance(i,j)` while `forces()` uses `configuration.nearest_image(i,j)`. For triclinic cells these can disagree — verify before optimizing.
4. **`α` not user-configurable.** Only `Wolf::new(cutoff)` exists; no `with_alpha()` for tuning accuracy vs cost.

### Why Wolf was not optimized in `ad0825a`

A rebase conflict with `origin/main` left `wolf.rs` unchanged (remote version kept). The optimization plan included a `WOLF_CELL_LIST_THRESHOLD` stub that was never wired up. **All Wolf work remains for the next developer.**

---

## 4. Wolf optimization plan (efficiency)

### Goal
Reduce Wolf real-space sum from **O(N²)** to **O(N)** for large systems (N ≳ 2000 charged atoms), reusing the existing `NeighborList` infrastructure.

### Recommended approach

```mermaid
flowchart TD
    WolfCompute[Wolf energy/forces/virial] --> SizeCheck{N charged pairs above threshold?}
    SizeCheck -->|No| AllPairs[Existing O N² loop]
    SizeCheck -->|Yes| BuildNL[Build or reuse NeighborList at Wolf cutoff]
    BuildNL --> CellLoop[Iterate adjacency / pairs_slice]
    CellLoop --> WolfKernel[energy_pair / force_pair per pair]
```

### Step-by-step tasks

#### 4.1 Add a cell-list path to Wolf (highest impact)

1. **Add threshold constant** (suggested: 2000 charged atoms — below this, O(N²) wins because cell-list build cost dominates):
   ```rust
   const WOLF_CELL_LIST_THRESHOLD: usize = 2000;
   ```

2. **Add helper** `fn n_charged(configuration: &Configuration) -> usize` — count atoms with `|q| > 0`.

3. **Branch in `energy`, `forces`, `atomic_virial`:**
   - If `n_charged < WOLF_CELL_LIST_THRESHOLD` → keep current O(N²) path.
   - Else → build a **temporary** `NeighborList::new(self.cutoff)` from `Configuration`, call `update`, iterate `pairs_slice()` or `neighbors_of(i)`.

4. **Reuse `NeighborListSource for Configuration`** (already in `neighbor.rs` ~line 632) so Wolf can build lists without a full `System`.

5. **For `forces`:** prefer per-atom adjacency (`neighbors_of(i)`) + `ThreadLocalVec` or direct write to `forces[i]` (no pair duplication). Wolf pairs are symmetric; apply Newton's 3rd law as the O(N²) path does today.

6. **Wire Wolf cutoff into neighbor list:** `NeighborList::new(self.cutoff)` must match Wolf's `r_c`. Confirm `needs_update` / skin logic is acceptable for electrostatics (Coulomb pairs may need rebuild every step for high-T cascades).

#### 4.2 Integrate with `System` neighbor list (medium effort)

When `system.neighbor_list()` exists **and** its cutoff ≥ Wolf cutoff:
- Reuse the existing list instead of rebuilding.
- Caveat: the system's NL cutoff is driven by **pair potentials** (`maximum_cutoff()`), which may differ from Wolf's cutoff. If Wolf cutoff > pair cutoff, the NL will miss long-range Coulomb pairs — **do not reuse** without verifying cutoffs match.

Suggested API addition on `System`:
```rust
pub fn coulomb_cutoff(&self) -> Option<f64> {
    self.coulomb_potential.as_ref().and_then(|p| p.cutoff())
}
```

#### 4.3 Optimize MC `move_molecule_cost` (lower priority)

Currently serial O(N·M). For MC with Wolf:
- Precompute per-molecule neighbor lists, or
- Restrict delta to pairs involving moved molecule atoms only via cell list centered on the moved COM.

#### 4.4 Micro-optimizations (quick wins)

- In `energy()`, use `nearest_image` + `norm()` consistently with `forces()`.
- Skip `sqrt` in virial where possible: `force_pair(qi*qj, r) * rij` already avoids `normalized()`.
- Consider caching `qi * qj` products per type pair for homogeneous electrolytes.

### Validation for Wolf changes

| Test | Location | Purpose |
|------|----------|---------|
| Existing Wolf unit tests | `wolf.rs` `mod tests` | Regression: energy, forces, virial, MC cache |
| NaCl brute-force comparison | `wolf.rs:365` | Accuracy gate (~1e-2 today; tighten as cutoff increases) |
| NIST SPCE (Ewald reference) | [`tests/nist-spce.rs`](../tests/nist-spce.rs) | Do **not** use for Wolf — Ewald is the reference for water |
| New: Wolf NL vs O(N²) agreement | **Add** `tests/wolf-neighbor-agreement.rs` | Same configuration, both paths, assert energy/forces match within 1e-10 |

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
| A1 | **Wolf cell-list path** | `wolf.rs`, `neighbor.rs` | O(N²) electrostatics bottleneck | See §4 above |
| A2 | **Triclinic neighbor distances** | `neighbor.rs:487–516` | `distance2` uses orthorhombic MIC (`dx -= round(dx/a)*a`); forces use `vector_image` | Replace with `cell.vector_image(&mut dr)` from [`gumol-core/src/sys/config/cells.rs`](../gumol-core/src/sys/config/cells.rs) |
| A3 | **Energy/force geometry consistency** | `wolf.rs`, `compute.rs` | `distance()` vs `nearest_image()` divergence in triclinic boxes | Audit all electrostatic paths; standardize on `nearest_image` |
| A4 | **GPU force-field parity** | `gumol-gpu/src/lib.rs`, `kernels.rs` | GPU skips 1–4 exclusions and force capping | Post-process exclusions on CPU or add exclusion table to GPU kernel; wrap `GpuForceProvider` in `ForceProviderWithCap` when capping enabled |

### Tier B — Accuracy for production MD

| # | Item | File(s) | Problem | Suggested fix |
|---|------|---------|---------|---------------|
| B1 | **Ewald real-space via neighbor list** | `ewald.rs:435+` | Real-space sum is O(N²) despite Rayon | Same cell-list pattern as Wolf; reciprocal space unchanged |
| B2 | **PME / FFT electrostatics** | New module | Classical Ewald is O(N² + N·k³), not O(N log N) | Add optional PME via `rustfft` or `fftw`; gate behind feature flag |
| B3 | **Configurable Wolf α** | `wolf.rs` | `α = π/r_c` fixed | Add `Wolf::with_alpha(cutoff, alpha)` + document trade-offs |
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

**Wolf is not in this pipeline today.**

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

### Week 1 — Wolf efficiency
1. Add `tests/wolf-neighbor-agreement.rs` (O(N²) vs cell-list, small N where both are exact)
2. Implement cell-list branch in `Wolf::energy` and `Wolf::forces`
3. Benchmark at N = 500, 2000, 5000 (charged LJ fluid or NaCl melt)
4. Fix `energy()` to use `nearest_image` consistently

### Week 2 — Accuracy foundations
1. Fix triclinic `distance2` in `neighbor.rs` (unblocks correct NL for all potentials)
2. Add `Wolf::with_alpha` and document cutoff/α selection
3. Tighten Wolf test tolerance with 12 Å cutoff
4. File issue / PR for Ewald real-space NL (same pattern as Wolf)

---

## 8. Testing & CI notes

```bash
# Compiles everything
cargo check --workspace

# Tests (exclude broken gumol-input crate until rustc-test is removed)
cargo test --workspace --exclude gumol-input --lib --tests

# NIST accuracy gates
cargo test --test nist-spce
cargo test --test nist-lj

# Benchmarks
cargo bench --bench argon
cargo bench --bench water

# GPU (requires CUDA + --features gpu)
cargo test --features gpu --test gpu-lj-agreement
```

**Known CI blocker:** `gumol-input` dev-dependency `rustc-test = "0.3"` fails to compile on modern Rust (missing `RustcEncodable` macros). This predates `ad0825a` and is unrelated to Wolf work.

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
