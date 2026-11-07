# Technical handoff — next developer shift

> For the current SOD3/CXCR4 study work, use the
> [06 Nov 2026 handoff](HANDOFF_2026-11-06.md). The general engineering
> priorities below are historical and should be checked against current code.

**Audience:** Senior Rust developer (strong systems + numerics; CUDA experience a plus).  
**Date:** 2026-07-04  
**Branch:** `main` @ v0.2.0 complete — CI green, docs consolidated.

This document assigns the **hardest, highest-leverage engineering** on the project. Do not spend shift time on docs polish, example TOML, or TOML schema wiring unless it unblocks core physics.

---

## 1. Read first (≈30 minutes)

```bash
git clone https://github.com/SampleBias/gumol-rs.git && cd gumol-rs
cargo build --release
cargo test --workspace --lib --tests --release   # must pass before you push
```

| Doc | Why |
|-----|-----|
| [GUIDE.md](../../docs/GUIDE.md#contributor-guide) | Crate map, build/test |
| [doc/VALIDATION.md](../../doc/VALIDATION.md) | What CI actually regression-tests |
| [ROADMAP.md](ROADMAP.md) | Full backlog (this handoff picks the technical slice) |
| [tasks/PRD.md](../tasks/PRD.md) | v0.2.0 acceptance record |

**Source of truth:** code + tests beat markdown. If a doc disagrees with `main`, trust CI.

---

## 2. Architecture (what you are extending)

```
CLI (src/main.rs)
  └─ gumol-input  →  TOML → Config
  └─ gumol-sim    →  MD / MC / Cascade propagators, radiation/
  └─ gumol-core   →  System, forces, neighbor lists, Ewald/Wolf
  └─ gumol-gpu    →  CUDA pair forces only (optional --features gpu)
```

**Hot paths you will touch:**

| Path | File | Complexity |
|------|------|------------|
| Pair + NL forces | `gumol-core/src/sys/compute.rs` | Rayon, `pairs_slice()`, Newton's 3rd law — **done** |
| Ewald real-space | `gumol-core/src/energy/global/ewald.rs` | Cell-list at N≥2000 charged — **done** |
| Ewald reciprocal | `ewald.rs` (`compute_ewald_factors_*`) | O(k³) k-space; orthorhombic uses triclinic builder |
| Wolf electrostatics | `gumol-core/src/energy/global/wolf.rs` | Cell-list threshold 2000 |
| GPU pair forces | `gumol-gpu/src/kernels.rs`, `lib.rs` | NVRTC CUDA, persistent buffers |
| MC energy cache | `gumol-core/src/sys/cache.rs` | O(N²) `Array2` pair cache |

**Do not redo (merged + CI-guarded):**

- NL force loop with `pairs_slice()` + Newton's 3rd law
- Ewald/Wolf real-space neighbor-list paths + agreement tests
- Triclinic `NeighborList::distance2` via `cell.vector_image`
- Cascade / force capping / `[gpu] profile` from TOML

---

## 3. Your assignment — technical work only

Ordered by **skill required × impact**. Pick **one primary** per shift; finish with tests before starting the next.

### Priority 1 — PME / FFT electrostatics (flagship)

**Problem:** Classical Ewald reciprocal space is O(N·k³). Real-space is already optimized with neighbor lists; **reciprocal space is the remaining electrostatics scaling wall** for large charged systems (water, ionic crystals, biomolecules with Wolf/Ewald).

**Goal:** Optional `pme` feature adding O(N log N) charge spreading + FFT + influence function (or equivalent particle–mesh pipeline).

**Suggested approach:**

1. New module `gumol-core/src/energy/global/pme.rs` (or `fft/` submodule) behind `feature = "pme"`.
2. Implement charge assignment (B-spline or simple nearest-grid), 3D FFT (evaluate `rustfft` first; `fftw` bindings if performance insufficient).
3. Trait integration: implement `GlobalPotential` alongside `Ewald` / `Wolf`; wire through existing `System::coulomb_potential()`.
4. **Validation ladder:**
   - Small box (≤300 atoms): PME energy/forces vs existing `Ewald` within 1e-4 (tune grid spacing).
   - `tests/nist-spce.rs` must not regress.
   - New `tests/pme-ewald-agreement.rs` mirroring `tests/ewald-neighbor-agreement.rs`.
5. Document grid spacing / interpolation order trade-offs in module rustdoc.

**Files:** new `pme.rs`, `gumol-core/Cargo.toml` (feature + dep), `gumol-core/src/energy/global/mod.rs`, possibly `gumol-input` later (out of scope for first PR).

**Non-goals for v1:** GPU PME, anisotropic PME, polarizable models.

---

### Priority 2 — GPU pair-force kernel: intramolecular exclusions in-device

**Problem:** `GpuForceProvider` runs raw pair kernels, then **`correct_intramolecular_exclusions`** on the host (`gumol-gpu/src/lib.rs:529+`) — an O(N_mol²) CPU pass per step over intramolecular index pairs. Correct but wasteful for large flexible molecules / cascades using the generalized kernel.

**Goal:** Move 1–2 / 1–3 / 1–4 exclusion + scaling into the CUDA kernel (or a compact exclusion list uploaded once per topology).

**Suggested approach:**

1. At system setup, build a device-side exclusion table: `(i, j, scaling, excluded_flag)` for bonded-topology pairs within cutoff — mirror `PairRestriction::information(bond_path)`.
2. Extend `lj_forces_neighbor` / generalized kernel to skip or scale pairs found in the table (hash or sorted key lookup per thread block).
3. Keep host `correct_intramolecular_exclusions` as fallback behind a flag until parity proven.
4. Extend `tests/gpu-lj-agreement.rs` with a **water or propane** system (bonds + 1–4 scaled pairs) — today the test is homogeneous Ar only.

**Files:** `gumol-gpu/src/kernels.rs`, `memory.rs`, `lib.rs`, `dispatcher.rs`, `tests/gpu-lj-agreement.rs`.

**Note:** Host force capping after GPU merge is **intentional** (`apply_force_capping` in `lib.rs:518`). Do not duplicate capping in CUDA unless profiling shows host capping is the bottleneck.

---

### Priority 3 — Ewald orthorhombic reciprocal-space fast path

**Problem:** `compute_ewald_factors` routes orthorhombic cells through `compute_ewald_factors_triclinic` (`ewald.rs:131–139`). Correct, extra reciprocal-lattice work on every k-space rebuild.

**Goal:** Dedicated orthorhombic k-vector builder (integer `(nx,ny,nz)` loops, no full `cell.matrix()` multiply chain).

**Suggested approach:**

1. Add `compute_ewald_factors_orthorhombic` using `cell.a()`, `cell.b()`, `cell.c()` directly.
2. Unit test: orthorhombic vs triclinic factor lists identical for a diagonal cell matrix.
3. Benchmark: `cargo bench --bench water` — k-space setup should drop measurably on the 100-molecule water box.

**Files:** `gumol-core/src/energy/global/ewald.rs` only.

---

### Priority 4 — Reuse `System` neighbor list in Wolf/Ewald real-space

**Problem:** Wolf and Ewald build a **temporary** `NeighborList` each call when N_charged ≥ 2000 (`ewald.rs:470–473`). The MD loop already maintains a system NL at pair-potential cutoff — often **different** from Coulomb cutoff.

**Goal:** When `system.neighbor_list()` exists **and** `nl.cutoff() >= coulomb_rc`, reuse `pairs_slice()` instead of rebuilding.

**Suggested approach:**

1. Add `System::coulomb_cutoff() -> Option<f64>` from active `GlobalPotential`.
2. In `Wolf::forces` / `Ewald::real_space_forces`, branch: reuse vs rebuild.
3. **Critical invariant:** never reuse if NL cutoff < electrostatic cutoff (silent force truncation). Add debug_assert + test.

**Files:** `gumol-core/src/sys/system.rs`, `wolf.rs`, `ewald.rs`, new agreement test with pre-built system NL.

---

### Priority 5 — MC `EnergyCache` neighbor-list path

**Problem:** `EnergyCache` stores full `Array2<f64>` pair energies (`cache.rs:23–25`) — O(N²) memory and update cost. MC on large systems will not scale.

**Goal:** Optional NL-backed pair cache: store per-pair energies only for `neighbor_list.pairs_slice()` (or incremental delta on `move_molecule`).

**Files:** `gumol-core/src/sys/cache.rs`, `gumol-core/src/energy/global/wolf.rs` (`move_molecule_cost` is also O(N²) — same sprint if time).

**Hard part:** cache invalidation on NL rebuild; keep MC correctness tests green.

---

### Priority 6 — GPU mixed precision (`prefer_fp32`)

**Problem:** `GpuProfile::prefer_fp32` is reserved; all kernels are FP64 (`gumol-gpu/README.md`).

**Goal:** FP32 force accumulation path with FP64 parameter table (or selective FP64 reduction), gated by profile; measure vs CPU in `benches/gpu_lj.rs`.

**Only pursue after** Priority 2 exclusions — numerical parity is harder than performance.

---

## 4. Explicitly not your job (unless blocked)

| Task | Owner / reason |
|------|----------------|
| TOML for Berendsen compressibility | Input plumbing, not core numerics |
| Force-shifted LJ in example TOMLs | Defaults hygiene |
| Radiation straggling / photon attenuation | Physics modeling, not Rust craft |
| Nosé–Hoover thermostat | Medium sim work; lower leverage than PME |
| Docs / README edits | Already consolidated |
| Benchmark CI job | Noisy on GitHub runners |

---

## 5. Testing gates (non-negotiable)

Every PR must pass:

```bash
cargo test -p gumol-core --lib
cargo test -p gumol-gpu --lib
cargo test -p gumol-sim --lib
cargo test -p gumol-input
cargo test -p gumol --tests --release
cargo clippy --workspace --lib --bins
```

**Add tests for your change:**

| Area | Existing pattern |
|------|------------------|
| Ewald NL | `tests/ewald-neighbor-agreement.rs` |
| Triclinic geometry | `tests/ewald-triclinic-force-energy.rs` |
| LJ NL forces | `tests/neighbor-consistency.rs` |
| GPU vs CPU | `tests/gpu-lj-agreement.rs` (`--features gpu`) |
| NIST | `tests/nist-spce.rs`, `tests/nist-lj.rs` |

Agreement tolerances: **1e-10** for force/energy parity tests on identical paths; document if physics requires looser (Wolf vs brute Coulomb).

Benchmarks (manual, not CI):

```bash
cargo bench --bench scaling
cargo bench --bench water
cargo bench --features gpu --bench gpu_lj
```

Update [GUIDE.md](../../docs/GUIDE.md#performance-benchmarks) if you move scaling numbers >10% on documented hardware.

---

## 6. Recommended first shift plan

**If strong in numerical methods / FFT:** start **Priority 1 (PME)** — design `pme.rs` API and a 27-molecule water agreement test against `Ewald` before touching `gumol-input`.

**If strong in CUDA / GPU systems:** start **Priority 2** — exclusion table + extend `gpu-lj-agreement` to a bonded molecule; profile host correction cost first (`criterion` or `std::time` around `correct_intramolecular_exclusions`).

**If unsure:** run `cargo bench --bench scaling` and `cargo test --features gpu --test gpu-lj-agreement --release` to see what's slow / skipped on your machine, then pick 1 or 2.

---

## 7. Contacts & decisions

- Large API changes (new electrostatics trait, GPU kernel ABI): open a GitHub issue **before** a big PR.
- Radiation physics parameters: consult `gumol-sim/src/radiation/TOML_FIELDS.md` — do not change presets without validation notes.
- When electrostatics paths disagree, **Ewald on ≤300 atoms is the accuracy reference**, not Wolf.

---

## 8. Quick reference — key symbols

```rust
// Neighbor list pair iteration (CPU forces — do not regress)
neighbor_list.pairs_slice().par_iter()  // compute.rs

// Ewald NL threshold
const EWALD_CELL_LIST_THRESHOLD: usize = 2000;  // ewald.rs

// GPU host exclusion fix (your optimization target)
fn correct_intramolecular_exclusions(system: &System, forces: &mut [Vector3D])  // gumol-gpu/lib.rs

// MC O(N²) cache (your scaling target)
pub struct EnergyCache { pairs_cache: Array2<f64>, ... }  // cache.rs
```

Good luck — the codebase is in good shape; the next wins are **reciprocal-space electrostatics** and **GPU kernel completeness**, not more glue code.
