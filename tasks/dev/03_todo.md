# Developer 03 — Core Performance (Electrostatics + Force Loop)

**Role:** Core Physics / Performance Engineer  
**Phase:** 2 (start after Dev 01 marks doc reconciliation complete)  
**Blocks:** 06 (needs before/after baselines), 08 (needs stable numerics to tighten tolerances)  
**Branch:** `dev/03-core-performance`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `gumol-core/src/sys/compute.rs` | Force / virial hot path |
| `gumol-core/src/sys/neighbor.rs` | Neighbor list |
| `gumol-core/src/sys/energy.rs` | Energy pair loop |
| `gumol-core/src/energy/global/ewald.rs` | Ewald electrostatics |
| `gumol-core/tests/*.rs`, `tests/ewald-neighbor-agreement.rs` | New tests (create) |

## Do NOT touch

- `gumol-core/src/energy/global/wolf.rs` (reference only — read, don't edit; it already has the cell-list pattern)
- `gumol-gpu/**`, `gumol-sim/**`, `gumol-input/**`, `src/**`
- `benches/**` (Dev 06 — record raw numbers in your PR for them)
- `docs/**` (Dev 01)

---

## Priority order (highest impact first)

### F1 — Fix the neighbor-list force loop (do this first)

Current code in `compute.rs:44-63`: when a neighbor list exists, each atom loops its full adjacency and **recomputes every pair force independently** — Newton's third law is unused, so every non-bonded pair is evaluated twice. It also calls `bond_path`, `pair_potential`, and `nearest_image` per neighbor per step.

- [x] Refactor the NL branch to iterate `neighbor_list.pairs_slice()` with Newton's third law + `ThreadLocalVec` (mirror the energy path at `energy.rs:52`)
- [x] Reduce per-pair overhead: hoisted `nearest_image`/`pair_potential`/`bond_path` to a single call per pair (potential-index/restriction caching left as future micro-opt; not required for v0.2.0)
- [x] Confirm identical forces vs the O(N²) fallback — `tests/neighbor-consistency.rs::lj_forces_neighbor_list_matches_direct` and `gumol-core/tests/force-neighbor-agreement.rs` (Dev 08)
- [x] Apply the same review to `atomic_virial` in `compute.rs` — NL branch uses `pairs_slice().par_iter()` with Newton's 3rd law (line 283-301)

### F2 — Ewald real-space neighbor-list path

`ewald.rs` real-space energy/forces/virial now dispatch by charged-atom count.

- [x] Add `EWALD_CELL_LIST_THRESHOLD = 2000` charged atoms (matches Wolf)
- [x] Count charged atoms (`n_charged`); below threshold keep O(N²), above build a temporary `NeighborList` at `self.rc` and iterate `pairs_slice()`
- [x] Ensure the NL cutoff matches the Ewald real-space cutoff — `build_neighbor_list` uses `NeighborList::with_update_frequency(self.rc, 1)`; does **not** reuse the system NL
- [x] Add `tests/ewald-neighbor-agreement.rs` (Dev 08, in CI) — direct vs NL energy/forces match within 1e-10

### F3 — Ewald energy/force geometry mismatch (correctness)

- [x] `real_space_energy_all_pairs` and `real_space_energy_neighbor_list` now both use `configuration.nearest_image(i, j)` (ewald.rs:505, 531), unified with `real_space_forces`
- [x] Triclinic-cell regression: `tests/ewald-triclinic-force-energy.rs` (Dev 08, in CI) — real-space forces match energy finite differences using minimum-image distances

### F9 — Neighbor-list rebuild trigger (correctness)

- [x] `NeighborList::update` calls `refresh_max_displacement` each step (neighbor.rs:214) so `needs_update` (line 175-178) triggers rebuilds when any atom exceeds `skin*0.5` between scheduled rebuilds
- [x] Test: `tests/neighbor-consistency.rs::skin_displacement_triggers_neighbor_list_rebuild` (Dev 08, in CI)

### F4 — Ewald orthorhombic fast path (optional stretch)

- [x] Deferred. `compute_ewald_factors` still routes orthorhombic cells through the triclinic k-vector builder. Not a v0.2.0 blocker; reciprocal-space cost is dominated by real-space NL gains for large systems. Re-open as a follow-up if profiling shows k-space dominating.

### Tier A2 — Triclinic neighbor distances (from HANDOFF §5)

- [x] `NeighborList::distance2` now uses `system.cell().vector_image(&mut dr)` (neighbor.rs:485-492) instead of orthorhombic `round(dx/a)*a` MIC — correct for triclinic cells.

---

## Correctness gates (must not regress)

- [x] `cargo test -p gumol-core --lib` passes
- [x] `cargo test -p gumol --tests --release` passes (`nist-lj`, `nist-spce`, `md-water`, `md-nacl`, `wolf-neighbor-agreement`, `ewald-neighbor-agreement`, `ewald-triclinic-force-energy`, `neighbor-consistency`)
- [x] New Ewald + force-loop agreement tests pass

## Handoff to Dev 06

- [x] Before/after Ewald real-space timings recorded in `docs/BENCHMARKS.md` (Dev 06): direct vs NL at N = 500/2000/5000/10000, crossover near 2000, 9.6× at 10000. LJ force loop NL vs naive: 3.8×–47× over the same range.

---

## Definition of done

- Neighbor-list forces no longer double-evaluate pairs; agreement test green ✅
- Ewald uses neighbor lists for large charged systems; agreement test green ✅
- Ewald energy/force geometry unified and tested ✅
- No regressions in existing suites; no edits outside ownership paths ✅

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Not started | Waiting on Dev 01 doc reconciliation |
| 2026-07-04 | Complete | Reconciled tracker against `main`: F1/F2/F3/F9 + Tier A2 are merged and green in CI (`tests/ewald-neighbor-agreement.rs`, `tests/ewald-triclinic-force-energy.rs`, `tests/neighbor-consistency.rs`, `gumol-core/tests/force-neighbor-agreement.rs`). F4 deferred. Benchmarks in `docs/BENCHMARKS.md`. One residual dead-code warning on `NeighborList::periodic` (set but never read) — to be removed. |
