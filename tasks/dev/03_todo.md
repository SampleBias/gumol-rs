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

- [ ] Refactor the NL branch to iterate `neighbor_list.pairs_slice()` with Newton's third law + `ThreadLocalVec` (mirror the energy path at `energy.rs:52`), OR keep per-atom parallelism but eliminate the double evaluation
- [ ] Reduce per-pair overhead: cache `(pair potential index, RestrictionInfo)` in the neighbor list at build time, or hoist repeated lookups
- [ ] Confirm identical forces vs the O(N²) fallback (add agreement test — coordinate with Dev 08)
- [ ] Apply the same review to `atomic_virial` / `molecular_virial` in `compute.rs`

### F2 — Ewald real-space neighbor-list path

`ewald.rs:448-548` (`real_space_energy`, `real_space_forces`, `real_space_atomic_virial`) are O(N²).

- [ ] Add `EWALD_CELL_LIST_THRESHOLD` (suggest 2000 charged atoms — match Wolf)
- [ ] Count charged atoms; below threshold keep O(N²), above build a temporary `NeighborList` at `parameters.rc` and iterate pairs
- [ ] Ensure the NL cutoff matches the Ewald real-space cutoff (do not reuse the system NL if its cutoff differs)
- [ ] Add `tests/ewald-neighbor-agreement.rs` mirroring `tests/wolf-neighbor-agreement.rs`

### F3 — Ewald energy/force geometry mismatch (correctness)

- [ ] `real_space_energy` uses `configuration.distance(i, j)` (line 468); `real_space_forces` uses `nearest_image(i, j)` (line 506). Verify these agree for triclinic cells; unify to one convention
- [ ] Add a triclinic-cell unit test comparing energy-implied vs force-implied distances

### F9 — Neighbor-list rebuild trigger (correctness)

- [ ] Verify `max_displacement` is updated each step so `needs_update` (`neighbor.rs:175-178`) triggers rebuilds when fast atoms exceed `skin*0.5`; fix tracking if cascades can skip it
- [ ] Add a test: an atom displaced > skin between rebuilds forces a rebuild

### F4 — Ewald orthorhombic fast path (optional stretch)

- [ ] Evaluate `ewald.rs:128` TODO; implement direct orthorhombic k-vector build or document why deferred (link an issue)

---

## Correctness gates (must not regress)

- [ ] `cargo test -p gumol-core --lib` passes
- [ ] `cargo test -p gumol --tests --release` passes (`nist-lj`, `nist-spce`, `md-water`, `md-nacl`, `wolf-neighbor-agreement`)
- [ ] New Ewald + force-loop agreement tests pass

## Handoff to Dev 06

- [ ] In your PR description, record before/after timings (force loop and Ewald) and the system sizes where the NL crossover helps

---

## Definition of done

- Neighbor-list forces no longer double-evaluate pairs; agreement test green
- Ewald uses neighbor lists for large charged systems; agreement test green
- Ewald energy/force geometry unified and tested
- No regressions in existing suites; no edits outside ownership paths

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Not started | Waiting on Dev 01 doc reconciliation |
