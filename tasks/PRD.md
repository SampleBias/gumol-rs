# Gumol-rs Product Requirements Document (PRD)

**Version:** 1.0  
**Date:** 2026-07-02  
**PM:** Project Manager (AI)  
**Repository:** [SampleBias/gumol-rs](https://github.com/SampleBias/gumol-rs)  
**Status:** v0.2.0 acceptance criteria met — 2026-07-04 (see §9)

---

## 1. Executive summary

Gumol is a radiation-environment molecular dynamics engine forked from Lumol. The **core MD stack is largely complete** (neighbor lists, GPU pair forces, force capping, Wolf electrostatics with cell-list path). The product gap is **integration, validation, and user-facing workflows**: cascade simulations are library-only, input tests are broken, benchmarks are undocumented, Ewald remains O(N²), and end-to-end radiation + biomolecule examples are missing.

This PRD defines what remains to be built, assigns work to numbered developer agents (**01–09**), and enforces **non-overlapping file ownership** so agents can build independently without merge conflicts.

---

## 2. Problem statement

Researchers want to load a PDB structure, configure radiation parameters in TOML, run MD or cascade simulations, and export trajectories with radiation metadata. Today they must use the Rust API for cascades, rely on stale planning docs, and cannot trust CI to cover input parsing or cascade workflows.

---

## 3. Goals (v0.2.0 target)

| # | Goal | Success metric |
|---|------|----------------|
| G1 | Accurate, documented validation split | `doc/VALIDATION.md` + CI reflect reality; no stale task docs |
| G2 | Input layer in CI | `gumol-input` tests pass on stable Rust |
| G3 | Electrostatics scaling | Ewald real-space uses neighbor lists for large systems |
| G4 | GPU polish | `prefer_fp32` wired or removed; GPU docs accurate |
| G5 | Radiation physics tier-up | Track/cascade/radical models documented + unit-tested improvements |
| G6 | Performance transparency | Criterion benchmarks documented with baseline numbers |
| G7 | Cascade from TOML/CLI | `[cascade]` block runs without Rust API |
| G8 | Integration test coverage | Cascade smoke test + tighter physics tolerances where feasible |
| G9 | User workflows | At least one end-to-end PDB → cascade/MD → PDB example |

---

## 4. Non-goals (v0.2.0)

- PME / FFT electrostatics (Tier B2 — future)
- GPU electrostatics (explicitly excluded today)
- Certified mission dosimetry
- Multi-node MPI parallelism
- Nosé–Hoover thermostat (unless scoped separately)

---

## 5. Current state assessment

### Complete ✅

- Workspace crates: `gumol-core`, `gumol-sim`, `gumol-input`, `gumol-gpu`
- Cell-linked neighbor lists (forces, energy, virial)
- Wolf summation with cell-list path + `with_alpha()` + agreement tests
- Force capping (System API + ForceCap component + GPU host wrapper)
- `--gpu` CLI flag
- Radiation library modules (cascade, track, environment, radicals, damage, report)
- PDB output module (`gumol-sim/src/output/pdb.rs`)
- CI: fmt, clippy, core/sim/gpu lib tests, integration physics tests

### Incomplete ❌

| Gap | Impact | Owner |
|-----|--------|-------|
| Stale docs vs code | Wrong priorities for devs | **01** |
| `gumol-input` legacy test harness | No input CI | **02** |
| Ewald O(N²) real-space | Poor scaling for charged systems | **03** |
| GPU `prefer_fp32` unused | Confusing API | **04** |
| Radiation models exploratory only | No validated workflows | **05** |
| Benchmarks not in CI/docs | Roadmap item open | **06** |
| No cascade TOML/CLI | Cannot run cascades from CLI | **07** |
| Weak integration tests | Cascade untested E2E | **08** |
| No biomolecule + radiation examples | README roadmap open | **09** |

---

## 5a. Efficiency & architecture findings (code-verified)

These come from reading the actual hot paths, not the planning docs. They are the substance of "make the engine efficient." Each is assigned to an owner below.

### F1 — Neighbor-list force loop does 2× the pair-force work (high impact)
`Forces::compute_into` (`gumol-core/src/sys/compute.rs:44-63`) uses the per-atom adjacency path when a neighbor list exists. Each atom independently loops its neighbors and recomputes every pair force — **Newton's third law is not exploited** (the O(N²) fallback at lines 64-87 does use it). Every non-bonded pair force is therefore evaluated twice. Additionally, inside the inner loop it calls `system.bond_path(i, j)`, `system.pair_potential(i, j)` (two kind lookups + map lookup), and `system.nearest_image(i, j)` per neighbor, per step.

**Opportunity:** iterate `pairs_slice()` with Newton's third law (like `energy.rs:52`) using `ThreadLocalVec`, or cache per-pair `(potential index, restriction info)` in the neighbor list at build time so the per-step loop skips repeated lookups. Expected ~2× speedup on non-bonded-dominated systems. **Owner: 03.**

### F2 — Ewald real-space sum is O(N²) (high impact)
`real_space_energy/forces/atomic_virial` (`ewald.rs:448-548`) loop all `j` for each `i` with no neighbor list. This dominates large charged systems. Wolf already has a cell-list threshold pattern to mirror. **Owner: 03.**

### F3 — Ewald energy vs force geometry mismatch (correctness)
`real_space_energy` uses `configuration.distance(i, j)` (line 468) while `real_space_forces` uses `configuration.nearest_image(i, j)` (line 506). For triclinic cells these can disagree — the same latent bug flagged for Wolf in the handoff. Verify/fix before optimizing. **Owner: 03, test by 08.**

### F4 — Ewald orthorhombic fast path unimplemented
`compute_ewald_factors` (`ewald.rs:128`) routes orthorhombic cells through the triclinic k-vector builder. A direct orthorhombic algorithm is faster. Optional stretch. **Owner: 03.**

### F5 — Cascade writes outputs every step (medium impact)
`CascadeSimulation::run` (`cascade.rs:256, 308`) calls every output on every step with no stride. Long cascades (`max_cascade_steps` defaults to 100 000) produce huge trajectories and I/O stalls. Add an output frequency to `CascadeConfig`. **Owner: 05, exposed in TOML by 07.**

### F6 — Cascade is not a `Propagator`; it bypasses the CLI (architecture)
`CascadeSimulation` has its own `run()` and is not part of the `Propagator`/`Simulation` abstraction that `read_propagator` (`gumol-input/src/simulations/propagator.rs:14-19`) dispatches. To run cascades from TOML, Dev 07 must decide: (a) add a `"Cascade"` arm to the propagator match, or (b) add a top-level cascade mode in `src/main.rs`. Recommendation: **(a)** for consistency with `md`/`mc`/`min`. **Owner: 07.**

### F7 — GPU profile is hard-coded (usability)
`setup_gpu_acceleration` (`src/main.rs:111`) always uses `GpuProfile::gtx_1050()`. Users cannot select their hardware profile. Add `GpuProfile::from_name(&str)` (Dev 04) and a `[gpu] profile = "..."` TOML key (Dev 07). **Owners: 04 + 07.**

### F8 — `gumol-input` has both lib tests and integration tests disabled
`gumol-input/Cargo.toml` sets `[lib] test = false` and the `input` integration test uses `harness = false` with `rustc-test`. The crate has effectively **zero CI coverage**. **Owner: 02.**

### F9 — Neighbor-list rebuild trigger needs verification (correctness)
`NeighborList::needs_update` (`neighbor.rs:175-178`) rebuilds on `update_frequency` (10 steps) OR `max_displacement > skin*0.5`. During violent cascades atoms can move far within 10 steps; confirm `max_displacement` is actually tracked each step (`track_displacement`, line ~522) on the MD/cascade path, or fast atoms may escape the skin and forces get silently truncated. **Verify: 08; fix in core if needed: 03.**

---

## 6. Developer roster

| ID | Role | Phase | Starts after | Exclusive ownership |
|----|------|-------|--------------|---------------------|
| **01** | Docs & spec hygiene | 1 | — (immediate) | `docs/*.md`, `tasks/todo.md`, `README.md` (docs sections only) |
| **02** | Input layer | 1 | — (immediate) | `gumol-input/**` |
| **03** | Core performance (electrostatics + force loop) | 2 | **01** (spec clarity) | `gumol-core/src/sys/compute.rs`, `gumol-core/src/sys/neighbor.rs`, `gumol-core/src/sys/energy.rs`, `gumol-core/src/energy/global/ewald.rs`, new `gumol-core` tests |
| **04** | GPU enhancements | 2 | **01** | `gumol-gpu/**` |
| **05** | Radiation physics | 2 | **01** | `gumol-sim/src/radiation/**` |
| **06** | Benchmarks & perf | 3 | **03** (Ewald baseline) | `benches/**`, `docs/BENCHMARKS.md` |
| **07** | Cascade TOML/CLI | 4 | **02** | `gumol-input` (cascade schema only), `src/main.rs`, `src/input.rs`, `gumol-sim` (cascade wiring only) |
| **08** | QA & integration tests | 5 | **07** (cascade CLI) | `tests/**`, `gumol-input/tests/**` (fixtures only, not harness — **02** owns harness) |
| **09** | Examples & workflows | 5 | **07** | `examples/**`, `tutorials/**`, `docs/WORKFLOWS.md` |

---

## 7. Execution phases (succession order)

```mermaid
flowchart LR
    P1[Phase 1: 01 + 02 parallel]
    P2[Phase 2: 03 + 04 + 05 parallel]
    P3[Phase 3: 06]
    P4[Phase 4: 07]
    P5[Phase 5: 08 + 09 parallel]

    P1 --> P2
    P2 --> P3
    P1 --> P4
    P4 --> P5
    P3 --> P6note[06 needs 03 benchmarks]
```

### Phase 1 — Foundation (parallel, no conflicts)
- **01** reconciles documentation so downstream devs have accurate specs.
- **02** modernizes input tests so **07** can extend TOML safely.

### Phase 2 — Core improvements (parallel, separate crates)
- **03** (gumol-core hot paths: force loop F1, Ewald F2/F3/F4, NL F9), **04** (gumol-gpu), **05** (gumol-sim/radiation) work in disjoint directories.

### Phase 3 — Performance reporting
- **06** documents and runs benchmarks; force-loop and Ewald before/after from **03**.

### Phase 4 — Product integration
- **07** wires cascade + force capping into TOML/CLI.

### Phase 5 — Validation & UX (parallel)
- **08** adds integration tests (does not modify harness — coordinates with **02**).
- **09** builds user-facing examples consuming **07**'s TOML schema.

---

## 8. Conflict prevention rules

1. **Do not edit files outside your ownership column** without PM approval.
2. **Do not modify `.github/workflows/ci.yml`** except **02** (input tests job) and **06** (optional benchmark job). Coordinate via PR comments.
3. **`README.md`**: **01** owns documentation sections; **09** may add a "Examples" subsection only after **07** lands.
4. **`tasks/todo.md`**: **01** owns reconciliation; other devs update only their `tasks/dev/NN_todo.md`.
5. **Progress updates**: Each dev checks off tasks in their file and adds dated notes under `## Progress log`.
6. **Branch naming**: `dev/NN-short-description` (e.g. `dev/03-ewald-neighbor-list`).
7. **Merge order**: Phase number ascending; within a phase, any order.

---

## 9. Acceptance criteria (release v0.2.0)

- [x] All nine `tasks/dev/NN_todo.md` files marked complete
- [x] `cargo test --workspace` passes on stable Rust
- [x] `gumol-input` tests in CI (F8 resolved — lib + integration coverage)
- [x] Neighbor-list force loop no longer double-evaluates pairs (F1); NL-vs-O(N²) agreement test in CI
- [x] Ewald real-space uses neighbor lists for large charged systems (F2); Ewald agreement test in CI
- [x] Ewald energy/force geometry unified and tested (F3)
- [x] `[cascade]` TOML example runs via CLI (F6 architecture decision: option (a) `CascadePropagator`)
- [x] GPU profile selectable via `[gpu] profile` (F7)
- [x] Cascade output stride honored (F5)
- [x] At least one biomolecule + radiation example documented (Dev 09, `docs/WORKFLOWS.md` Tier 3)
- [x] `docs/BENCHMARKS.md` with reproducible commands, hardware, and before/after numbers for F1/F2 (±10% on same hardware)
- [x] No stale "not implemented" claims in primary docs for shipped features

**Remaining (post-v0.2.0, non-blocking):** PME/FFT electrostatics (Tier B2), Ewald orthorhombic k-vector fast path (F4), GPU 1–4 exclusion/force-capping kernel parity (Tier A4), Nosé–Hoover thermostat, spatial radical inventory (Dev 05 Tier C4).

---

## 10. References

| Document | Purpose |
|----------|---------|
| [doc/VALIDATION.md](../doc/VALIDATION.md) | Regression vs exploratory split |
| [docs/HANDOFF_WOLF_ACCURACY.md](../docs/HANDOFF_WOLF_ACCURACY.md) | Electrostatics & radiation tier roadmap |
| [tasks/todo.md](./todo.md) | Legacy task tracker (to be reconciled by **01**) |
| [Contributing.md](../Contributing.md) | Build & test commands |

---

## 11. Developer task files

Each agent works from their assigned file:

| File | Agent |
|------|-------|
| [tasks/dev/01_todo.md](./dev/01_todo.md) | Docs & spec hygiene |
| [tasks/dev/02_todo.md](./dev/02_todo.md) | Input layer |
| [tasks/dev/03_todo.md](./dev/03_todo.md) | Ewald performance |
| [tasks/dev/04_todo.md](./dev/04_todo.md) | GPU enhancements |
| [tasks/dev/05_todo.md](./dev/05_todo.md) | Radiation physics |
| [tasks/dev/06_todo.md](./dev/06_todo.md) | Benchmarks |
| [tasks/dev/07_todo.md](./dev/07_todo.md) | Cascade TOML/CLI |
| [tasks/dev/08_todo.md](./dev/08_todo.md) | QA & integration tests |
| [tasks/dev/09_todo.md](./dev/09_todo.md) | Examples & workflows |

---

*PM note: Push each `NN_todo.md` to the repo before assigning that agent. Do not start Phase 2 agents until **01** marks Phase 1 doc reconciliation complete.*
