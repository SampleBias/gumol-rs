# Developer Guide

**Audience:** Contributors and numbered developer agents (Dev 01–09) working on Gumol-rs v0.2.0.  
**Source of truth:** [tasks/PRD.md](../tasks/PRD.md)

---

## Source of truth rule

When documentation disagrees with the codebase or CI:

1. **Code + tests win.** If a feature compiles, has tests, and passes CI, treat it as shipped even if older markdown says otherwise.
2. **CI wins for validation claims.** See [doc/VALIDATION.md](../doc/VALIDATION.md) and [`.github/workflows/ci.yml`](../.github/workflows/ci.yml).
3. **Planning docs are historical.** Files under `docs/` with dates or “handoff” in the title may describe work already merged — verify against `main` before acting.
4. **Per-agent task files are live.** Each dev updates only their own [`tasks/dev/NN_todo.md`](../tasks/dev/README.md).

---

## Workspace crate map

| Crate | Path | Role |
|-------|------|------|
| `gumol-core` | `gumol-core/` | Types, `System`, energies, forces, neighbor lists, electrostatics (Ewald, Wolf) |
| `gumol-sim` | `gumol-sim/` | MD/MC/minimization, thermostats, output modules, **radiation** (`radiation/`) |
| `gumol-input` | `gumol-input/` | TOML input parsing and simulation dispatch |
| `gumol-gpu` | `gumol-gpu/` | CUDA pair-force kernels (optional `gpu` feature) |
| `gumol` (binary) | `src/` | CLI entry point (`gumol simulation.toml`, `--gpu`) |

Key integration points:

- **Electrostatics:** `gumol-core/src/energy/global/{ewald,wolf}.rs`
- **Neighbor lists:** `gumol-core/src/sys/neighbor.rs` — used by pair forces and Wolf cell-list path
- **Force capping:** `gumol-core/src/force_cap/` and `System::set_force_capping` (Rust API; TOML wiring is Dev 07)
- **PDB output:** `gumol-sim/src/output/pdb.rs` — radiation metadata via REMARK records
- **Radiation library:** `gumol-sim/src/radiation/` — cascade, tracks, environment, radicals (library API today)

---

## Phase plan (v0.2.0)

Execution order and file ownership are defined in [tasks/PRD.md §7](../tasks/PRD.md#7-execution-phases-succession-order).

| Phase | Agents | Focus |
|-------|--------|-------|
| 1 | **01**, **02** | Doc reconciliation; modernize `gumol-input` tests |
| 2 | **03**, **04**, **05** | Ewald/force-loop performance; GPU polish; radiation physics |
| 3 | **06** | Benchmarks and documented baselines |
| 4 | **07** | Cascade + force capping from TOML/CLI |
| 5 | **08**, **09** | Integration tests; end-to-end examples |

**Do not start Phase 2 agents until Dev 01 marks doc reconciliation complete.**

Task index: [tasks/dev/README.md](../tasks/dev/README.md)

---

## Branch naming

Use the pattern:

```text
dev/NN-short-description
```

Examples:

- `dev/01-docs-reconciliation`
- `dev/03-ewald-neighbor-list`
- `dev/07-cascade-toml`

`NN` matches the developer roster in the PRD. One branch per agent task file; merge in phase order (ascending phase number).

---

## Build and test (quick reference)

From the repository root:

```bash
cargo build --release
cargo test -p gumol-core --lib
cargo test -p gumol-gpu --lib
cargo test -p gumol-sim --lib
cargo test -p gumol --tests --release
cargo clippy --workspace --lib --bins
cargo +nightly fmt --check
```

Optional GPU agreement test (skips without CUDA):

```bash
cargo test -p gumol --features gpu --test gpu-lj-agreement --release
```

Full details: [Contributing.md](../Contributing.md), [README.md](../README.md), [doc/VALIDATION.md](../doc/VALIDATION.md).

---

## Thermostat status (doc note)

The Rust doc comment on `BerendsenThermostat` still says CSVR is “not yet implemented.” **That comment is stale.**

| Thermostat | Status | TOML `type` |
|------------|--------|-------------|
| Berendsen | Implemented | `"Berendsen"` |
| Rescale | Implemented | `"Rescale"` |
| **CSVR** | **Implemented** (see `CSVRThermostat`, `gumol-sim/tests/thermostats.rs`) | `"CSVR"` |
| Nosé–Hoover | **Not implemented** | — |

Fixing the in-code doc comment is outside Dev 01 scope (`*.rs` files). Use this table until a sim-crate owner updates `gumol-sim/src/md/thermostats.rs`.

---

## Primary references

| Document | Purpose |
|----------|---------|
| [tasks/PRD.md](../tasks/PRD.md) | v0.2.0 goals, ownership, acceptance criteria |
| [doc/VALIDATION.md](../doc/VALIDATION.md) | Regression-tested vs exploratory |
| [docs/HANDOFF_WOLF_ACCURACY.md](./HANDOFF_WOLF_ACCURACY.md) | Electrostatics roadmap (Wolf done; Ewald/PME remain) |
| [tasks/todo.md](../tasks/todo.md) | Legacy tracker (reconciled by Dev 01) |
