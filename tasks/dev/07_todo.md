# Developer 07 — Cascade & Radiation TOML/CLI Integration

**Role:** Integration Engineer  
**Phase:** 4 (start after Dev 02 completes input test modernization)  
**Depends on:** Dev 02 (input crate), Dev 05 (`TOML_FIELDS.md`)  
**Branch:** `dev/07-cascade-toml-cli`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `src/main.rs` | CLI cascade mode wiring |
| `src/input.rs` | Input flow extensions |
| `src/sim.rs` | Simulation dispatch if needed |
| `gumol-input/src/**` | `[cascade]` and `[force_capping]` TOML parsing only |
| `gumol-sim/src/simulations.rs` | Cascade dispatch hook only (minimal diff) |

## Do NOT touch

- `gumol-sim/src/radiation/**` implementation (Dev 05 — call public API only)
- `gumol-core/**`, `gumol-gpu/**`
- `tests/**` (Dev 08)
- `examples/**` (Dev 09)
- `gumol-input/tests/input.rs` harness (Dev 02 — add fixtures via PR to 02 or new files in `good/`)

---

## Background

Today:
- CLI runs MD/MC/min from TOML via `gumol-input`. The propagator dispatch is a string match in `gumol-input/src/simulations/propagator.rs:14-19`
- `[radiation]` block prints environment/track report only — no cascade execution. Its parser (`gumol-input/src/simulations/radiation.rs`, `read_radiation`) is your template for a new `[cascade]` parser
- `CascadeSimulation` is library-only (`gumol-sim/src/radiation/cascade.rs`) with its **own `run()`** — it is NOT a `Propagator`
- Force capping is Rust API only
- GPU profile is hard-coded to `gtx_1050()` in `src/main.rs:111`

### Architecture decision required (F6)

`CascadeSimulation` bypasses the `Propagator`/`Simulation` abstraction. Choose one:

- **(a) Recommended:** add a `"Cascade"` arm to `read_propagator` and adapt `CascadeSimulation` to the `Propagator` interface (or wrap it) so it flows through the existing `config.simulation.run(...)` path in `src/main.rs:91`
- **(b) Fallback:** add a top-level cascade branch in `src/main.rs` that constructs `CascadeConfig` from TOML and calls `CascadeSimulation::run` directly

Document the choice at the top of your PR. Do not edit `gumol-sim/src/radiation/cascade.rs` (Dev 05 owns it) — call its public API only; if you need a new public field/setter, request it from Dev 05.

**Decision (implemented): option (a)** — `CascadePropagator` in `gumol-sim/src/cascade_propagator.rs` runs the full cascade in `Propagator::setup` and attaches TOML outputs via `Propagator::attach_output`.

---

## Task list

### A. TOML schema

- [x] Implement `[cascade]` section parser in `gumol-input` (use Dev 05's `TOML_FIELDS.md`)
- [x] Fields (minimum): `pka_energy`, `particle`, `max_steps`, `damage_threshold`, optional `force_capping`
- [x] Implement `[force_capping]` or nested under `[simulation]` for MD runs
- [x] Add valid fixture: `gumol-input/tests/simulation/good/cascade.toml`
- [x] Add invalid fixtures for error paths

### B. CLI dispatch

- [x] Implement the architecture decision above (prefer option (a))
- [x] Detect simulation mode: `md` | `mc` | `min` | `cascade`
- [x] Wire `CascadeSimulation::run` (or equivalent) when mode is cascade
- [x] Apply force capping from TOML to `System` before propagate
- [x] Preserve existing `[radiation]` report behavior for MD (run report pre-MD if configured)

### B2. GPU profile from TOML (F7 — needs Dev 04's `from_name`)

- [x] Parse optional `[gpu] profile = "..."` key
- [x] Replace the hard-coded `GpuProfile::gtx_1050()` in `src/main.rs` with `GpuProfile::from_name(...)`, falling back to a documented default with a warning on unknown names
- [x] Do not merge this part until Dev 04 has landed `GpuProfile::from_name`

### C. Logging & outputs

- [x] Log cascade phase transitions (PKA inject, equilibration, damage tally)
- [x] Optional PDB trajectory output via existing `PDBOutput` when configured in outputs section
- [x] Exit codes: non-zero on parse failure or cascade abort

### D. Coordination

- [x] Request Dev 02 review input test additions
- [x] Do not merge until `cargo test -p gumol-input` passes
- [x] Hand off example TOML paths to Dev 09

---

## Definition of done

- `./target/release/gumol cascade.toml` runs a cascade end-to-end
- Force capping configurable from TOML for MD and cascade
- Input tests cover new schema
- Blocks Dev 08 and Dev 09 are unblocked

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Not started | Waiting on Dev 02 input modernization |
| 2026-07-02 | Complete | Option (a) `CascadePropagator`; `[cascade]`, `[force_capping]`, `[gpu]` parsers; root `cascade.toml`; input tests pass |

---

## Dev 09 handoff

Example TOML paths:

- `cascade.toml` (repo root — end-to-end CLI)
- `gumol-input/tests/simulation/good/cascade.toml` (full schema + PDB output + force capping + GPU profile)
- `gumol-input/tests/simulation/good/cascade-draft.toml` (alias keys from early draft)

## Dev 05 follow-up

- [x] `cascade.damage_threshold` maps to `CascadeConfig::damage_threshold` and is applied in `CascadeSimulation::run` via `DamageAnalysis::set_threshold`.
