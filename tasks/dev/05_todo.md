# Developer 05 — Radiation Physics Improvements

**Role:** Radiation Physics Engineer  
**Phase:** 2 (start after Dev 01 marks doc reconciliation complete)  
**Branch:** `dev/05-radiation-physics`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `gumol-sim/src/radiation/**` | All radiation modules |
| `gumol-sim/src/md/electronic_stopping.rs` | Stopping power coupling (if needed) |

## Do NOT touch

- `src/main.rs`, `gumol-input/**` (Dev 07 wires TOML)
- `gumol-core/**`, `gumol-gpu/**`
- `tests/**` at workspace root (Dev 08 adds integration tests)
- `examples/**` (Dev 09)

---

## Background

Radiation modules exist with ~60+ unit tests but are marked **exploratory** in `doc/VALIDATION.md`. Handoff Tier C items include track straggling, cascade thresholds, radical spatial kinetics.

Key files:
- `cascade.rs` — `CascadeSimulation` driver
- `track.rs` — Bethe–Bloch deposition
- `radicals.rs` — G-value yields, scavenging
- `environment.rs` — GCR/SPE presets
- `damage.rs`, `pka.rs`, `report.rs`

---

## Task list

### A. Cascade configurability (library API — no TOML)

- [x] Expose cascade phase/damage thresholds as public config fields with sensible defaults (many already exist in `CascadeConfig`, `cascade.rs:53-108` — audit for completeness)
- [x] **F5:** add an `output_frequency` (stride) field to `CascadeConfig`; `CascadeSimulation::run` currently writes every output on every step (`cascade.rs:256, 308`), which floods I/O over the default 100 000 `max_cascade_steps`. Only write when `step % output_frequency == 0`
- [x] Add unit tests for threshold edge cases (zero PKA energy, empty system)
- [x] Document limitations in module-level rustdoc (not dosimetry-certified)

### B. Track physics tier-up (pick 2 of 4)

- [x] **Straggling:** add optional energy-loss variance to `TrackGenerator`
- [x] **Target material:** verify `set_target_material()` fields used consistently in LET calculation
- [x] **Relativistic correction:** document valid energy range; add guard for non-physical inputs
- [ ] **Spatial radical inventory:** improve `radicals.rs` spatial distribution beyond uniform pool

### C. Environment presets

- [x] Add rustdoc to each preset (GCR, SPE, trapped belt, Mars) with literature reference or "schematic" label
- [x] Unit test: preset sampling produces positive flux/energy values

### D. Report module

- [x] Ensure `report.rs` output is stable enough for Dev 07 CLI logging
- [x] Add test for report JSON/text serialization if applicable

### E. Handoff notes for Dev 07

- [x] Write `gumol-sim/src/radiation/TOML_FIELDS.md` listing recommended TOML keys for `[cascade]` (Dev 07 implements parser)
- [x] Ensure every field Dev 07 needs is a public field or has a public setter on `CascadeConfig` (Dev 07 builds it from TOML but does NOT edit `cascade.rs`)
- [x] Include the new `output_frequency` field in `TOML_FIELDS.md`

---

## Definition of done

- All `cargo test -p gumol-sim --lib` radiation tests pass
- At least 5 new unit tests added across radiation modules
- `TOML_FIELDS.md` ready for Dev 07
- No changes outside ownership paths

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Complete | output_frequency, straggling, preset docs, TOML_FIELDS.md, 10+ new tests |
