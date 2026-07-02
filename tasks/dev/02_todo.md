# Developer 02 — Input Layer Modernization

**Role:** Input / TOML Engineer  
**Phase:** 1 (start immediately; parallel with 01)  
**Blocks:** 07 (cascade TOML needs stable input crate + CI)  
**Branch:** `dev/02-input-tests`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `gumol-input/**` | Entire input crate |
| `.github/workflows/ci.yml` | Add `gumol-input` test job only |

## Do NOT touch

- `src/main.rs`, `src/input.rs` (Dev 07)
- `gumol-sim/**`, `gumol-core/**`, `gumol-gpu/**`
- `tests/**` at workspace root (Dev 08)
- `docs/**` except adding a one-line note in `Contributing.md` if needed

---

## Background

`gumol-input/tests/input.rs` uses legacy `rustc-test` (`gumol-input/Cargo.toml`). It does not run in CI. `doc/VALIDATION.md` documents this gap.

**Finding F8:** the crate currently has **zero test coverage** — `gumol-input/Cargo.toml` sets `[lib] test = false` AND the `input` integration test uses `harness = false` with `rustc-test`. Both must change for real CI coverage.

Existing good fixtures live in `gumol-input/tests/simulation/good/*.toml`. The `[radiation]` block parser to model your tests on is `gumol-input/src/simulations/radiation.rs` (`read_radiation`), backed by `RadiationTomlSettings`.

---

## Task list

### A. Modernize test harness

- [x] Remove `rustc-test` dependency and the `[[test]] harness = false` block from `gumol-input/Cargo.toml`
- [x] Remove `[lib] test = false` (or justify keeping it) so library unit tests can run
- [x] Rewrite `gumol-input/tests/input.rs` using standard `#[test]` + `assert!` / `Result`
- [x] Preserve coverage: valid TOML fixtures parse; invalid fixtures fail with expected errors
- [x] Run `cargo test -p gumol-input` — all tests pass on stable Rust

### B. Expand input tests

- [x] Add test for each file in `gumol-input/tests/simulation/good/`
- [x] Add at least 3 negative tests (missing `[simulation]`, bad potential, bad units)
- [x] Test `[radiation]` block parsing (report-only section already in CLI)

### C. CI integration

- [x] Add CI step: `cargo test -p gumol-input`
- [x] Update `Contributing.md` test commands section
- [x] Update `doc/VALIDATION.md` "Input-file integration tests" paragraph

### D. Prepare for Dev 07 (schema design only — no cascade impl)

- [x] Draft `[cascade]` TOML schema in a comment or `gumol-input/tests/simulation/good/cascade-draft.toml` (marked `ignore` test until 07 implements)
- [x] Document proposed fields: PKA energy, particle type, threshold, max steps, force capping

---

## Definition of done

- `cargo test -p gumol-input` passes locally and in CI
- No `rustc-test` dependency
- Dev 07 has a draft cascade TOML fixture to implement against

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Complete | Modernized harness, CI, radiation/cascade draft fixtures |
| 2026-07-02 | Not started | Task file created by PM |
