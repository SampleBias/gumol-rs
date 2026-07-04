# Developer 08 — QA & Integration Tests

**Role:** QA / Test Engineer  
**Phase:** 5 (start after Dev 07 completes cascade TOML/CLI)  
**Branch:** `dev/08-integration-tests`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `tests/**` | All workspace integration tests |
| `tests/data/**` | Test fixtures |
| `gumol-input/tests/simulation/**` | Fixture TOML/XYZ only (not `input.rs` harness) |

## Do NOT touch

- `gumol-input/tests/input.rs` harness logic (Dev 02)
- `gumol-input/src/**` parser (Dev 07)
- `src/main.rs` (Dev 07)
- `gumol-core/**`, `gumol-gpu/**`, `gumol-sim/src/**` (file bugs via issue; Dev 03/05 fix)
- `examples/**` (Dev 09)

---

## Background

CI runs integration tests. Gaps addressed in this phase:
- Cascade E2E smoke test
- Water NVE + Ewald tolerance tightened and documented
- Neighbor-list consistency regressions (F1, F3, F9, auto-NL)
- PDB output and argon trajectory output regression
- Radiation preset / `[radiation]` smoke tests

---

## Task list

### A. Cascade integration (requires Dev 07)

- [x] Add `tests/cascade-smoke.rs`: small crystal or argon cluster + minimal cascade TOML
- [x] Assert: simulation completes, damage count ≥ 0, no panic
- [x] Add fixture under `tests/data/cascade/`

### B. Physics tolerance tightening

- [x] Investigate water NVE + Ewald 10% threshold — document root cause
- [x] Tighten tolerance if Dev 03 Ewald NL path fixes drift; else document justified bound in test comment
- [x] Run full suite: `cargo test -p gumol --tests --release`

### C. Neighbor-list consistency & core-perf regressions (validates Dev 03)

- [x] **F1:** add a test asserting NL force path == O(N²) force path within tight tolerance (guards Dev 03's Newton's-third-law refactor)
- [x] **F3:** add/verify triclinic-cell Ewald test where energy and force distances must agree
- [x] **F9:** add a test where an atom is displaced > skin between rebuilds and assert the neighbor list rebuilds (no silently truncated forces)
- [x] Extend agreement pattern: add test for forces+energy with NL auto-enabled (N ≥ 500)
- [x] Verify Wolf agreement test still passes (`tests/wolf-neighbor-agreement.rs`)
- [x] Confirm `tests/ewald-neighbor-agreement.rs` (from Dev 03) is in the CI job

### D. Output / SIGFPE hardening

- [x] Reproduce argon + trajectory output crash if still present
- [x] Add regression test or document as known issue with skip reason
- [x] Test PDB output round-trip: write trajectory, verify ATOM record count

### E. Radiation smoke (library-level via CLI)

- [x] Test `[radiation]` report block produces expected log output (capture via test helper or file output)
- [x] Add test data for environment preset sampling

### F. CI verification

- [x] Confirm all new tests pass on ubuntu-latest (no GPU required)
- [x] Update `doc/VALIDATION.md` regression table with new tests

---

## Definition of done

- Cascade smoke test in CI
- Integration suite green on stable Rust
- `doc/VALIDATION.md` updated
- No edits outside ownership paths

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Not started | Waiting on Dev 07 cascade CLI |
| 2026-07-02 | Complete | cascade/radiation/PDB/NL tests; Ewald drift 10%→3%; VALIDATION.md updated |
