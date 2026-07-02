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

CI runs 14 integration tests. Gaps:
- No cascade E2E test
- Water NVE + Ewald allows 10% drift (`tests/md-water.rs:26`)
- `gumol-input` not in CI until Dev 02
- SIGFPE issues noted in `docs/COMPLETION_REPORT.md` for full argon output workflows

---

## Task list

### A. Cascade integration (requires Dev 07)

- [ ] Add `tests/cascade-smoke.rs`: small crystal or argon cluster + minimal cascade TOML
- [ ] Assert: simulation completes, damage count ≥ 0, no panic
- [ ] Add fixture under `tests/data/cascade/`

### B. Physics tolerance tightening

- [ ] Investigate water NVE + Ewald 10% threshold — document root cause
- [ ] Tighten tolerance if Dev 03 Ewald NL path fixes drift; else document justified bound in test comment
- [ ] Run full suite: `cargo test -p gumol --tests --release`

### C. Neighbor-list consistency & core-perf regressions (validates Dev 03)

- [ ] **F1:** add a test asserting NL force path == O(N²) force path within tight tolerance (guards Dev 03's Newton's-third-law refactor)
- [ ] **F3:** add/verify triclinic-cell Ewald test where energy and force distances must agree
- [ ] **F9:** add a test where an atom is displaced > skin between rebuilds and assert the neighbor list rebuilds (no silently truncated forces)
- [ ] Extend agreement pattern: add test for forces+energy with NL auto-enabled (N ≥ 500)
- [ ] Verify Wolf agreement test still passes (`tests/wolf-neighbor-agreement.rs`)
- [ ] Confirm `tests/ewald-neighbor-agreement.rs` (from Dev 03) is in the CI job

### D. Output / SIGFPE hardening

- [ ] Reproduce argon + trajectory output crash if still present
- [ ] Add regression test or document as known issue with skip reason
- [ ] Test PDB output round-trip: write trajectory, verify ATOM record count

### E. Radiation smoke (library-level via CLI)

- [ ] Test `[radiation]` report block produces expected log output (capture via test helper or file output)
- [ ] Add test data for environment preset sampling

### F. CI verification

- [ ] Confirm all new tests pass on ubuntu-latest (no GPU required)
- [ ] Update `doc/VALIDATION.md` regression table with new tests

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
