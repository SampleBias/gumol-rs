# Developer 06 — Performance Benchmarks

**Role:** Performance Engineer  
**Phase:** 3 (start after Dev 03 completes Ewald neighbor-list work)  
**Branch:** `dev/06-benchmarks`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `benches/**` | All Criterion benchmarks |
| `docs/BENCHMARKS.md` | Benchmark documentation (create) |
| `.github/workflows/ci.yml` | Optional benchmark job or manual-run doc only |

## Do NOT touch

- `gumol-core/src/**` implementation (Dev 03)
- `gumol-gpu/src/**` kernels (Dev 04)
- `tests/**` (Dev 08)
- `examples/**` (Dev 09)

---

## Background

Criterion benches exist: `benches/water.rs`, `nacl.rs`, `argon.rs`, `propane.rs`. README roadmap item "Performance optimization and benchmarking" is unchecked. Benchmarks are not in CI.

---

## Task list

### A. Baseline measurements

- [ ] Run `cargo bench` locally; capture baseline numbers for argon, water, nacl, propane
- [ ] Document hardware used (CPU model, RAM, GPU if any) in `docs/BENCHMARKS.md`
- [ ] Document exact commands: `cargo bench --bench water`, etc.

### B. Neighbor-list scaling study

- [ ] Add bench comparing forces with/without neighbor list at N = 500, 2000, 5000, 10000 (argon or LJ)
- [ ] Add bench for Wolf: direct vs cell-list path (if not already covered)
- [ ] Add bench for Ewald: before/after Dev 03 (coordinate with Dev 03 PR)

### C. GPU benchmarks (optional — requires CUDA)

- [ ] Add `benches/gpu_lj.rs` behind `--features gpu`
- [ ] Compare CPU vs GPU pair forces at compatible system sizes
- [ ] Document skip behavior when no CUDA

### D. CI / release process

- [ ] Decide: CI benchmark job (may be flaky) vs documented manual protocol
- [ ] If manual: add `docs/BENCHMARKS.md` section "Release checklist"
- [ ] Update README roadmap checkbox when baselines published

### E. Regression guardrails

- [ ] Set Criterion noise thresholds appropriate for CI (if automated)
- [ ] Add note in PRD acceptance: reproducible within 10% on same hardware

---

## Definition of done

- `docs/BENCHMARKS.md` exists with commands, hardware, and baseline tables
- At least one new scaling benchmark added
- README roadmap performance item can be checked off

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Not started | Waiting on Dev 03 Ewald work |
