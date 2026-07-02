# Developer 04 — GPU Enhancements

**Role:** GPU / CUDA Engineer  
**Phase:** 2 (start after Dev 01 marks doc reconciliation complete)  
**Branch:** `dev/04-gpu-polish`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `gumol-gpu/**` | Entire GPU crate |
| `tests/gpu-lj-agreement.rs` | GPU regression test adjustments only |

## Do NOT touch

- `gumol-core/**` (except reading `ForceProvider` trait)
- `src/main.rs` GPU setup (already complete)
- `gumol-sim/**`, `gumol-input/**`
- Electrostatics code (GPU excludes Coulomb by design — `dispatcher.rs`)

---

## Background

GPU path handles homogeneous LJ and generalized multi-species pair forces. Bonded + electrostatics stay on CPU. Host-side force capping exists via `ForceProviderWithCap` after GPU compute.

`GpuProfile::prefer_fp32` is defined but unused in kernels.

---

## Task list

### A. Profile API cleanup

- [x] Audit `gumol-gpu/src/profile.rs`: wire `prefer_fp32` into kernel selection **or** remove field + document decision
- [x] Add unit test or doc test for profile selection logic
- [x] Ensure `GpuProfile` presets (e.g. `rtx_3050_ti()`) have doc comments with hardware assumptions

### A2. Profile selection by name (F7 — unblocks Dev 07)

The CLI hard-codes `GpuProfile::gtx_1050()` (`src/main.rs:111`). To let users pick their hardware from TOML:

- [x] Add `GpuProfile::from_name(&str) -> Option<GpuProfile>` (or `Result`) mapping names like `"gtx_1050"`, `"rtx_3050_ti"`, `"turing"` to presets
- [x] Add `GpuProfile::available_names()` for error messages / docs
- [x] Unit test the mapping (including unknown-name handling)
- [x] Note in PR: Dev 07 will parse `[gpu] profile = "..."` and call this (do NOT edit `src/main.rs` yourself)

### B. Force capping on GPU (optional — host path already works)

- [x] Evaluate in-kernel force capping vs host post-process (see `gumol-gpu/src/lib.rs` ~427)
- [x] If keeping host-only: add module doc stating ForceProviderWithCap is the supported path
- [x] If implementing kernel capping: add test in `gpu-lj-agreement.rs` with cap enabled

### C. Compatibility & diagnostics

- [x] Improve error messages when GPU init fails (NVRTC arch mismatch, no device)
- [x] Document min/max atom counts and NL requirement (N > 500) in `gumol-gpu/README.md` or crate docs
- [x] Verify `cargo test -p gumol-gpu --lib` passes without CUDA (CPU-only stubs)

### D. Regression

- [x] Run `cargo test -p gumol --features gpu --test gpu-lj-agreement --release` (skips without CUDA)
- [x] Confirm examples `examples/argon_gpu.rs` still compile with `--features gpu`

---

## Definition of done

- No dead/unused public API fields without documentation
- GPU crate tests pass; agreement test unchanged or improved
- Clear docs on GPU scope (pairs only, no electrostatics)

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Not started | Waiting on Dev 01 doc reconciliation |
| 2026-07-02 | Complete | Branch `dev/04-gpu-polish`: documented FP64-only kernels (`prefer_fp32` reserved), `from_name`/`available_names`, host force capping docs, improved `GpuError` messages, `gumol-gpu/README.md`, 7 unit tests passing |
