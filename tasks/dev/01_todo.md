# Developer 01 — Docs & Spec Hygiene

**Role:** Technical Writer / Spec Lead  
**Phase:** 1 (start immediately)  
**Blocks:** 03, 04, 05 (they need accurate specs before coding)  
**Branch:** `dev/01-docs-reconciliation`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `docs/*.md` | All planning/summary docs |
| `tasks/todo.md` | Legacy task tracker reconciliation |
| `README.md` | Documentation sections only (roadmap, contributing pointers) |
| `doc/VALIDATION.md` | Validation status updates |
| `INTEGRATION_*.md`, `GPU_*.md`, `COMMENT_FIX_SUMMARY.md` | Root-level summary docs |

## Do NOT touch

- Any `*.rs` source files
- `tests/**`, `benches/**`, `examples/**`
- `gumol-input/**`, `gumol-core/**`, `gumol-gpu/**`, `gumol-sim/**`
- `.github/workflows/ci.yml` (except adding a comment — defer to 02/06)

---

## Task list

### A. Audit & reconcile stale docs

- [x] Read `tasks/todo.md` and mark completed items that code already implements (PDB output, force capping, `--gpu` flag)
- [x] Update `docs/HANDOFF_WOLF_ACCURACY.md` §3–4: Wolf cell-list path **is** implemented (see `wolf-neighbor-agreement.rs`); note what remains (Ewald, PME)
- [x] Archive or add "SUPERSEDED" banner to `INTEGRATION_SUMMARY.md` (superseded by `INTEGRATION_COMPLETE.md`)
- [x] Fix stale thermostat comment reference in docs (`CSVR` is implemented; Nosé–Hoover is not) — see `docs/DEVELOPER_GUIDE.md` § Thermostat status
- [x] Reconcile `docs/COMPLETION_REPORT.md` SIGFPE status with current `tests/` behavior

### B. Primary user-facing docs

- [x] Add PDB output section to `README.md` (point to `gumol-sim/src/output/pdb.rs` and radiation metadata)
- [x] Add force capping TOML gap note ("Rust API only until Dev 07")
- [x] Update README roadmap checkboxes to reflect PRD v0.2.0 goals
- [x] Ensure `doc/VALIDATION.md` lists what CI runs today (matches `.github/workflows/ci.yml`)

### C. Developer onboarding

- [x] Add `docs/DEVELOPER_GUIDE.md`: crate map, phase plan, link to `tasks/PRD.md`
- [x] Document branch naming convention (`dev/NN-*`)
- [x] Add "source of truth" rule: code > stale markdown

### D. Close out session tasks

- [x] Resolve `tasks/todo.md` "New Session - 2026-03-09" open items
- [x] Add cross-links from `tasks/todo.md` to `tasks/dev/NN_todo.md` files

---

## Definition of done

- No doc claims a shipped feature is "not implemented" when code + tests exist
- README roadmap aligns with `tasks/PRD.md`
- Dev 03/04/05 can read updated handoff docs without hitting contradictions
- All tasks above checked off

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Not started | Task file created by PM |
| 2026-07-02 | Complete | Reconciled tasks/todo.md, HANDOFF_WOLF_ACCURACY, VALIDATION, README, DEVELOPER_GUIDE; superseded INTEGRATION_SUMMARY; CI integration tests verified passing |

<!-- Update this table as you work. Example:
| 2026-07-03 | In progress | Reconciled tasks/todo.md PDB section |
-->
