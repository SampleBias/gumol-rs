# Developer 09 — Examples & Biomolecule Workflows

**Role:** Applications / Workflow Engineer  
**Phase:** 5 (start after Dev 07 completes cascade TOML/CLI; parallel with Dev 08)  
**Branch:** `dev/09-workflow-examples`

---

## Ownership (exclusive write access)

| Path | Purpose |
|------|---------|
| `examples/**` | All example binaries |
| `tutorials/**` | Tutorial crate |
| `docs/WORKFLOWS.md` | End-to-end workflow guide (create) |
| `README.md` | "Examples" subsection only (coordinate with Dev 01) |

## Do NOT touch

- `src/main.rs`, `gumol-input/src/**` (Dev 07)
- `tests/**` (Dev 08)
- `gumol-core/**`, `gumol-gpu/**`, `gumol-sim/src/**`
- Core docs reconciliation (Dev 01)

---

## Background

README roadmap: "Documentation & examples: generic protein + radiation workflows (PDB in, metrics out)" is unchecked.

46 examples exist but no validated end-to-end cascade + biomolecule workflow.

---

## Task list

### A. Workflow documentation

- [x] Create `docs/WORKFLOWS.md` with three tiers:
  - **Tier 1:** Small molecule MD + force capping (TOML)
  - **Tier 2:** Cascade on crystalline/material system (TOML from Dev 07)
  - **Tier 3:** PDB protein + radiation report (limitations clearly stated)
- [x] Link each tier to `doc/VALIDATION.md` exploratory vs regression split

### B. Example: force capping MD

- [x] Add `examples/water_md_force_cap.toml` + README snippet
- [x] Uses `[force_capping]` from Dev 07

### C. Example: cascade from TOML

- [x] Add `examples/cascade_argon.toml` + small structure file
- [x] Document expected outputs (damage count, trajectory)

### D. Example: biomolecule + radiation report

- [x] Add `examples/protein_radiation_report.toml` using existing test PDB (e.g. `tests/data/md-water/small.pdb`)
- [x] Run `[radiation]` report block; document that cascade on proteins requires user force-field validation
- [x] Optional: PDB output with radiation REMARK metadata

### E. Tutorial update

- [x] Update `tutorials/potential/` or add `tutorials/radiation/` stub pointing to examples
- [x] Ensure `cargo run --example ...` commands work from repo root

### F. README

- [x] Add "Examples" subsection with links to `docs/WORKFLOWS.md`
- [x] Check README roadmap item for biomolecule workflows

---

## Definition of done

- Three documented workflows with working TOML + commands
- README examples section complete
- All new examples compile and run (smoke: ≤100 steps)

---

## Progress log

| Date | Status | Notes |
|------|--------|-------|
| 2026-07-02 | Not started | Waiting on Dev 07 cascade TOML |
| 2026-07-02 | Complete | WORKFLOWS.md, three TOML examples, radiation tutorial stub, README Examples |
