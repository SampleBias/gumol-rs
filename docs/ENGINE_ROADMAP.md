# Gumol Production Engine Roadmap

**Last updated:** 2026-12-31 · **Current `main` baseline:** `c8be87a`

Gumol is a headless classical molecular simulation engine in Rust targeting full double-precision (`FP64`) accuracy with GPU performance suitable for large solvated protein and lipid-membrane workloads (e.g., 266,968-atom CXCR4 and ~310k-atom SOD3 tetramers).

Scientific invariants that are **never relaxed** across optimizations:
- **0.5 Å order-6 FP64 PME spacing** for study protein/membrane systems (0.8 Å fails OpenMM Reference parity on 9,246 / 800,904 CXCR4 components).
- **Double-precision (`f64`) force, constraint, virial, and integration math**; CPU builds remain completely free of CUDA dependencies.
- **Strict verification gates:** OpenMM Reference force/energy parity (`0 / 800,904` on CXCR4 E343K), byte-exact fresh-process restarts on deterministic modes, and independent VERS/QC verification before paid GPU runs.

---

## Completed Milestones (Merged on `main` through `c8be87a`)

| Wave | Scope | Verified Outcome |
| --- | --- | --- |
| **Stage 0** | CI CMake 4.x policy fix, `scripts/ci/cpu-release-smoke.sh`, parallel `tests/docs.rs` fix, Villin/CXCR4 baselines | 4T CPU Villin baseline: `0.4564` (1 fs) / `0.8297 ns/day` (2 fs constrained); Stage 0 A100 CXCR4 baseline: `0.0966 ns/day` (`1.79 s/step`) |
| **Stage 1** | Typed `ForceError` / `SimulationError` propagation, O(1) `Configuration::topology_revision`, default `coulomb-neighbors`, CLI `--save-checkpoint` / `--resume-checkpoint` | Zero strict-mode panics in core MD path; byte-exact fresh-process CLI checkpoints |
| **Stage 2** | Half-length R2C/C2R CPU PME FFT, O(1) pair/scale filters, batched Ewald, O(P) neighbor sort, parallel bonded & disjoint SHAKE/RATTLE, O(1) `ConstraintMonitor`, force-only GPU Coulomb fast path, compact `.gckpt` binary checkpoints | 4T CPU Villin: `0.8658` (1 fs, 1.90×) / `1.6315 ns/day` (2 fs, 1.97×); CXCR4 finalize cut from `60.2 s` to `2.6 s` |
| **Stage 3 & 4** | 22-double triclinic GPU pair/Coulomb kernels, canonical constrained `CRescaleBarostat` NPT (isotropic & semi-isotropic, exact constraint virial, BFS whole-molecule COM scaling), FP64 GPU SPME (`libcufft` D2Z/Z2D), A100 validation | 0 / 800,904 CXCR4 OpenMM force errors under both CPU and FP64 GPU PME (`3.87e-12 kJ/mol/nm` agreement); 8-step A100 CXCR4 `0.533 ns/day` (`5.51×`) |
| **Stage 5 (O1)** | Parallel half-shell CPU `NeighborList` + CUDA GPU Verlet cell-list CSR builder | 38/38 CUDA tests; 32-step A100 CXCR4 `0.589 ns/day` (`6.10×` vs Stage 0); 4T CPU Villin `1.868 ns/day` |
| **Stage 6 (O2)** | CUDA SETTLE/SHAKE/RATTLE + GPU `ConstraintMonitor` + revision-cached CPU monitor | 39/39 CUDA tests; constraint phase cut `5.06×`; 32-step A100 CXCR4 `0.620 ns/day` (`6.41×`) |
| **Stage 7 (O3)** | CUDA bonded forces (bonds, angles, dihedrals, impropers, Urey-Bradley, CMAP) + CUDA LJ/Coulomb 1-4/exclusions + fused single-download buffer | 40/40 CUDA tests; 128-step A100 CXCR4 `2.584 ns/day` (`26.75×` vs Stage 0); Villin `7.03 ns/day` wall |
| **Stage 8 (O4)** | GPU-resident NVT integrator + device-side Verlet displacement check (`nl_check_displacement`) + resident-only default (`GUMOL_GPU_FUSED_NONBONDED=0`) | 41/41 CUDA tests; 128-step A100 CXCR4 **`4.006 ns/day`** (`43.14 ms/step`, **`41.46×`** vs Stage 0), 0 / 800,904 force errors |

---

## Active Production Wave (Top 3 Priorities: O5 → O6 → O7)

### O5 — Fully On-Device Fast CUDA Verlet Builder (Throughput)
- **Bottleneck addressed:** In Stage 8 O4, async GPU `nl_fill_neighbors` global-memory Knuth Shellsort (`~164 ms/rebuild`) plus host cell binning (`~0.21 s`) consumes `~39%` (`~2.17 s / 5.52 s`) of 128-step CXCR4 time, while non-rebuild FP64 compute is only `~24.5 ms/step`.
- **Implementation:**
  - Move spatial cell binning (`nl_assign_and_count_cells`, `nl_prefix_sum_cells`, fused `nl_scatter_cell_atoms_soa`) 100% onto CUDA directly from `positions_dev` (zero position download or host binning).
  - Replace 1-thread-per-atom global-memory Shellsort with warp-per-atom (`32` lanes) coalesced SoA cell scanning (`__ballot_sync` / `__popc`) + shared-memory Bitonic Sort (`<= 1024` neighbors/atom, automatic global Shellsort fallback for `> 1024`).
- **Acceptance gates:** Exact CSR parity against CPU on orthorhombic, triclinic, infinite, and dense (`> 1024` degree) cells; 0 / 800,904 CXCR4 OpenMM force errors; target **`~5.8–6.2 ns/day`** FP64 on 266,968-atom CXCR4 (12T A100).

### O6 — Full GPU FP64 Virial & GPU-Resident Constrained C-Rescale NPT (Functionality)
- **Gap addressed:** `CRescaleBarostat` currently evaluates `system.stress()` via CPU `AtomicVirial` every step, making large-system membrane NPT equilibration (such as CXCR4's 8 ns semi-isotropic preparation) orders of magnitude slower than GPU NVT.
- **Implementation:**
  - Offload all five FP64 atomic virial contributions to CUDA with device block reduction: LJ pairs, real-space Coulomb, FP64 GPU SPME reciprocal virial (fused into `pme_influence_convolve`), CUDA bonded + LJ/Coulomb 1-4 exclusions (+ analytical dispersion tail), and CUDA SETTLE/SHAKE/RATTLE constraint impulse virial.
  - Wire `CRescaleBarostat` (isotropic and semi-isotropic) to GPU virials and GPU whole-molecule COM cell scaling without breaking BFS PBC-straddling bond invariance.
- **Acceptance gates:** `< 1e-11` virial component parity against CPU `AtomicVirial` (orthorhombic & triclinic, constrained & unconstrained); byte-exact `.gckpt` NPT restart under deterministic mode; multi-ns/day semi-isotropic NPT throughput on CXCR4 membrane.

### O7 — Deterministic FP64 GPU SPME, Zero-Panic Hardening & Thermodynamic Validation (Accuracy & Reliability)
- **Gaps addressed:**
  1. `pme_bspline_spread` currently uses hardware FP64 `atomicAdd`, introducing 1–few ULP ordering variance and requiring `--no-gpu-pme` CPU fallback for strict byte-exact SHA-256 restart gates.
  2. Secondary integrators/minimizers (`AdaptiveTimestep`, `SteepestDescent`, `StepConstraints` non-convergence) still panic rather than returning typed `SimulationError`.
  3. Automated long-horizon thermodynamic ensemble validation (NVE energy conservation, NVT temperature/equipartition, NPT liquid water density/compressibility & membrane area-per-lipid) is not yet part of the standard validation suite.
- **Implementation:**
  - Deterministic fixed-point integer (`i64`) B-spline charge accumulation on GPU (opt-out toggle preserved if needed) yielding bit-exact GPU PME trajectories and fresh-process restarts at full GPU speed with `< 1e-12 kJ/mol/nm` OpenMM parity.
  - Complete `ForceError` / `SimulationError` propagation across remaining integrators, minimizers, and constraint solvers.
  - Add reproducible NVE, NVT, and NPT thermodynamic validation tests and refresh `docs/BENCHMARKS.md`.

---

## Subsequent Product & Scientific Milestones (O8–O10)

| Wave | Scope | Prerequisite |
| --- | --- | --- |
| **O8 — Multi-GPU & Hardware Qualification** | Qualify H100 (`sm_90`), L4 (`sm_89`), and RTX PRO 6000 alongside A100 (`sm_80`); multi-replica ensemble execution & memory/VRAM budget audits | O5–O7 |
| **O9 — Scientific Model Closure** | Resolve SOD3 hydrated-zinc QM/MM force discrepancy; complete CXCR4 8 ns semi-isotropic membrane NPT equilibration & 1 ns pilot qualification under O6 GPU NPT | O6, O7 |
| **O10 — v1.0 Product & Release Packaging** | Unified production CLI workflows (Amber + PME + NPT + `.gckpt`), versioned release binaries, hosted CI green gate, and `docs/study-readiness` final go/no-go packet | O8, O9 |
