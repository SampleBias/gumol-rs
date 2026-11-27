# Phase 4 — CXCR4 models and membrane preparation

Version 1 of the receptor-bound membrane stability screen is frozen for engineering use. Both archived E343D temperature controls passed trajectory readback and fall short of its sampling requirement. [Model qualification assessment](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/MODEL_QUALIFICATION.md)

On 27 November the reference 41001 OpenMM CUDA benchmark measured 18.65 and 19.56 ns/day at the two study temperatures. Its mesh alone exceeded the application force tolerance on 8,418 saved-frame components. The finer 512 × 540 × 672 mesh passed that tolerance in OpenMM Reference. On CUDA, mixed precision missed it on 409,842 of 800,895 components and ran at 4.21 and 4.26 ns/day. The double-precision CUDA control missed it on every component. The first isolated double-precision CUDA reads of reciprocal and nonreciprocal forces each passed on the saved frame. The combined read reproduced the anomalous total exactly. Two consecutive reciprocal-only requests in a fresh split context reproduced the failure on the second read at fixed coordinates. The CUDA buffer-clearing byte count cannot represent this double-precision mesh size. Its role in the failure awaits a repaired-build comparison. The candidate remains ineligible for study runs, with zero complete membrane windows. [Backend benchmarks](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md#finer-mesh-on-cuda) · [On-device request-order test](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md#consecutive-cuda-reciprocal-reads)

**Status:** Local model build closed on 23 November 2026. All eight starts completed fixed-cell preparation and CPU startup on 24 November. Scientific acceptance remains open · **Depends on:** Phase 1 and relevant Phase 2 checks · [Phase index](README.md)

On 22 November 2026 the first Phase 4 build produced two matched C-tail starting conformations for each of the reference, R334X, E343K and E343D receptors. All eight retain the observed CXCL12–CXCR4–Gi assembly from 8K3Z. Readback recovered the expected sequences from A25 onward, the four deposited disulfides and the Giα chain break. A provisional membrane frame and 592 transmembrane backbone atom keys are available. [Build record, models and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/README.md)

The second build adds a common 121-residue Giα domain to all eight models. The helical core comes from an open Gi complex, and the two hinges were reconstructed against the fixed 8K3Z ends. Both boundary peptide bonds and all 957 added heavy atoms are checked on readback. The model includes a provisional hinge conformation that needs further assessment. [Giα reconstruction and coordinates](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/GI_DOMAIN.md)

The third build restores all 38 deposition-listed missing atoms in the retained Gi residues and adds Giα’s terminal oxygen. The eight working models now have complete heavy-atom inventories within their represented residue ranges. At that stage the missing mature residues were CXCR4 1–24, Gβ1 Ser2, CXCL12α 63–68 and Gγ2 2–8 and 64–68. That intermediate build retained deposited Met1. [Third-build coordinates, sequence inventory and checks](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/PARTNER_ATOMS.md)

On 23 November 2026 the fourth build completed all five mature chains and exported eight neutral, solvated POPC boxes. Each includes a force-field topology, starting coordinates, per-atom solute mapping, and 592 verified transmembrane backbone indices. Gumol read all eight and reproduced the OpenMM static energy and forces within the declared limits. An early reference endpoint failed at Giα Asp26 CG. After coupled protein and rigid-water relaxation, the saved reference passed the fixed-cell screens. Its largest atom force was 66.88 kJ/mol/nm against a limit of 100 and its largest residue RMS was 23.34 against 25. Gumol completed four fixed-cell CPU steps on that reference. [Current models, chemistry and conditioning](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/MEMBRANE_PREPARATION.md) · [Per-model readback](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/membranes/panel-readback.json)

The 23 November local closeout covered the eight static packages and reference 41001 through CPU startup. On 24 November the remaining seven starts passed the same checks. For both seeds of all four constructs, the archived coordinates passed the unrestrained fixed-cell checks, Gumol and OpenMM agreed at the startup mesh, and Gumol completed four constrained CPU steps at 1 fs. At that closeout, reference heating, strict-GPU pressure and restart tests, and study-temperature membrane qualification were open. The project owner directed that compute stay local and independent review take place during final project QC. [Panel results and replay](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/PANEL_CONDITIONING.md) · [Original reference closeout](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/REFERENCE_STARTUP.md)

On 26 November, reference start 41001 completed the 1 ps ramp and 1 ps hold at a final target of 303.15 K. Local readback verified the archived step history, both endpoint velocities and the intermolecular contact limit. Both saved-state pressure comparisons passed all three axes. The heated state passed both force checks. All 20 original conditioned-state force discrepancies passed the subsequent refinement, including the half-cell translation control. The refined pressure derivatives passed on all three axes with a maximum error of 0.01951 bar. Both study-temperature CPU controls resumed at four steps. Strict-device restart and equilibrated study membranes remain open. [Heating and membrane results](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#conditioned-force-refinement)

On 27 November, E343D 41001 passed all eight pre-heating pressure trials on the finer reference grid. Reference 41001 passed GPU pressure and restart checks at the 310.15 K and 330 K thermostat settings. Each run lasted 0.032 ps. The frozen membrane-stability windows still require longer trajectories. [Verified results and replay procedure](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/MODEL_QUALIFICATION.md#gpu-verification-after-ordered-summation)

## Tasks

- [x] Choose and justify receptor state and structural sources; decide whether
  CXCL12 and Gi are included, and state what an isolated receptor can support.
- [x] Pin source sequences and structures; audit source modifications, common
  canonical background, mutations, numbering, chain identities and termini.
- [x] Define and construct missing segments and flexible tail ensembles with
  recorded methods, alternatives and confidence; verify R334X and E343 variants.
- [x] Decide disulfides, protonation, glycosylation, phosphorylation and other
  chemical modifications, documenting exclusions and their limitations.
- [x] Select and document the POPC composition, orientation, hydration, ions,
  proposed equilibration and semi-isotropic pressure route, and the limitations
  of pure POPC. The acceptance gate below retains the applicable Phase 2 requirements.
- [x] Build complete, consistently parameterized topologies and coordinates
  for every approved construct; audit sequence, atom/bond mapping, charges,
  steric contacts, membrane embedding and conversion provenance.
- [x] Create versioned selections and functional-region maps, including tail
  variants and complex partners; explicitly record absent or unmatched regions.
- [x] Assess plausible model and membrane alternatives, and document the
  sensitivity checks needed before interpreting candidate comparisons.

## Acceptance gate

- [x] Record reproducible inputs for every construct, including force-field, membrane and selection provenance. Verify the eight archived packages and document assumptions and sensitivity checks. [Build record](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/MEMBRANE_PREPARATION.md)
- [x] Pass the unrestrained fixed-cell force and geometry checks on the saved reference, compare fine-grid forces and exercise constrained native CPU startup.
- [x] Complete the same fixed-cell checks on all eight archived membrane starts, including saved-coordinate readback, both fine-grid force screens and native CPU startup. [Per-model results](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/PANEL_CONDITIONING.md)
- [ ] Qualify the route against the applicable Phase 2 gates and on the actual CXCR4 complex. Complete the heating ramp and hold, strict-GPU pressure and checkpoint replay, and evaluate membrane observables at both study temperatures. [Phase 2 pilot scope](phase-02-gpu-pilot-20261119-completed.md)
- [ ] Carry independent input and evidence review into final project QC, as directed by the project owner. The development work can proceed in the meantime.

**Owner** remains unassigned. The modeled termini, Giα hinge, omitted modifications and pure-POPC environment limit scientific interpretation. The preparation record identifies matched alternatives for evaluating them.
