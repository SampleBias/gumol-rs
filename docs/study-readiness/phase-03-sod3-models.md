# Phase 3 — SOD3 models and metal-site validation

The zinc reference decision holds all study origins. Two archived hydrated Zn vector pairs cannot meet the joint force criterion. The oxidized-state tensor estimate and prospective reference requirements are recorded in the [model qualification assessment](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/MODEL_QUALIFICATION.md#sod3-zinc-disposition).

On 27 November a replay of the two reduced-parent charge fields found that applying those fields directly to the 104-atom oxidized geometry placed external charges inside the existing 2.5 Å boundary. Reselecting whole residues on that geometry restored the boundary in both cases. An accepted oxidized-state force reference and held-out geometry results remain outstanding. [Oxidized field feasibility](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md#sod3-oxidized-site)

**Development closed on 21 November 2026. Full study gate: no-go.** All four reduced-state SOD3 packages passed the static checks. The OD1 tetramer refit passes all 16 exported GFN2 sites. The two quantum methods still give incompatible zinc forces in the hydrated reference and control with surrounding protein and solvent charges included. Independent scientific review and qualification of the study models are deferred. [Zinc-force results and scope](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/METAL_FOLLOWUP.md) · [Phase index](README.md)

The [intact coordinate panel](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/INTACT_PANEL.md) covers all 888 mature residue positions in each of the four planned constructs. The [study decision record](../STUDY_DECISION_RECORD.md) defines the working panel and unranked control. Phase 3 acceptance still requires a justified chemical state, complete topology and independent validation.

## Development closeout

On 21 November 2026, Codex recorded the user's requested development closeout under the project's [build policy](BUILD_VALIDATION_POLICY.md). Its scope is the four reduced Cu(I)/Zn(II) nonbonded Amber packages for static import, mapping and cross-engine checks. Gumol and OpenMM agreed at the recorded static tolerances in all four boxes. At closeout, rereading the four topologies, initial coordinates and solvent-relaxed restarts reproduced the archived endpoint audit byte for byte, including each file's SHA-256, the 2,624 common backbone atoms and all eight metal indices per box. [Static comparisons](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/SOLVATED_PANEL.md) · [Package identities and endpoint audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/solvated-panel/endpoint-readback.json)

All 60 Phase 3 regression tests passed at the original closeout. On 22 November 2026, a replay at `4b9c9b6` passed all 64 tests, including the four zinc-force follow-up tests, and reproduced the archived endpoint audit byte for byte. Phase 4 CXCR4 development can proceed under its own prerequisites. [Follow-up tests and reproduction commands](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/METAL_FOLLOWUP.md#reproduction) · [Phase 4 scope](phase-04-cxcr4-models.md)

The archived Gumol validation records report `0.1.0-292e2b9`. An incremental build at `4b9c9b6` still reported that version because Cargo watched Git’s symbolic `HEAD` but missed updates to the branch it names. The archived version field alone therefore cannot identify the source revision of the executable used for those comparisons. The topology and coordinate hashes identify the tested inputs. [Archived static comparisons](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/solvated-panel/comparison.json)

Before using SOD3 for a study pilot or to rank candidates, complete the unchecked scientific tasks below. The project owner will select an independent reviewer for the intended oxidation state, zinc reference and resulting parameters. Qualification requires testing the selected model across all 16 metal sites, including R213G chain D and the unranked control, and auditing each final solvated topology. The recorded force limit of 0.005 hartree/bohr and relative curvature limit of 0.20 still apply. [Metal-model results](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/METAL_REPAIR.md)

On 24 November the Phase 6 fixed-cell imaging check identified a separate issue in the four original solvent-relaxed packages. The Cys107–Cys189 S–S bonds in chains B and C measure 2.604 Å and 2.513 Å, respectively. Both exceed the declared 2.5 Å reconstruction bound. These source coordinates require geometry review before the Phase 6 reader can accept them. [Per-model Amber atom indices, bond lengths and input digests](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/sod3-imaging-reference.json)

## Development progress

- [x] Preserve the previously pinned 2JLP and P08294 source bytes in the
  project evidence tree and check the four planned sequence designs and all
  observed chains. The [audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/README.md)
  records hashes, all mutation mappings, sequence discrepancies and gaps.
  This completes a source-sequence audit, not a complete model or the broader
  source, cleavage, assembly and independent model-audit tasks below.
- [x] Select the published 2JLP asymmetric-unit placement for the working
  crystal core and distinguish it from the two dimers in the pinned PISA export.
  Build and screen the canonical reference template and map the four intact
  targets and two processed alternatives onto it. The
  [20 November build record](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/WORKING_REFERENCE.md)
  identifies each modeled residue, rejected transfer and remaining gap.
- [x] Build and sequence-check the intact reference, C195S, R213G and unranked N180A/R186A tetramers. Produce a matched 2,624-atom backbone selection, two processed coordinate alternatives, and alternate-specific metal and water coordinate views.
- [x] Compare two terminal builds and all three Cys219 pairings. One A–D/B–C geometry passes the stated steric and local geometry screens. The native pairing and terminal populations remain open.
- [x] Compare all four deposited metal sites with SOD3-specific oxidized and reduced QM/MM coordinates and identify the second Zn–carboxylate oxygen as a parameterization decision. [Build record and reproducible inputs](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/INTACT_PANEL.md)
- [x] Relax eight chain A Cu/Zn first-shell hypotheses across two redox states, two Asp127 starts and two water treatments. Check all mobile-coordinate curvatures for the two dry crystal-start models, compare metal geometry with published SOD3 QM/MM data and measure the effect of second-shell residues on water placement. [Metal-site calculations](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/METAL_CLUSTER.md)
- [x] Build an Asn89 glycan alternative on every subunit of all four intact constructs. Check local ff14SB/GLYCAM parameters and read back the protein selections, glycans, metals and optional waters in all 16 combined coordinate files. Study-specific glycoform and occupancy remain open. [Glycan coordinates and checks](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/ASN89_GLYCAN.md)
- [x] Export complete Amber topology, coordinate and salt/water packages for the reduced-state nonbonded comparator. Map the 2,624 common backbone atoms, donor atoms, Cu and Zn into Amber order in each of the four packages. [Build, selections and static comparisons](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/SOLVATED_PANEL.md)
- [x] Compare Gumol and OpenMM energies and forces on all four complete boxes. All four passed the matched PME thresholds. Relax the solvent with the solute fixed and verify the four separate restarts through Gumol.
- [x] Compare eight second-shell redox/water models and two surrounding charge fields. Fit reduced-site charges and test three Zn–Asp spring choices against held-out quantum forces. The charges passed the spatial interpolation check. All three original distance-only models failed the dry PBE force check and the local-geometry test on all four exports. Study parameter selection remains open. [Results and decision](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/SOLVATED_PANEL.md)
- [x] Establish a lower bound on the original distance-only force errors and check the forces against numerical energy derivatives. Fit metal–donor angular terms on 36 dry GFN2 configurations. All three angular models now pass the original hydrated GFN2 check, four exported chain A checks and six new dry perturbations. OpenMM reproduces the serialized local forces. [Model repair and transfer results](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/METAL_REPAIR.md)
- [x] Extend the frozen angular models to all 16 sites in the four exported tetramers. The OD1 model passes 15 of 16 against GFN2. Both other models pass 12 of 16. All failures occur on chain D zinc. [Per-site force errors](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/metal-cluster/environment/tetramer-transfer.json)
- [x] Refit the reduced OD1 model on dry perturbations of all four reference subunits. Both metals pass at all 16 exported sites and 12 new R213G perturbations against GFN2. Three training geometries exceed the force limit. Both held-out hydrated PBE zinc tests still fail. [Zinc-force follow-up](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/METAL_FOLLOWUP.md)
- [x] Refit to dry PBE metal forces and a displaced-Zn PBE response. Compare the frozen models with two held-out, matched hydrated PBE/GFN2 calculations. Any one Zn force has a worst-method error of at least 0.011303 hartree/bohr in the reference and 0.006043 in the control. Both exceed 0.005. [Matched-site force evidence](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/metal-cluster/environment/pbe-transfer.json)
- [x] Repeat the matched hydrated comparison with external charges. The minimum possible worst zinc error is 0.011180 hartree/bohr in the reference and 0.005739 in the control. The PBE-corrected OD1 passes both embedded PBE zinc tests and misses copper in the control. An independent MP2 directional check favors PBE on the small dry zinc site at two basis sizes. The intended oxidized study state still requires a justified reference and validation. [Embedded and independent quantum calculations](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/METAL_FOLLOWUP.md)
- [x] Inspect pairwise contacts in the deposited asymmetric unit with two
  alternate-coordinate selections, and cross-check the calculations using a
  separate scalar implementation. The [contact audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/ASSEMBLY_CONTACT_AUDIT.md)
  shows cross-dimer proximity but does not identify the biological assembly,
  validate a full-length model, or resolve the separate PISA representations.
- [x] Generate the four sequence-only working targets, build an incomplete
  canonicalized protein-only reference-core inspection scaffold, and add a
  narrow sequence and heavy-atom-name checker for future builds. The
  [preparation record](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/MODEL_PREPARATION.md)
  records transformations, source hashes, validation and limitations. The
  scaffold is missing termini, metals and topology and fails the complete
  sequence check; no tetramer or chemistry acceptance is implied.

## Tasks

- [x] Pin 2JLP and P08294 and specify the working structural model. The intact panel uses mature positions 1–222, the canonical Ala40 background and four chains in the asymmetric-unit placement. Modeled termini, the PISA dimers, alternative Cys219 pairings and two processed endpoints are documented. The biological populations of these states remain uncertain. [Coordinate builds and alternatives](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/INTACT_PANEL.md)
- [x] Define the common Ala40 background, C195S and R213G variants, and N180A/R186A control for the intact working panel. Verify the four sequences and chain/residue numbering through the coordinate builds and Amber conversion. A separate reader recovers every 222-residue sequence from raw Amber fields, assigns chains using deposited coordinates, and validates the endpoint indices in each box and its solvent-relaxed restart. Repeat this audit when chemistry or topology changes. [Final Amber endpoint readback](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/solvated-panel/endpoint-readback.json)
- [ ] Decide protonation, disulfides, glycoform or a justified omission,
  coordination, solvent and alternative plausible model states.
- [ ] Specify and review Cu/Zn oxidation and spin states, donor atoms,
  bridging histidine, protonation, coordination water and net charges for each
  relevant construct, including the control.
- [ ] Derive or justify SOD3-specific metal-site parameters using an approved
  method and documented reference data; do not assume SOD1 parameters transfer.
- [ ] Independently validate parameter completeness, energies/forces and metal
  geometry against the approved references and prospective tolerances; check
  the SOD3-specific sites and control separately.
- [ ] Generate complete solvent/ion/topology and coordinate inputs for every
  approved construct. Audit atom names, bonds, metal coordination, charges,
  steric contacts and consistent force-field choices; record tools and hashes.
- [ ] Produce selection and residue maps for the endpoints and evaluate model
  uncertainty and any sensitive alternative assemblies or flexible regions.

## Acceptance gate

- [ ] Every planned SOD3 construct has reproducible, complete, independently
  audited inputs and traceable sequence, parameter and selection provenance.
- [x] Document the chemistry and derivation of the models tested, their independent numerical comparisons, assumptions and deviations for later scientific validation. The force limits, failed fits, matched electronic references and source hashes are recorded. Selection and validation of a study force field remain open. [Decision and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/METAL_REPAIR.md)

**Evidence / decision links:** [Source and panel sequence audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/README.md)
and [machine-readable result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/sequence-panel-audit.json);
[asymmetric-unit contact audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/ASSEMBLY_CONTACT_AUDIT.md).
See also the [model-preparation record](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/MODEL_PREPARATION.md).

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Open work:** Terminal-state populations and interchain disulfide assignment,
study-specific processing and glycosylation, a transferable Cu/Zn model, full
inputs using the selected chemistry, and independent scientific validation.
