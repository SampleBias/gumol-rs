# Phase 3 — SOD3 models and metal-site validation

**Status:** In progress · Four intact models, glycan alternatives and first-shell metal calculations built; production inputs open · **Depends on:** Phase 1 and relevant Phase 2 checks · [Phase index](README.md)

The [intact coordinate panel](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/INTACT_PANEL.md) covers all 888 mature residue positions in each of the four planned constructs. The [study decision record](../STUDY_DECISION_RECORD.md) defines the working panel and unranked control. Phase 3 acceptance still requires a justified chemical state, complete topology and independent validation.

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

- [ ] Pin sources and sequences; resolve the intended mature sequence,
  cleavage, missing residues, termini and four-chain assembly, and document
  source uncertainties and any modeled regions.
- [ ] Define a common reference background, intended variants and control;
  independently audit sequences, residue/chain numbering and mutation sites
  after each build and format conversion.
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
- [ ] Document the chemistry, parameter derivation, independent comparison
  evidence, assumptions and deviations for later scientific validation.
  Reviewer selection is deferred throughout the build; do not label an
  unvalidated metal model as scientifically accepted.

**Evidence / decision links:** [Source and panel sequence audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/README.md)
and [machine-readable result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/sequence-panel-audit.json);
[asymmetric-unit contact audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/ASSEMBLY_CONTACT_AUDIT.md).
See also the [model-preparation record](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/MODEL_PREPARATION.md).

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Open work:** Terminal-state populations and interchain disulfide assignment,
study-specific processing and glycosylation, Cu/Zn parameters, complete
construct inputs and scientific validation.
