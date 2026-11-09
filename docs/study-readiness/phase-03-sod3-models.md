# Phase 3 — SOD3 models and metal-site validation

**Status:** In progress; source and panel sequence audit started · **Depends on:** Phase 1 and relevant Phase 2 checks · [Phase index](README.md)

The existing structures are inspection scaffolds, not complete validated
production models. The working panel is defined in the
[study decision record](../STUDY_DECISION_RECORD.md); preserve mature/PDB versus
precursor numbering and identify the unranked control.

## Development progress

- [x] Preserve the previously pinned 2JLP and P08294 source bytes in the
  project evidence tree and check the four planned sequence designs and all
  observed chains. The [audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/README.md)
  records hashes, all mutation mappings, sequence discrepancies and gaps.
  This completes a source-sequence audit, not a complete model or the broader
  source, cleavage, assembly and independent model-audit tasks below.
- [ ] Resolve the full-length tetramer placement. 2JLP has four deposited
  chains but lists two separate PISA dimers; do not assume that the deposited
  four-chain arrangement establishes the desired biological tetramer.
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

**Blockers:** Biological tetramer placement, processed termini, SOD3-specific
metal parameters, complete models and scientific validation remain open.
