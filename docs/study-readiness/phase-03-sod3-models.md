# Phase 3 — SOD3 models and metal-site validation

**Status:** Not started · **Depends on:** Phase 1 and relevant Phase 2 checks · [Phase index](README.md)

The existing structures are inspection scaffolds, not complete validated
production models. The working panel is defined in the
[study decision record](../STUDY_DECISION_RECORD.md); preserve mature/PDB versus
precursor numbering and identify the unranked control.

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

**Evidence / decision links:** Not yet recorded.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Blockers:** SOD3-specific metal parameters, complete models and scientific
validation remain open.
