# Phase 4 — CXCR4 models and membrane preparation

**Status:** In development · **Depends on:** Phase 1 and relevant Phase 2 checks · [Phase index](README.md)

On 22 November 2026 the first Phase 4 build produced two matched C-tail starting conformations for each of the reference, R334X, E343K and E343D receptors. All eight retain the observed CXCL12–CXCR4–Gi assembly from 8K3Z. Readback recovered the expected sequences from A25 onward, the four deposited disulfides and the Giα chain break. A provisional membrane frame and 592 transmembrane backbone atom keys are available. [Build record, models and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/README.md)

The second build adds a common 121-residue Giα domain to all eight models. The helical core comes from an open Gi complex, and the two hinges were reconstructed against the fixed 8K3Z ends. Both boundary peptide bonds and all 957 added heavy atoms are checked on readback. The model includes a provisional hinge conformation that needs further assessment. [Giα reconstruction and coordinates](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/GI_DOMAIN.md)

The immediate structural work is the receptor N-terminus and the missing terminal regions and atoms of the partners. The experimental Giα construct also differs from the deposited identities at two positions. Chemistry and bilayer preparation depend on these choices. Phase 2's POPC pilot establishes a short engineering check for its own system. The CXCR4 complex still needs its own membrane and parameter validation.

## Tasks

- [x] Choose and justify receptor state and structural sources; decide whether
  CXCL12 and Gi are included, and state what an isolated receptor can support.
- [ ] Pin source sequences and structures; audit source modifications, common
  canonical background, mutations, numbering, chain identities and termini.
- [ ] Define and construct missing segments and flexible tail ensembles with
  recorded methods, alternatives and confidence; verify R334X and E343 variants.
- [ ] Decide disulfides, protonation, glycosylation, phosphorylation and other
  chemical modifications, documenting exclusions and their limitations.
- [ ] Select the membrane composition and orientation, hydration, ions,
  equilibration and pressure-coupling route; justify simplifications such as
  POPC-only. Use a route that has passed the applicable Phase 2 gates.
- [ ] Build complete, consistently parameterized topologies and coordinates
  for every approved construct; audit sequence, atom/bond mapping, charges,
  steric contacts, membrane embedding and conversion provenance.
- [x] Create versioned selections and functional-region maps, including tail
  variants and complex partners; explicitly record absent or unmatched regions.
- [ ] Assess plausible model and membrane alternatives, and document the
  sensitivity checks needed before interpreting candidate comparisons.

## Acceptance gate

- [ ] Every CXCR4 construct has complete, reproducible and independently
  audited inputs with force-field, membrane and selection provenance.
- [ ] Document evidence for the selected state, partners, uncertain regions,
  preparation and applicable membrane validation. Reviewer selection is
  deferred throughout the build; unvalidated assumptions remain open.

**Evidence** · [Scaffold, chain and frame manifest](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/scaffold/manifest.json) · [Eight-model coordinate audit](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/coordinate-audit.json)

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Open scientific gates** include missing-region modeling, partner chemistry, PTMs, lipid embedding, parameterized topology checks and membrane validation. Recheck the versioned selections against each future topology.
