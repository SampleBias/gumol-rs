# Phase 6 — Analysis, statistics and candidate comparison

**Status:** Not started · **Depends on:** Phase 1 and model mappings from Phases 3–4 · [Phase index](README.md)

Small synthetic RMSD/RMSF/Rg comparisons exist; they do not validate all
study-size trajectories, periodic geometries, selections or biological claims.

## Tasks

- [ ] Freeze primary and secondary observables, units, reference frames,
  functional regions, residue/atom mappings and matching rules for each
  construct, including missing residues and unequal sequence lengths.
- [ ] Define periodic and assembly imaging for the chosen cells, partner
  geometry, distance and hydrogen-bond calculations, and solvent-accessible
  area/occlusion. Document the current fixed-orthorhombic and mixed-observable
  limits; do not infer molecular association from an imaging link.
- [ ] Implement or adopt a versioned, provenance-recorded analysis path that
  consumes the chosen production segments, selections and topology at actual
  system sizes; preserve source data, units and time continuity.
- [ ] Independently validate each selected observable and selection on
  representative trajectories against suitable references with predeclared
  tolerances, including boundary crossings, numerical stability, degenerate
  fits, chemical donor/acceptor assignments and trajectory format precision.
- [ ] Define equilibration exclusions, windows, blocks, autocorrelation and
  sampling checks; treat independent trajectories as replicate units, not
  individual correlated frames.
- [ ] Prespecify contrasts, effect sizes, uncertainty intervals, assumptions,
  statistical tests and defensible small-sample fallbacks; define multiple-test
  families and corrections, failed or missing runs and stopping criteria.
- [ ] Freeze ranking criteria, direction, normalization, weights, thresholds,
  controls and sensitivity analyses separately within each protein. Explain
  which conclusions need activity, signaling or other experimental follow-up.
- [ ] Validate aggregation, summaries, statistical calculations and report
  generation against independent examples, including missing data and failures;
  ensure the final tables and figures trace back to verified runs.
- [ ] Set the protocol before viewing comparative candidate outcomes and
  version changes and deviations without overwriting earlier decisions.

## Acceptance gate

- [ ] Each intended endpoint has reviewed selection maps, an independent
  validation result and an explicitly supported coordinate and cell policy.
- [ ] Record the analysis, sampling, uncertainty, missing-data and
  comparison/ranking rules before production candidate outcomes are examined.
  Reviewer selection is deferred throughout the build; independent
  application validation remains a separate later step.

**Evidence / decision links:** Not yet recorded.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Blockers:** Prepared-system mappings, several observable references and the
statistical/ranking protocol remain open.
