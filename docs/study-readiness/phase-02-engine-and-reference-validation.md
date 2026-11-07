# Phase 2 — Engine and independent reference validation

**Status:** Not started · **Depends on:** Phase 1 criteria for each test · [Phase index](README.md)

Existing unit tests and small diagnostics provide a starting point, not
validation of the prepared proteins, force fields or production settings.

## Tasks

- [ ] Select and version the intended production backend, build features,
  precision, hardware classes and reference engines. Record an independent,
  reproducible environment and reviewed, predeclared tolerances.
- [ ] Audit the exact force-field import and conversions for all planned
  components, including atom mapping, units, exclusions, 1–4 pairs, water,
  bonded and metal terms, electrostatics, dispersion and constraints.
- [ ] Compare energies and force components on multiple representative,
  independent configurations against an independently configured reference;
  investigate warnings and do not reuse shared conversion errors as agreement.
- [ ] Validate the chosen timestep, integrator, thermostats, constraints and
  numerical stability against declared accuracy and conservation criteria,
  including difficult configurations and the intended production ensembles.
- [ ] Resolve constrained-pressure virial, barostat scaling and timing for any
  pressure-coupled constrained stages. Validate the chosen membrane route with
  POPC and WALP23 reference checks and prespecified observables. If a different
  route is proposed, apply the alternative-route rule in the [index](README.md).
- [ ] Validate periodic-cell geometry, imaging and force/neighbor behavior for
  every cell shape and observable actually used, including triclinic cases if
  selected. Reject or avoid unsupported geometries with a reviewed rationale.
- [ ] Test CPU and each intended GPU/PME path separately on the target host,
  including actual device use, fallback, precision and agreement; do not count
  a skipped or CPU fallback test as GPU validation.
- [ ] Record commands, inputs, versions, exact tolerances, results, failures and
  limitations; repeat affected checks after relevant settings or code change.

## Acceptance gate

- [ ] Relevant independent reference comparisons pass their prospective
  criteria for all chosen engines, geometries, ensembles and system types, with
  no unresolved force-field or production-blocking warnings.
- [ ] Record development comparison evidence and unresolved simulation and
  membrane limitations. Reviewer selection is deferred throughout the build;
  independent application validation is performed after completion under the
  [build policy](BUILD_VALIDATION_POLICY.md). An alternative backend requires
  its own validation and an explicit decision; it does not validate Gumol.

**Evidence / decision links:** Not yet recorded.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Blockers:** Constraint virial/timing, membrane validation and force-field
comparison remain open in the [gate ledger](../FINAL_PUSH_GATE_LEDGER.md).
