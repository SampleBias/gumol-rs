# Phase 8 — Production readiness and go/no-go

**Preparation underway since 26 November 2026.** Production acceptance depends on Phases 1–7. [Phase index](README.md)

This is the final review before starting the study's production screen. A
checkmark is supported by a durable evidence link and a recorded decision;
there is no automatic readiness claim based solely on a completed checklist.

## Tasks

- [ ] Audit every Phase 1–7 task and acceptance gate, including scientific
  reviews, failures, deviations and any approved alternative routes. Reopen
  affected phases if a dependency, input, method or threshold has changed.
- [ ] Freeze the approved protocol, construct/condition matrix, controls,
  replica seeds, screen duration, lead-extension accounting and selection
  rule; confirm all intended input and selection paths exist and are valid.
- [ ] Freeze and independently record identities of model inputs, parameters,
  engine build and settings, execution/analysis tools, reference environments,
  output plans and selected hardware; ensure the evidence can be retrieved.
- [ ] Confirm reviewed end-to-end pilot, checkpoint/restart, integrity,
  backup/restore and resource evidence applies to these exact settings and
  that the required storage and compute allocation is available.
- [ ] Confirm the analysis and statistical protocol, thresholds, uncertainty,
  failure handling, multiple-testing and candidate-ranking rules were reviewed
  and fixed before candidate production outcomes are examined.
- [ ] Produce a readiness packet listing accepted evidence, validation methods
  and dates, open limitations, approved deviations, ownership, escalation and
  operational stop criteria. State what the study can and cannot conclude.
- [ ] After the application is complete, conduct and record independent
  application validation according to the [build policy](BUILD_VALIDATION_POLICY.md).
  Record how it was performed and any failures or limitations; do not claim it
  happened before it does. Reviewer selection remains deferred to the user.
- [ ] Confirm the applicable scientific and technical evidence gates are met.
  A failed, skipped, unsupported or unvalidated gate is a no-go.
- [ ] Present the readiness packet and resource commitment to the user; record
  the explicit production go/no-go decision before launching the screen.

## Acceptance gate

- [ ] All applicable phases are accepted with evidence and review; the frozen
  production setup and resources match the readiness packet.
- [ ] The user records a production go decision. If the decision is no-go,
  record blockers, owners and the phases to reopen; do not start production.

The [application workflow audit and local test procedure](phase-08-application-audit.md) records the engineering scope and the evidence still needed for a production decision.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Current decision:** No-go — readiness work and review are not complete.
