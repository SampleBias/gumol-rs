# Phase 8 — Production readiness and go/no-go

**Preparation underway since 26 November 2026.** Production acceptance depends on Phases 1–7. [Phase index](README.md)

This is the final review before starting the study's production screen. A
checkmark is supported by a durable evidence link and a recorded decision;
there is no automatic readiness claim based solely on a completed checklist.

## Readiness packet, 26 November 2026

**Production disposition is no-go.** Zero of the 16 planned one-nanosecond pilots qualify. The 80-replica screen and the conditional lead extensions remain pending. The numerical controls below support software development. They supply no comparative study outcome or evidence of therapeutic efficacy. [Pilot and resource record](phase-07-pilots-and-capacity.md)

**27 November update.** The local software handoff is closed. A restored structural measurement traced back through two segments to the pinned water-control origin. Substituted coordinates and a wrong origin digest were rejected. The E343D grid comparison and short reference GPU pressure/restart checks at both temperatures have also passed since the packet below. Model qualification, scientific pilots, capacity and independent final review remain open. [Handoff evidence](phase-08-application-audit.md#local-engineering-rehearsal) · [Model qualification update](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/MODEL_QUALIFICATION.md)

The subsequent OpenMM benchmarks measured CUDA throughput at both temperatures. The original mesh failed the saved-frame comparison in OpenMM Reference. The finer mesh passed the application tolerance in OpenMM Reference and failed it on CUDA in both mixed and double precision. CXCR4 still has zero qualifying membrane windows. Reselecting the SOD3 embedding field cleared the geometry boundary for feasibility work. Both model releases remain on hold. [Model-qualification measurements and limits](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md)

| Evidence and date | Scope established | Open decision and phase to reopen |
| --- | --- | --- |
| [Phase 1 approval, 7 Nov](phase-01-approval-v0.3.md) | The user approved the versioned planning protocol, inference criteria, matrix and random streams. The decision records all three SHA-256 values. | Freeze model-specific limits and equilibration before pilot evaluation. Reopen Phase 1 for a change to any criterion. |
| [Engine closeout, 19 Nov](phase-02-development-closeout-decision-20261119.md) | A moving pure-POPC engineering pilot exercised the recorded build and pressure path. | Qualify the ensemble, settings and backend chosen for the study in Phase 2. |
| [Static SOD3 replay, 26 Nov](phase-08-application-audit.md#conditioned-sod3-readback) | Four prepared coordinate sets passed the disulfide and tetramer readbacks. | Resolve the hydrated zinc-force disagreement in Phase 3. The proposed replacement reference awaits review. |
| [CXCR4 heating, pressure trials and force refinement, 26 Nov](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#conditioned-force-refinement) | Reference 41001 passed the converged eight-trial pressure comparison and the 2,000-step fixed-cell heating check at 303.15 K. The 2 ps state passed the saved-state pressure diagnostic and the pre-heating reference passed the refined force and finite-difference pressure checks. | Qualify membrane properties, pressure and strict-device restart on equilibrated study-temperature inputs. The 11 E343D discrepancies map to four POPC phosphorus atoms and require the larger reference grid. Reopen Phases 2 and 4. |
| [Recovery, 24–25 Nov](phase-07-pilots-and-capacity.md#e343d-checkpoint-and-recovery-costs) and [analysis controls, 24–26 Nov](phase-08-application-audit.md) | Two full-size E343D engineering chains support native readback. A second host restored one chain. Synthetic screen measurements exercise the 20 ns frame grid and reporting. | Verify the released settings, separate custody of the terminal digests and recovery on the intended deployment in Phase 5. Review equilibration, sampling and measurement eligibility in Phase 6. |
| [Capacity measurements and projection, 25–26 Nov](phase-07-pilots-and-capacity.md) | At the planned cadence, one trajectory copy for 16 pilots takes 11,068,713,600 bytes. One copy for the screen takes 1,106,801,280,000 bytes. Short strict-GPU runs have measured timing and recovery evidence. | Obtain sustained rates and allowances for preparation, failures, checkpoints, backup and analysis. The user retains the allocation and budget decision in Phase 7. |

The model, analysis and execution records above identify the development inputs. The production build, hardware, accepted origins and terminal-digest custodian await selection. The Phase 2 development deferral and the approved bounded reference heating job apply only to their recorded scopes. The proposed zinc-reference change and the E343D benchmark remain pending their respective prerequisites. [Development deferrals](phase-02-development-deferrals-20261119.md) · [Qualification and spending decisions](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#resources-and-decision)

Operational and scientific owners remain unassigned. The user selects the independent application reviewer after the build and retains the final production decision. Record the owner, dated evidence and disposition for each open gate before changing that decision. [Build policy](BUILD_VALIDATION_POLICY.md) · [Change-control procedure](phase-01-change-control-v0.2.md)

For a released attempt, stop on failed constraint projection, relative constraint error above `1e-4`, nonfinite state, missing required output, incompatible inputs, corrupted bytes or an unsupported cell. Retain the failed attempt and its inputs. Pause for investigation after two consecutive 50 ps temperature means differ from the target by more than 5 K. A reviewed SOD3 donor distance more than 0.30 Å from its reference for five consecutive 10 ps frames triggers inspection. A changed reference, criterion or backend reopens the affected phases under change control. [Prospective monitoring rules](phase-01-criteria-proposal-v0.3.md)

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
- [x] Produce a readiness packet listing accepted evidence, validation methods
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
