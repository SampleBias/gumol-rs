# SOD3/CXCR4 study readiness plan

**Phase 1 planning and local development through Phase 7 are complete.** Phase 7 local engineering closed on 25 November 2026. Zero of 16 scientific pilots qualify, the resource budget awaits acceptance, and Phase 8 remains at no-go. The 26 November qualification work repaired the static SOD3 disulfides, verified the CXCR4 reference pressure proposals and audited all 2,000 steps of the 303.15 K reference heating run. [Qualification evidence](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md) · Independent review is deferred. [Phase 7 closeout](../../research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/LOCAL_CLOSEOUT.md)

The approved plan covers
the work needed to become ready to begin the study's production runs. Approval
does not authorize production or claim that a scientific gate has passed; the
final production launch still requires the explicit go decision in Phase 8.
The [build and independent-validation policy](BUILD_VALIDATION_POLICY.md)
defers reviewer selection throughout the build and schedules independent
application validation for after the application is complete. It supersedes
earlier reviewer-timing requirements in historical planning drafts.

## Where we are

The [four-construct manuscript amendment](manuscript-amendment-v1.md) contains the proposed paper text, audited matrix, synthetic analysis rehearsal and costed next CXCR4 check. It is available for scientific review.

On 28 November, native Gumol passed the two-state reference CXCR4 force and relative-energy check on the RTX PRO 6000. The 20 ps benchmark with a fresh-process restart completed on 29 November at 0.04453 ns/day including recovery. Four 1 ns reference pilots project to about $5,928 at that rate, before membrane equilibration. [Force and energy measurements](../../research-results/20261030-sod3-cxcr4/gates/20261128/native-cxcr4/README.md) · [Benchmark execution record](../../research-results/20261030-sod3-cxcr4/gates/20261128/reference-throughput/run-status.json) · [Measured pilot estimate and preliminary equilibration scenario](../../research-results/20261030-sod3-cxcr4/gates/20261128/reference-throughput/README.md)

Both conditioned E343K preparations passed native atom, constraint and input identity checks. The two reference checkpoint comparisons reproduced from the archived force arrays. Variant-specific endpoint force agreement remains open. [E343K readiness and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261128/prepared-endpoints/README.md)

The engine, CLI and small controlled-run and offline-analysis diagnostics exist.
The older isolated Amber diagnostic has a 128-atom and 10,000-step limit. Phase 5 adds a separate segmented study engineering runner with constrained checkpoint recovery.
Qualification of the study models, the production-scale workflow, scientific validation,
reviewed endpoint protocol and pilots remain open. No study production results
or candidate rankings are claimed.

The [study decision record](../STUDY_DECISION_RECORD.md) contains the approved
working direction; the [gate ledger](../FINAL_PUSH_GATE_LEDGER.md) records
existing evidence and open issues. The [draft panel](../../examples/study_panel_draft.toml)
is not runnable production input. Its working scope is eight constructs, two
temperatures, five seeds and 20 ns per screen: 80 trajectories and 1,600 ns,
excluding preparation and extensions. These are working choices to review and
freeze, not proof of adequate sampling. The [Phase 1 working protocol](phase-01-working-protocol-v0.2.md)
proposes that a 100 ns lead run includes its 20 ns screen; the [v0.3 criteria](phase-01-criteria-proposal-v0.3.md)
and its [user approval](phase-01-approval-v0.3.md) set a provisional selection
rule. Scientific review and production validation remain open.

The [Phase 2 development closeout](phase-02-development-closeout-decision-20261119.md)
records the user-approved narrow milestone. The [Phase 2 closure plan](phase-02-closure-plan.md)
retains the original open engine, compute, sampling and physical-validation
gates. The current [local candidate](phase-02-candidate-20261116.md),
[scoped evidence package](phase-02-local-evidence-package-20261116.md) and
[compute assessment](phase-02-compute-assessment-20261116.md) record recent
work and its outstanding limits.

The [19 November GPU pilot](phase-02-gpu-pilot-20261119-completed.md) completed
1,000 moving pressure-coupled POPC steps and its scoped engineering checks
within the one-hour limit. The user has [tabled independent review, further
scientific validation and further automated VERS runs](phase-02-development-deferrals-20261119.md)
and approved the development closeout. Equilibration and the original scientific
acceptance gates remain open.

## Phases and progress

Prior work is evidence to review; it does not automatically complete a gate.
Follow the links for tasks, acceptance criteria and evidence fields.

| Phase | Work | Status | Dependency for acceptance |
| --- | --- | --- | --- |
| [1](phase-01-protocol-and-decisions.md) | Define the study protocol, decisions and review criteria | Planning complete; scientific review deferred | None |
| [2](phase-02-engine-and-reference-validation.md) | Engine development and reference validation | Development complete; independent review and scientific validation deferred | Original scientific and production gates remain open |
| [3](phase-03-sod3-models.md) | Prepare and validate SOD3 models and metal parameters | Development closed. All 16 exported sites pass with the GFN2 refit. Scientific gate no-go on hydrated zinc forces even with protein and solvent charges. Independent review deferred. | Phase 1 and relevant Phase 2 checks |
| [4](phase-04-cxcr4-models.md) | Prepare and validate CXCR4 models and membranes | Local model build closed. All eight starts passed static import, fixed-cell checks, fine-grid comparison and native CPU startup. Reference 41001 passed its bounded 303.15 K heating check. Strict-GPU pressure and restart and study-temperature qualification remain open. Independent review moves to final project QC. | Phase 1 and relevant Phase 2 checks |
| [5](phase-05-execution-and-recovery.md) | Build and validate study-scale execution and recovery | Local development closed. CPU restart and backup recovery passed on water, POPC and full-size CXCR4. All four SOD3 packages passed static staging. Production settings, strict-device recovery, second-machine restoration and independent digest custody remain open. | Phase 1; chosen backend from Phase 2 |
| [6](phase-06-analysis-and-statistics.md) | Freeze and validate analysis, statistics and ranking | Local development closed. Mapped primary and secondary measurements, full-size segment ingestion and synthetic reporting passed local checks. Qualified trajectories, SOD3 geometry and independent scientific review remain open. | Phase 1; topology mappings from Phases 3–4 |
| [7](phase-07-pilots-and-capacity.md) | Run reviewed pilots and establish compute and storage capacity | Local engineering closed. E343D CPU execution, backup readback and restore measured, monitoring rehearsed across restarts, panel trajectory storage projected. Zero of 16 pilots qualify. The sustained reference CXCR4 NVT rate is measured at 310.15 K. Scientific acceptance, sustained NPT timing and budget approval remain open. | Phases 1–6 accepted for pilot scope |
| [8](phase-08-production-readiness.md) | Freeze inputs, review every gate and record the go/no-go | Application testing preparation underway. Production decision remains no-go. | Phases 1–7 accepted for production release |

After Phase 1 establishes the decisions and test criteria, engine validation,
model preparation, execution and analysis development can proceed in parallel
where their inputs are available. Phase acceptance still depends on the
prerequisites above. Pilot use is limited to its approved purpose and is not
candidate production or ranking. A material change to a frozen choice can
reopen dependent work.

## How to track work

- Each unchecked task is open. Check it only when the work is complete and
  its evidence, revision, date and responsible author are recorded in that phase file or
  a linked durable record. Do not mark a phase accepted because a task was
  attempted, skipped or passed only on a toy example.
- Record blockers and failed results as well as passes. Set numerical
  tolerances, reference datasets, pilot stop rules and statistical decisions
  prospectively and document their basis and approval.
- The phase owner updates the status and evidence links. Reviewer selection is
  deferred throughout the build, and independent application validation will
  occur after the application is complete. Record those results separately;
  do not treat development completion as proof of scientific validity.
- If Gumol cannot satisfy a required gate, document the limitation and a
  candidate route, with independent validation and explicit scientific and
  user approval before substituting another backend or changing study scope.
  Do not mark the original capability as validated by an alternative.
- Record files and hashes in the agreed durable store, not only `/tmp` or
  locally ignored inputs. Hashes check file consistency; they do not by
  themselves authenticate the producer or prove scientific validity.

**Ready to begin production** means every applicable task and acceptance gate
in Phases 1–8 has evidence and the required decisions, the production inputs and
protocol are frozen, and the final go/no-go has been recorded. A plan approval
alone does not satisfy those conditions.
