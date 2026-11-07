# Phase 1 — Study protocol and decisions

**Status:** Planning complete; reviewer selection deferred throughout the build · **Depends on:** none · [Phase index](README.md)

Turn the existing working direction into reviewable decisions and prospective
criteria. Preliminary preparation can continue, but do not examine candidate
production outcomes or freeze thresholds after seeing them.

## Draft work completed under delegation — 07 Nov 2026

The user approved the phase plan and delegated routine project decisions.

- [x] Check the source manuscript and existing decisions; draft the study
  question, working panel, conditions, pilot and lead-extension accounting.
- [x] Create a reproducible pilot/screen matrix and check its labels and seeds.
- [x] Draft the primary contrast, sampling grid, stop rules, criteria register
  and change-control procedure; check the draft arithmetic on synthetic values.
- [x] Prepare a review packet identifying reference comparisons, proposed
  engineering screens and the outstanding reviewer decisions.
- [x] Prepare a concrete [v0.3 physical and statistical criteria proposal](phase-01-criteria-proposal-v0.3.md)
  for the user's decision, and check its example arithmetic and seed labels.

Evidence: [working protocol v0.2](phase-01-working-protocol-v0.2.md),
[criteria register v0.2](phase-01-criteria-register-v0.2.md),
[review packet](phase-01-review-packet-v0.2.md),
[change control](phase-01-change-control-v0.2.md),
[matrix](study-matrix-v0.1.csv), [v0.2 arithmetic checks](check_phase_01.py)
and [v0.3 arithmetic checks](check_phase_01_v03.py).
These checked items record drafting and local consistency work, not independent
scientific review or a frozen production protocol. No new simulation, pilot
or candidate outcome was run.

The user subsequently deferred reviewer selection and approved the
[v0.3 criteria proposal](phase-01-criteria-proposal-v0.3.md). The
[approval record](phase-01-approval-v0.3.md) identifies the exact approved
bytes and scope. This completes Phase 1 **planning**, not scientific
validation. The later [build policy](BUILD_VALIDATION_POLICY.md) defers reviewer
selection throughout development and calls for independent application
validation after the application is complete.

## Tasks

- [x] Confirm the working biological question, MSC tissue and intended use, protein
  families, comparisons and scope of conclusions. Identify thermal stress as
  a proxy rather than oxidative chemistry or radiation, if retained.
- [x] Review the working eight-construct panel, sequence numbering, controls,
  reference structures and separate within-protein comparisons. Record any
  approved changes and how they affect later work.
- [x] Record working physiological and stress conditions, solvent and salt, ensembles,
  constraints, temperatures, replica count, screen length, equilibration and
  lead-extension accounting. Exact equilibration and model settings remain
  later gates; five seeds and 20 ns do not prove convergence.
- [x] Define working primary and secondary endpoints, functional regions, controls,
  candidate contrasts, uncertainty targets and candidate-selection intent.
  Specify what structural proxies can and cannot establish biologically.
  Exact atom mappings and independent validation remain Phase 6 work.
- [x] Define scoped prospective acceptance limits and reference methods for import,
  engine physics, model quality, trajectories, observables, sampling and
  pilots, with rationale and a versioned decision record. Model-specific
  limits not set in v0.3 stay open in the appropriate later phase.
- [x] Define the planned pilot scope, stopping rules, deviations, data retention, security,
  independent digest distribution and approval responsibilities. Separate
  exploratory diagnostics from outcomes used for candidate ranking. Storage,
  resource allocation and their operational tests remain open in Phases 5–7.
- [x] Create a versioned protocol and change-control process linking approved
  choices, evidence, owners, unresolved questions and downstream dependencies.

## Deferred from Phase 1

- [ ] Select reviewers when the user chooses. This is deferred throughout the
  build and does not block development milestones; independent application
  validation follows completion under the [build policy](BUILD_VALIDATION_POLICY.md).

## Acceptance gate

- [x] The user approves the v0.3 working criteria and protocol scope;
  unresolved model-dependent decisions have an explicit later blocking gate.
- [x] A change-control record identifies which checks must be repeated when
  models, settings, software, reference methods or thresholds change.
- [x] Record reviewer selection as deferred throughout the build, without
  claiming that independent validation or scientific validation occurred.

**Evidence / decision links:** [Working protocol v0.2](phase-01-working-protocol-v0.2.md),
[build and independent-validation policy](BUILD_VALIDATION_POLICY.md),
[user approval v0.3](phase-01-approval-v0.3.md),
[criteria proposal v0.3](phase-01-criteria-proposal-v0.3.md),
[criteria register v0.2](phase-01-criteria-register-v0.2.md),
[review packet v0.2](phase-01-review-packet-v0.2.md),
[change control v0.2](phase-01-change-control-v0.2.md),
[draft matrix v0.1](study-matrix-v0.1.csv),
[proposal evidence v0.3](phase-01-draft-evidence-v0.3.md),
[draft evidence and checks](phase-01-draft-evidence-v0.2.md),
[earlier draft evidence](phase-01-draft-evidence-v0.1.md),
[existing study decisions](../STUDY_DECISION_RECORD.md).

**Owner and reviewers:** User is the project decision-maker; Codex prepared
the draft under delegation. Human technical, domain and statistics reviewers
and operational owners are not yet named.

**Blockers or deviations:** Reviewer selection is deferred throughout the
build. Model-dependent criteria, pilot/resource decisions, independent
application validation and study-science evidence remain open. No scientific
gate has been accepted and no production launch is authorized.
