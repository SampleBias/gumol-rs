# Proposed Phase 2 development closeout — 19 November 2026

**Historical proposal.** The user subsequently approved this narrow scope;
the [development closeout decision](phase-02-development-closeout-decision-20261119.md)
records the milestone and outstanding follow-up. It does not assert the
original Phase 2 scientific acceptance criteria have passed, select production
settings, or authorize a study run.

## Candidate scope

Use the source bundle from the completed moving pure-POPC GPU pilot as the
development candidate. That bundle's SHA-256 is
`54a1a2692a3c80dca931486bf28c0a0dfa96cc412622670f4b9d96565e9dba3e`;
its baseline Git revision is `08d7ff361fb42d30dc3d725964c6b651f31e1d57`, but
it included dirty and untracked files. The bundle manifest, rather than that
revision alone, identifies its contents. The cloud-built pilot executable
SHA-256 was `16e09eb3dc8a1dcd2c465e31bf137cf6851765466560f7b182031f24d8ce99ab`.

The measured route used a 1 fs velocity-Verlet integrator with hydrogen-bond
constraints, seeded CSVR, experimental semi-isotropic molecular Monte Carlo,
four-step pressure proposals, PME and four Rayon threads. One RTX PRO 6000
job completed the 1,000-step engineering sample and eight-step replay; the
[result](phase-02-gpu-pilot-20261119-completed.md) states the precise checks,
recorded settings and limitations. This is a development candidate, not a
production backend, hardware or force-field selection.

The exact input bundle and job output were retained in the account's private
Hugging Face `jobs-artifacts` bucket under the input prefix
`gumol-phase2-gpu-pilot-bundle-20261119-v4-fb7f9b98` and output prefix
`gumol-phase2-hf-pilot-output-20261119-v4-03c44a3e`. The retained local copy,
including the bundle manifest and verification reports, is under
`dev_archive/generated/phase2-hf-pressure-pilot-20261119-v2/`. These locations
are not an independently verified durable archive or a guarantee of future
availability.

## Coverage and unresolved work

- The candidate has automated development checks and the scoped GPU, CPU and
  reference evidence cited in the pilot report. Automated VERS checks passed
  for the pinned source, while the overall VERS result remains `BLOCKED`.
- The earlier one-thread GPU attempt timed out after 859 steps; its failure and
  partial data remain documented. The four-thread result does not erase it.
- Earlier 2 fs branched-constraint and legacy pressure-feedback failures remain
  unresolved. This proposed development scope uses the 1 fs experimental
  molecular Monte Carlo route; it does not qualify those other paths or claim
  that the application prevents users from selecting them.
- WALP GPU coverage, longer representative restart and ensemble checks,
  physical membrane equilibration and observables, and the completed SOD3 and
  CXCR4 model paths are outside this proposal and remain open.
- Independent application review, further scientific validation and further
  automated VERS runs are deferred by the user. Missing work is not a pass.

## Decisions considered before closing the narrower milestone

The [closeout decision](phase-02-development-closeout-decision-20261119.md)
records the approved scope and current retention locations. Long-term
independent archival and the timing of deferred validation remain open.

1. Confirm whether this one candidate and route are the intended Phase 2
   *development* scope, and record the exclusions above in the closure decision.
2. Decide how to preserve and recover the private bundle, raw outputs and
   reports outside the current machine and account storage lifecycle. Record
   the chosen location and ownership; do not claim an independent archive
   without checking one.
3. Record the owner or future decision for the deferred verification and
   scientific gates, and distinguish their eventual completion from the
   development milestone.

The original scientific gates in the
[Phase 2 closure plan](phase-02-closure-plan.md) remain open under the approved
development scope. No `ACCEPTED` QC or human-testing sign-off is implied.
