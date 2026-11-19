# Phase 2 development closeout decision — 19 November 2026

**Decision: Phase 2 development complete; validation deferred.** The user
approved the [narrow development closeout proposal](phase-02-development-closeout-proposal-20261119.md)
after directing that independent review, further scientific validation and
further automated VERS runs be tabled. This decision applies to the development
scope below. It does not assert that the original scientific acceptance gates
passed, record an `ACCEPTED` QC verdict, or authorize study production.

## Scope and evidence

The development candidate is the exact source bundle used by the completed
moving pure-POPC GPU pilot. Its bundle manifest SHA-256 is
`54a1a2692a3c80dca931486bf28c0a0dfa96cc412622670f4b9d96565e9dba3e`.
Its baseline Git revision was `08d7ff361fb42d30dc3d725964c6b651f31e1d57`,
with additional dirty and untracked content captured in that bundle. The Git
revision alone does not identify the tested candidate. The cloud-built pilot
executable SHA-256 was
`16e09eb3dc8a1dcd2c465e31bf137cf6851765466560f7b182031f24d8ce99ab`.

The scoped route is 1 fs velocity-Verlet with hydrogen-bond constraints,
seeded CSVR, experimental semi-isotropic molecular Monte Carlo pressure
proposals every four steps, PME and four Rayon threads. The
[pilot report](phase-02-gpu-pilot-20261119-completed.md) records its settings,
1,000-step GPU run, eight-step replay, measurements and limitations. This is a
development candidate; it is not a production backend or parameter selection.

The recorded automated VERS checks passed for that pinned source, while the
overall VERS verdict and QC decision remained `BLOCKED` on independent review
and the broader acceptance evidence. This user-approved development closeout
does not alter those recorded verdicts. Later documentation edits are outside
the tested source snapshot. The earlier timed-out GPU attempt and its
[partial result](phase-02-gpu-pilot-20261119.md) remain part of the record.

## Retention and follow-up

The current retained copies are:

- The account's private Hugging Face `jobs-artifacts` bucket, input prefix
  `gumol-phase2-gpu-pilot-bundle-20261119-v4-fb7f9b98` and output prefix
  `gumol-phase2-hf-pilot-output-20261119-v4-03c44a3e`.
- The private local ignored directory
  `dev_archive/generated/phase2-hf-pressure-pilot-20261119-v2/`, including
  `source-bundle/`, the retrieved output, the bundle manifest, VERS report,
  QC assessment and local audits. At closeout, all 2,389 bundled files and
  the 40 watchdog-listed and 34 pilot-listed output files matched their hashes.

These copies do not establish a permanent, independently verified archive.
Long-term retention ownership, account lifecycle and an independent recovery
copy remain follow-up decisions for the project owner. No archive or external
publication was created by this closeout.

Independent application review, further scientific validation and further
automated VERS runs are deferred. The project owner will decide when to resume
them and how to select the independent reviewer; no date or reviewer is
assigned. The original scientific acceptance criteria remain open. They
include applicable force-field and study-model coverage, longer restart and
ensemble checks, membrane equilibration and physical observables.

The earlier 2 fs branched-constraint and legacy pressure-feedback failures
remain unresolved and outside the selected development scope. WALP GPU
qualification and complete SOD3/CXCR4 model paths also remain open. This
decision neither qualifies those paths nor claims the application prevents
users from selecting them. The completed development milestone must not be
used as a production-readiness or scientific-validity claim.
