# Phase 2 continuation: other machine handoff

The 9 Nov Phase 2 build's generated continuation data and reference environment
are on another device, unavailable in this workspace. Revisit them when that
device is accessible. The committed `running` and `queued` records describe
their state at the recorded time; they do not establish their current state.

1. Inspect whether the original supervisors and child runs have finished. Keep
   their actual exits, resource records, failures and partial outputs. Avoid
   starting duplicate attempts while they are still active.
2. Recover the complete `dev_archive/generated/phase2-build` tree, including
   source snapshots, inputs, manifests, histories and raw time series. At a
   minimum inspect `ensemble-reference96-extension-4`, `popc-heating-1`,
   `walp-heating-1` and `full-membrane-pressure-1`, plus any native-water
   attempts, dependencies and successor output directories named by their
   manifests or supervisors. Copy completed artifacts with hashes; do not
   treat a hash alone as a backup.
3. Collect the six longer water cases against the frozen numerical, sampling,
   stationarity and confidence-interval criteria. Preserve the rejected 64³
   reference and its excluded partial samples. Do not interpret completed
   trajectories as a pass without their full assessment.
4. Collect both heating outcomes and, if actually executed, all four
   minimized/heated membrane pressure comparisons. Record missing, interrupted
   or failed cases as such. Heating alone does not establish equilibration.
5. Record and reproduce the reference environment: the engineering profile
   specifies OpenMM 8.6.1, ParmEd 4.3.1, NumPy 2.5.4 and double-precision
   GROMACS 2024.5. Capture exact paths, versions, device use and source hashes;
   verify they match the relevant attempt rather than assuming availability.
   A separate local Python environment with the pinned three Python packages
   now exists under `dev_archive/generated/phase2-local-reference-env`;
   an archived double-precision GROMACS binary has also been run locally with
   current system libraries. The other machine's environment remains separate.
6. Reconcile the recovered outcomes with the [Phase 2 inventory](phase-02-remaining-work.md)
   and retain both old failures and later results. The local
   [momentum investigation](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MOMENTUM_OBSERVATION_RESULT.md)
   uses a different earlier water fixture and does not replace these runs.

The committed [continuation summary](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/continuation-summary.json)
and [pressure status](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/pressure-continuation-status.json)
identify the last recorded evidence and source lock. Long physical benchmarks
remain subject to their applicable scientific and resource decisions.

The local replacement work also writes raw evidence under ignored
`dev_archive/generated/phase2-local-*`, `phase2-momentum-*`,
`phase2-ensemble-*` and `phase2-internal-ensemble-*` directories. The
tracked result notes identify individual manifests and
hashes. Preserve or copy those directories separately before changing
machines; committing the reports alone does not transfer the raw evidence or
the local reference environment. Keep local and recovered runs distinct
until their inputs, protocols and outcomes have been checked.
