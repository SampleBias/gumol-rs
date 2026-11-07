# Phase 1 prospective criteria register — v0.2

**Status: draft; independent review and scientific thresholds outstanding.**
Read with the [working protocol](phase-01-working-protocol-v0.2.md). Criteria
are fixed *before the specific future comparison or pilot is run*. [Version 0.1](phase-01-criteria-register-v0.1.md) is retained. See the
[review packet](phase-01-review-packet-v0.2.md) for specific proposed
engineering screens and their unapproved limits. A tolerance
used for a prior software fixture is not a production-model tolerance. A
failed or unavailable check remains open; document and review deviations.

| Area | Working acceptance rule | Remaining work / evidence |
| --- | --- | --- |
| Model identities | All planned construct identities, sequences, atom maps, intended mutations, partners, topology references and input hashes must agree with their approved version. Missing inputs or an unexplained mismatch is a failure. | Audit each completed model and conversion; require model-review sign-off. |
| Force-field import | Every intended term, 1–4 pair/exclusion, unit, constraint, charge and metal definition must be accounted for; unmatched terms or unexplained warnings block the affected model. | Predeclare reference configurations and scientifically reviewed energy/force tolerances; comparisons remain open. |
| Engine and cell physics | All selected algorithm/backend configurations must pass documented independent comparisons; non-finite values, unsupported geometry, silent fallback when GPU is required, or unreported discrepancies fail the applicable check. | Set domain-specific energy, force, integration, pressure and membrane-observable tolerances before running representative tests. Existing one-step and static checks are not enough. |
| Observables | Selected metrics, units, times, atom order and selections must agree with independent references within a predeclared tolerance; missing, duplicated, non-finite or unsupported frames/metrics fail. | Agree per-observable and format-dependent thresholds on study-representative systems, including RMSD/RMSF/Rg, distances, H bonds and SASA. |
| Diagnostic-only legacy fixtures | Retain each original protocol and threshold: for example, the four-atom recorded TRR check used `2e-4` Å for RMSD/RMSF/Rg and `1e-8` ps for frame time; the separate GRO comparison used `0.02` Å for observables. | These are historical synthetic fixture limits, not new protein, sampling or biological acceptance criteria. [TRR protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/TRR_REFERENCE_PROTOCOL.md); [GRO protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/REPRESENTATIVE_PROTOCOL.md). |
| Run and recovery | Every attempt needs a unique identity and actual seed/settings record. In the declared test matrix, missing required state, corrupted output, failed sync or incomplete status must never be reported as successful; retries must not overwrite prior attempts. | Define the production backend and all checkpoint state. Prespecify exact equality where deterministic, otherwise justified numerical/statistical limits; verify on selected hardware and storage. |
| Trust and storage | An independently retained identity record must match the exact files checked; a missing or mismatched pin fails verification. State writer control and storage assumptions explicitly. | Establish access-controlled durable storage, independent digest distribution and restore tests. Digests do not authenticate execution or exclude changes between checks. |
| Pilot safety and integrity | Stop the affected attempt for a non-finite state/required observable, constraint failure, incompatible inputs, invalid seed use, corrupted/missing required output, unsupported cell, unrecoverable segment/checkpoint inconsistency or I/O error. Keep failed artifacts and status. | Qualified reviewers must set physical, temperature/pressure, membrane, metal, structural, equilibration and sampling limits before the pilot. These values are **open**, not zero by default. |
| Statistical precision and inference | Use independent replicas, retain all outcomes, report estimates and uncertainty, and do not treat frames or unreviewed assumptions as independent evidence. The working primary family-wise plan is in the protocol. | A statistician must predeclare valid small-sample inference, precision/effect-size targets, missing-run treatment, sampling tests, weights and lead rules. No numerical biological threshold is currently approved. |
| Resource readiness | Do not launch an unbudgeted pilot or production study; output, storage, recovery overhead, backups, compute, people and cost require a measured estimate and decision. | Benchmark the actual prepared systems and target host; secure resources and record owner and user decision. |

## Prior evidence and reference-selection rules

- Existing scientific gate status and warnings are in the [gate ledger](../FINAL_PUSH_GATE_LEDGER.md);
  old results retain their original protocol and are not relabeled as passes
  for new criteria.
- Before a new test, record the reference implementation, independent input
  preparation, exact settings, precision, fixture and tolerances; check the
  reference result itself for non-finite data or unsupported behavior.
- Proposed numerical values without domain justification, thresholds chosen
  after seeing a comparison, a skipped GPU run, and a matching checksum made
  by the same untrusted producer do not close a scientific gate.
- Record reviewer identity, decision date, evidence links, source revision,
  commands and artifact retention. Any material change to the approved
  configuration reopens affected checks under versioned change control.
