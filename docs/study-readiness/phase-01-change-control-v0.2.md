# Phase 1 change control — v0.2

**Status: working procedure; reviewer and operational owners unassigned.**
Keep every prior protocol, matrix, test protocol, result and review decision.
A new version records the author, date, reason, exact change, old/new artifact
identities, whether results were already visible, affected tasks, decisions,
required reviewers and a no-go/approval disposition. Do not amend historical
files in place to make them look as though a later criterion existed earlier.

| Change | Minimum checks to reopen |
| --- | --- |
| Question, intended use, panel, conditions or candidate roles | Protocol, model and sequence maps, analysis contrasts and multiplicity, matrix/seeds, pilots, resource estimate and readiness review. |
| Structures, partners, protonation, metals, glycoforms, membrane or parameters | Model-specific review and identity/chemistry audits, force-field import and independent engine comparisons, selections, pilots and affected cost estimates. |
| Integrator, timestep, constraints, thermostat/barostat, cell or electrostatics | Engine and pressure/ensemble validation, seed semantics, recovery and output timing, analyses, pilots, performance and storage estimates. |
| Engine build, precision, GPU/CPU backend, libraries or hardware | Reference comparisons and numerical tolerances, deterministic or statistical restart criteria, output formats, actual GPU/fallback checks and representative benchmarks. |
| Seed derivation or replica count | A new matrix; retain old allocated values and attempts, document any changed seeds and collision handling, recheck backend support, statistical design, pilots and resource requirements. |
| Trajectory cadence, coordinate representation, selection or metric | Frame/time integrity, units and format tolerance, imaging/cell policies, independently checked observable values, analysis windows, storage and any affected pilot. |
| Acceptance threshold, reference, inference, ranking or missing-data policy | Record who proposed the change, whether relevant results had been seen and why; obtain appropriate independent review before evaluating new held-out data. Preserve any failed prior outcome. |
| Checkpoint format, storage service, permissions or concurrent-writer policy | Recovery/segment, failure injection, data integrity and backup/restore checks on the new deployment; update trust boundaries and operational ownership. |
| Pilot stop rule, budget, allocation or production scope | Pilot authorization and prospective criteria, affected resource and readiness gates; explicit production go remains a separate decision. |

Record a change using the following fields:

```text
Change ID / date / author:
Previous version and artifact hashes:
Proposed version and artifact hashes:
Reason, exact change, and whether related results were visible:
Affected gates, data, workflows and resource estimate:
Checks to repeat and proposed predeclared criteria:
Technical, scientific and operational reviewers / decisions / dates:
User decision when required by the approved plan:
Disposition: draft | rejected | approved for specified scope | superseded
Evidence and durable storage locations:
```

For this phase, v0.2 preserves v0.1, fixes an ambiguous frame-boundary
requirement by specifying a proposed 10 ps grid, and adds an explicit review
packet and synthetic arithmetic checks. These are draft decisions, not
retroactive pilot results or scientific approval. The unchanged v0.1 matrix
continues to supply the planned pilot and screen seed labels; any change to
its order or allocation requires a new matrix version and a recorded audit.
