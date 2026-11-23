# Phase 5 — Study-scale execution, provenance and recovery

**Status:** Open · local CPU engineering build and recovery checks passed, 23 November 2026 · **Depends on:** Phase 1 and the Phase 2 backend choice · [Phase index](README.md)

The local engineering runner expands the Phase 1 pilot and screen matrix and runs constrained Amber systems in restartable CPU segments. A strict GPU path is available in GPU builds. Device qualification remains pending under the local-only direction. The existing 128-atom isolated diagnostic keeps its original contract. [Local execution and recovery contract](phase-05-local-execution.md) · [Development evidence](../../research-results/20261030-sod3-cxcr4/gates/20261123/phase-05-recovery/README.md)

## Tasks

- [x] Specify the study-scale execution contract: matrix expansion, run and
  attempt identities, immutable inputs, command and backend, observables,
  completion states, resource limits and machine-readable failures.
- [ ] Implement or adopt the approved runner for the actual system sizes,
  ensembles, constraints, periodic cells and CPU/GPU paths selected for the
  study; reject unsupported settings rather than silently changing them.
- [x] Bind each local engineering attempt to its actual inputs, complete force-field and runtime
  settings, code/build, environment, hardware, velocity and thermostat seeds,
  schedules, selection definitions and output segment identities.
- [x] Define a practical provenance trust model, independent digest handling,
  storage permissions and writer-control or trusted-snapshot requirements.
  Test file replacement, mutation and change-and-restore under the claimed
  deployment assumptions; do not present hashes or rechecks as authentication
  or an atomic snapshot.
- [ ] Implement and version checkpoint/restart for every selected integrator,
  constraints, thermostat/barostat, random stream, phase-space, clock and
  output state, or document and obtain approval for a separately validated
  operational route that meets the same recovery needs.
- [ ] Compare uninterrupted and restarted trajectories and observables at
  segment boundaries for each relevant backend and control configuration,
  using reviewed exact or numerical/statistical criteria as appropriate.
- [x] Test interruption, partial output, failed writes and syncs, duplicate or
  altered inputs, incomplete checkpoints, retry isolation and multi-segment
  continuity; verify that incomplete work cannot be reported as complete.
- [ ] Demonstrate durable publication, backup and restoration on the actual
  selected filesystem or service under its stated guarantees. Record residual
  limitations and test access to retained artifacts on another machine.
- [ ] Exercise the complete path on realistic-size representative inputs,
  including output provenance and resource monitoring, before the pilots.

## Acceptance gate

- [ ] A separate verification process can reproduce and verify an attempt, its inputs, segments,
  state and reported failures, with independently retained evidence.
- [ ] Reviewed recovery and output-continuity tests pass for the actual
  production configuration; unsupported cases fail safely and stated trust,
  concurrent-writer and storage assumptions are met.

The local implementation binds the component settings, inputs, independent stream assignments, build, runtime, selection file and segment lineage. The exercised profile uses constrained velocity Verlet, seeded CSVR, fixed-cell NVT or semi-isotropic molecular Monte Carlo NPT and order-six PME. The tests cover exact CPU split-versus-uninterrupted comparisons, private snapshots, native resource limits, failure receipts, local backup and restored-input replay. Full study configuration coverage and the original acceptance gates remain open.

The 266,965-atom reference matched its uninterrupted two-step NVT control across a fresh-process restart. The 32,512-atom POPC pressure control matched across two restarts in eight steps, including both outcomes of a volume proposal. All trajectory bytes, samples and terminal checkpoint bytes matched on each system. The local backup and restored chain passed digest verification.

The opt-in 2 fs fixed-cell engineering profile passed at both planned temperatures, 310.15 K and 330 K, on water and pure POPC. It preserved physical time and a 100 fs thermostat relaxation across sparse output and two restarts. A new continuation generated from a restored prefix matched the original final segment in all four cases. The original 1 fs membrane pressure and receptor startup backups also reproduced their terminal segments using the historical worker. Qualification on the production systems at the chosen study settings remains open. [2 fs and retained-input recovery](../../research-results/20261030-sod3-cxcr4/gates/20261123/phase-05-recovery/two-fs-and-backup.json)

The matrix contains 16 pilot and 80 screen rows. The runner uses the Phase 1 random-stream assignments for each row and records the actual engineering temperature and duration separately. A screen row used to identify a short engineering run does not count toward its planned 20 ns.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Remaining dependencies** include production backend and protocol qualification, actual study-condition and strict-device recovery evidence, independent digest custody, and restoration on another machine or service. Independent review remains scheduled for final project QC.
