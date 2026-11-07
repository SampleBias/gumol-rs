# Phase 5 — Study-scale execution, provenance and recovery

**Status:** Not started · **Depends on:** Phase 1 and the Phase 2 backend choice · [Phase index](README.md)

The existing isolated diagnostic path is limited to 128 atoms and 10,000
steps; it is not a production-scale runner or a restart implementation. Use
the [run and recovery design](../RUN_RECOVERY_DESIGN.md) as a starting point.

## Tasks

- [ ] Specify the study-scale execution contract: matrix expansion, run and
  attempt identities, immutable inputs, command and backend, observables,
  completion states, resource limits and machine-readable failures.
- [ ] Implement or adopt the approved runner for the actual system sizes,
  ensembles, constraints, periodic cells and CPU/GPU paths selected for the
  study; reject unsupported settings rather than silently changing them.
- [ ] Bind each attempt to its actual inputs, complete force-field and runtime
  settings, code/build, environment, hardware, velocity and thermostat seeds,
  schedules, selection definitions and output segment identities.
- [ ] Define a practical provenance trust model, independent digest handling,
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
- [ ] Test interruption, partial output, failed writes and syncs, duplicate or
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

**Evidence / decision links:** Not yet recorded.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Blockers:** Full study execution, checkpoint recovery and durable trust remain open.
