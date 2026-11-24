# Phase 5 — Study-scale execution, provenance and recovery

**Local engineering development closed on 24 November 2026. Production acceptance remains open.** Depends on Phase 1 and the Phase 2 backend choice. [Phase index](README.md)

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
- [x] Exercise the complete local CPU path on realistic-size representative inputs, including output provenance, resource monitoring and recovery before the pilots. The two full-size CXCR4 starts cover propagation. All four SOD3 boxes cover static staging within the Phase 3 decision. [Local development closeout](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-05-recovery/LOCAL_CLOSEOUT.md)

## Acceptance gate

- [ ] A separate verification process can reproduce and verify an attempt, its inputs, segments,
  state and reported failures, with independently retained evidence.
- [ ] Reviewed recovery and output-continuity tests pass for the actual
  production configuration; unsupported cases fail safely and stated trust,
  concurrent-writer and storage assumptions are met.

The local implementation binds the component settings, inputs, independent stream assignments, build, runtime, selection file and segment lineage. The exercised profile uses constrained velocity Verlet, seeded CSVR, fixed-cell NVT or semi-isotropic molecular Monte Carlo NPT and order-six PME. Local checks cover exact CPU restart, separate-process verification of successes and failures, and continuation after transfer between filesystems. The unchecked items require the selected scientific configurations, qualifying hardware, deployment storage and independent evidence. [Build and review policy](BUILD_VALIDATION_POLICY.md) · [Local results and deployment requirements](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-05-recovery/LOCAL_CLOSEOUT.md)

The 266,965-atom reference matched its uninterrupted two-step NVT control across a fresh-process restart. The 32,512-atom POPC pressure control matched across two restarts in eight steps, including both outcomes of a volume proposal. All trajectory bytes, samples and terminal checkpoint bytes matched on each system. The local backup and restored chain passed digest verification.

The opt-in 2 fs fixed-cell engineering profile passed at both planned temperatures, 310.15 K and 330 K, on water and pure POPC. It preserved physical time and a 100 fs thermostat relaxation across sparse output and two restarts. A new continuation generated from a restored prefix matched the original final segment in all four cases. The original 1 fs membrane pressure and receptor startup backups also reproduced their terminal segments using the historical worker. Qualification on the production systems at the chosen study settings remains open. [2 fs and retained-input recovery](../../research-results/20261030-sod3-cxcr4/gates/20261123/phase-05-recovery/two-fs-and-backup.json)

On 24 November, the conditioned E343D comparator (266,962 atoms, coordinate start 41002) passed local CPU recovery at both planned thermostat targets. Four 2 fs steps per cell matched exactly across a fresh-process restart and continuation from a restored backup. The prepared-model check links each specification to its Phase 4 coordinates, topology and transmembrane selection. The 1 ns pilot runs and production settings still require qualification. [E343D measurements and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-05-recovery/README.md)

The matrix contains 16 pilot and 80 screen rows. The runner uses the Phase 1 random-stream assignments for each row and records the actual engineering temperature and duration separately. A screen row used to identify a short engineering run does not count toward its planned 20 ns.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

## What closes production acceptance

1. Qualify the Phase 2 backend and freeze the study controls on approved inputs. Resolve the hydrated zinc-force discrepancy for SOD3. Complete CXCR4 heating, the hold and membrane qualification at the two study temperatures. [SOD3 model gate](phase-03-sod3-models.md) · [CXCR4 model gate](phase-04-cxcr4-models.md)
2. On those inputs and controls, compare uninterrupted and restarted runs for every selected backend and ensemble. Retain the trajectory, observable and checkpoint comparisons against the agreed criteria. The full-size strict-GPU case requires a device profile that fits the system and counters showing both force channels ran with zero fallbacks or errors.
3. Retrieve the backup from the selected deployment storage on a second host. Verify its separately retained digest, restore the chains, verify the failed attempt and document the storage guarantees. On 24 November the packaged receiving procedure passed on the original host. A wrong archive digest stopped it before extraction. The archive remains local by owner direction. [Receiving procedure](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-05-recovery/DEPLOYMENT_RESTORE.md) · [Archive location, digest and local receipts](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-05-recovery/deployment-restore.json)

Independent software and evidence review remains assigned to final project QC. The storage check can proceed as soon as an authorized second host and the intended store are available.
