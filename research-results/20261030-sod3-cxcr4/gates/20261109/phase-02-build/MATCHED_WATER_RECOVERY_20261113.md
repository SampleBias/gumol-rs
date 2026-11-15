# Matched-water recovery after host restart

The original investigation was interrupted by a host restart. Its three 1 fs
native trajectories had each completed 450,000 steps with successful process
exit records. Their reference trajectories were incomplete; the 2 fs cases
had not started. The original directory and partial reference data remain
intact. No completed ensemble assessment exists for the original attempt.

The [recovery controller](../../../../../scripts/phase2_matched_water_recovery.py)
checks the original launch input hashes, records hashes of the saved native
outputs, and copies those outputs into a separate recovery run. Each copy is
verified against its original, the settings and process exit are checked, and
the existing complete constraint-history, capture, pressure schedule, sample
schedule, momentum and fixed-state numerical checks are rerun. The saved
native outputs did not have a pre-interruption output-hash manifest; hashes
established during recovery verify later copying and changes, but do not
independently establish that the files were never altered before recovery.

The reference simulations restart from the frozen initial conditions and
seeds. Their interrupted partial samples are not combined with the new runs.
The 2 fs cases use the original worker and frozen protocol. The original
warmup, all six cases, margins, sampling and stationarity tests remain in
effect. Recovery does not assert that any statistical gate has passed.

The existing independent finalizer and guarded restart/pilot handoff run for
the recovery via [a small path adapter](../../../../../scripts/phase2_recovered_water_handoff.py).
They retain the original checks and stop on an unresolved or failed water
assessment. As before, local processes require the host to stay running;
their waiting limits are bounded and the membrane pilot is not an
equilibration test. Check the recovery with:

```bash
python3 scripts/phase2_matched_water_status.py --output \
  dev_archive/generated/phase2-recovery-20261110/matched-water-ensemble-recovery-v1
```

## Second recovery and durable local service

The first recovery was also interrupted after its reference jobs had started;
the host had not rebooted and no final assessment was produced. Its partial
outputs remain in `matched-water-ensemble-recovery-v1`. A second attempt uses
the same verified completed native trajectories and again starts the
reference simulations from their original seeds in a fresh
`matched-water-ensemble-recovery-v2` directory. The two recovery controller
versions differ only in their output and report paths; the corresponding
handoff adapter selects the second controller's paths. No incomplete reference
segments are combined.

The local transient user service `gumol-phase2-water-recovery-v2.service`
supervises the controller, finalizer and guarded handoff. It has a 48-hour
maximum runtime and a three-CPU quota. The existing per-case 12-hour water
limits and six-hour-per-system membrane simulation limits still apply. The
service is tied to the local user manager and is not a checkpoint: a host
restart or user-manager shutdown can interrupt it. Service and child logs are
under `water-recovery-service-v2`; the handoff's status is under
`water-to-membrane-recovery-handoff-v2`. Neither a running service nor a
completed engineering pilot establishes membrane equilibration.

Check the current attempt with:

```bash
python3 scripts/phase2_matched_water_status.py --output \
  dev_archive/generated/phase2-recovery-20261110/matched-water-ensemble-recovery-v2
```

## Third recovery after a further host restart

On 14 November the host restarted while the v2 1 fs reference trajectories
were at about 206,000 of 450,000 steps. They were interrupted and have no
restart checkpoints; their incomplete reference output is retained without
being combined into an assessment. The three original 1 fs native trajectories
remain reusable under the same checks as before. A v3 attempt restarts the
reference trajectories with the original seeds and retains the original
statistical criteria and 2 fs cases. Its transient user service is
`gumol-phase2-water-recovery-v3.service`; its supervisor also starts the
independent finalizer, guarded pilot handoff and pilot assessment waiter.

The v3 service is not a reboot-persistent service and the water references
remain non-checkpointed. A reboot or user-manager shutdown will interrupt
them again. Check status with:

```bash
python3 scripts/phase2_matched_water_status.py --output \
  dev_archive/generated/phase2-recovery-20261110/matched-water-ensemble-recovery-v3
```

A preliminary [checkpoint probe](../../../../../scripts/phase2_water_checkpoint_probe.py)
was run on the local OpenMM CPU water fixture to investigate a future
restartable reference. After a checkpoint at step 100, positions, velocities
and cell matched exactly on reload, but potential energy differed by
`1.44e-5 kJ/mol` and the maximum force-component difference was
`3.66e-4 kJ/mol/nm`. After a further 100 steps, the largest differences were
`5.96e-8 nm` in position and `4.61e-6 nm/ps` in velocity. This is a single
short control and **does not pass bitwise trajectory equality**; it has not
been used to resume the v3 study or alter its criteria. The result file's
SHA-256 is
`b6199b0c54a94fd4a9767f243f7a94210ac02d5c7b9c796519b865f3b0a090f4`;
the probe source SHA-256 is
`8d0274e6bd60ab5a9c146fd34e6d3141ac765cdb536719c52ab0af1f5255df8f`.
[OpenMM's checkpoint documentation](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.Context.html)
notes that exact continuation is not guaranteed and that checkpoints depend
on the system, platform, hardware and software. Any checkpointed replacement
needs a separately specified validation and continuity policy.

## Completed water assessment and build-environment retry

All six v3 cases completed. The independent finalizer verified 66 output
files and recomputed the original comparisons. At both 1 fs and 2 fs, all
temperature, potential-energy and volume intervals were inside the original
engineering margins; effective-sample-size and first-versus-last-half
stationarity screens were met. See the
[complete water assessment](MATCHED_WATER_ENSEMBLE_RECOVERY_V3_20261114.md).
The engineering result does not establish membrane equilibration, GPU
qualification or overall Phase 2 acceptance.

After the water finalizer completed, the guarded handoff applied the restart
patch and passed formatting. Its simulation-library test command stopped
during compilation because the service's PATH omitted the installed CMake;
no simulation test failure was reported. The failed logs remain in
`water-to-membrane-recovery-handoff-v3`. The integrated source was checked
against the isolated candidate and the finalized water results were
reverified. A separate [bounded retry](../../../../../scripts/phase2_resume_after_build_environment.py)
provides the installed CMake path and reruns the original checks before the
conditionally approved POPC and WALP pilots and assessment. Its status and
logs are under `water-to-membrane-build-retry-v1`; the retry does not erase
the first failure. Until the retry completes, the restart and pilots remain
unqualified.
