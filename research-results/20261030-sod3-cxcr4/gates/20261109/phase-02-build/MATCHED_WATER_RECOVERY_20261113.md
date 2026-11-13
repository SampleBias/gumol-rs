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
