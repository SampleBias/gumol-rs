# Prepared membrane-pilot assessment

**15 November update:** The pilots and assessment have completed through a
build-environment retry. See [the results](MEMBRANE_PILOT_RESULT_20261115.md).
The instructions and status below describe the earlier preparation.

The [assessment script](../../../../../scripts/phase2_membrane_pilot_assessment.py)
is prepared for the two 1 ps engineering pilots. It cannot run until both
cases have finished successfully and their pilot manifest exists. It verifies
the recorded output hashes, protocol and topology identities, segment audit,
constraint and pressure-trial summaries, and the existing descriptive
membrane series. It then applies the separate WALP geometry diagnostic to the
saved WALP frames.

The report calculates each system's whole-process `ns/day` from its 1 ps
duration and an illustrative 50 ns serial runtime at that rate. The 50 ns
figure is arithmetic, not an allocation estimate: it excludes equilibration,
retries, queueing, storage, parallel scaling and other production overhead.
One short run with setup and restart overhead cannot determine sustained or
accelerator throughput. Neither the pilot nor this assessment establishes
membrane equilibration or physical acceptance.

The preflight was exercised with the pilot still absent: it reported a blocked
assessment and created no output directory. Four unit tests pass, including a
synthetic complete artifact fixture and checks for altered outputs, invalid
paths, inconsistent segment records and rate arithmetic. The complete fixture
is a software test, not a physical result. Once the gated pilots finish, run
the assessment with a fresh output path:

```bash
dev_archive/generated/phase2-reference-env-20261110/bin/python \
  scripts/phase2_membrane_pilot_assessment.py \
  --pilot dev_archive/generated/phase2-recovery-20261110/water-to-membrane-recovery-handoff-v2/membrane-pilots \
  --output dev_archive/generated/phase2-recovery-20261110/membrane-pilot-assessment-v1
```

The separate [assessment waiter](../../../../../scripts/phase2_pilot_assessment_waiter.py)
is running as the transient local user service
`gumol-phase2-pilot-assessment-v1.service`. It waits up to 48 hours for the
guarded handoff to complete successfully, checks its own and the assessment's
source hashes, then starts this assessment with a 20-minute process limit. It
records status and logs under `membrane-pilot-assessment-waiter-v1`, and stops
if the handoff fails or an input changes. Three tests cover waiting, failure,
and the successful handoff using a synthetic result. The service requires the
host and user manager to remain running. It has not yet assessed the
unfinished pilots. If a pilot times out or fails, retain its partial artifacts
and investigate rather than presenting it as a completed rate or structural
assessment.
