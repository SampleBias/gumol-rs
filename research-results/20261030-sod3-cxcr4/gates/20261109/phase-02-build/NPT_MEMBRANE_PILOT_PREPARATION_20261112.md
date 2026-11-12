# Bounded membrane pilot preparation

The [pilot protocol](npt-membrane-pilot-v1.json) specifies one 1,000-step,
1 fs CPU engineering run each for POPC and WALP. Each uses two 500-step
segments, a new checkpoint per segment, pressure proposals every four steps,
structural frames every 100 steps and complete constraint histories. The
simulation worker is limited to six hours and 6 GiB address space per system;
the systems run serially. Structural postprocessing has a separate ten-minute
limit per system, with additional audit and setup overhead. The driver checks
for at least 3 GiB free space before starting. These limits do not guarantee
completion, and no 1 ps pilot has been launched.

The [pilot runner](../../../../../scripts/phase2_npt_membrane_pilot.py)
requires the completed, independently finalized water assessment to pass the
original engineering screens at both timesteps. It also requires all six
water cases and their output hashes, the prior pressure/restart checks, the
pilot-driver and structural-analysis smokes, and the exact restart candidate
to be integrated into the main source tree. It checks source, binary, protocol
and input hashes, creates a fresh output directory, runs the two systems
serially and retains partial outputs on failure. Per-segment files are created
without overwriting. The [segment auditor](../../../../../scripts/phase2_npt_segment_audit.py)
checks histories, checkpoint links, frame boundaries, pressure schedules and
recorded Metropolis decisions. Structural analysis produces descriptive
series only.

An eight-step POPC [driver smoke](npt-membrane-pilot-smoke-v1.json) ran two
four-step segments, writing and reloading a checkpoint between them. Both
constraint histories and the frame/trial audit passed. Its two pressure
decisions matched the earlier native control; final temperature differed by
`5.46e-12 K` and volume difference was zero. Its whole-process time was
136.45 s on the shared CPU, including setup and checkpoint/output work; this
is not a sustained throughput benchmark. The smoke manifest SHA-256 is
`d90ee6f2489c55d5e821ae4ba7c18323cebd6ab38edf85f4351ca08281c73e69`;
all 13 recorded outputs matched their hashes. The combined five-frame POPC
series passed the structural-analysis workflow, with equilibration explicitly
unassessed. Its manifest SHA-256 is
`b9a7ad0c3127060e736d5473084103ff754152d71796b4f40bac4cacdec8e115`.

The full pilot protocol SHA-256 is
`879f1f49b3b5777b365980b29f84ef53f8c45e46981014e63ae48bd4487036b9`.
The runner was exercised while the water investigation was incomplete: it
reported a blocked preflight and created no output directory. Tests also
reject incomplete or unresolved water assessments, changed simulation
settings and output reuse.

The 1 ps pilot can measure cost and detect implementation or stability
failures. It cannot establish membrane equilibration, statistical stationarity,
production NPT acceptance or the 250 ns physical benchmark. A failure or
unresolved water gate must not be converted to a pass by running the pilot.

## Guarded handoff

The local [handoff](../../../../../scripts/phase2_water_to_membrane.py) can wait
for the independent water finalizer and proceed only if all six cases and both
original screens pass. It verifies the final report and case outputs, the
water launch's input hashes and source file sets, and the recorded restart
patch. It then applies that patch, checks the resulting source against the
validated candidate, runs the recorded offline Rust checks, and invokes the
gated pilot runner. It stops and records the reason if a gate, input, test or
pilot fails. It does not retry or relax criteria. Its output directory contains
`status.json`, per-check logs and any partial pilot outputs; the status records
workflow progress, not physical acceptance. The wait is bounded to 25 hours.
The process and the individual runs can still be interrupted by the host.
