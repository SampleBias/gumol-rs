# Phase 2 compute assessment — 16 November 2026

**A production execution path and allocation are not yet established.** The
available local host reports an Intel Core i7-6700, four cores/eight logical
CPUs and approximately 15 GiB RAM. `nvidia-smi` could not communicate with
the driver, so no GPU was verified. The benchmark target should be a working
accelerator-capable machine only after the selected Gumol pressure-coupled
path is shown to use that device without fallback and passes the affected
numerical and restart checks; a GPU label alone is not a selection.

For the next accelerator investigation, the RTX PRO 6000 is a provisional
measurement target because a prior [100-step fixed-cell capacity check](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CLOUD_RTX_POPC_CAPACITY_RESULT.md)
recorded actual device execution and a CPU/GPU comparison. It did not test
pressure-coupled NPT, the present candidate, sustained throughput or restart.
Availability and account-specific billing are unknown; selecting it for
investigation does not authorize a paid job or establish a production choice.

As a preliminary pricing input checked on 16 November 2026, the [Hugging Face
Jobs hardware guide](https://huggingface.co/docs/huggingface_hub/en/guides/jobs)
lists this machine at $2.75 per hour. Four one-hour observations would imply
$11 of nominal compute at that listed rate, excluding any storage, transfer,
additional startup time or retries. This is not a quote, a confirmed account
quota, or a complete job proposal: GPU support for the intended moving
pressure-coupled path, exact execution bounds, durable input/output handling
and numerical controls still have to be demonstrated. Recheck price and
billing terms before requesting authorization.

The prior [1 ps pilot](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MEMBRANE_PILOT_RESULT_20261115.md)
measured 0.01153 ns/day for POPC and 0.01292 ns/day for WALP as single local
CPU observations including setup, outputs and checkpointing. At the observed
POPC rate, 250 ns is approximately 21,683 serial CPU-days by linear
arithmetic. This is a scale illustration only: it excludes equilibration,
failed runs, retries, analysis, scheduling and resource variability and is
not a forecast. It does not justify launching the physical benchmark here.

The controlled short comparison in
[the paired protocol](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/EWALD_ORDER_PAIRED_PROTOCOL_20261116.md)
tested the existing Ewald optimization in the presence of the constraint-order
change; its [result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/EWALD_ORDER_PAIRED_RESULT_20261116.md)
passed the bounded comparisons. Eight-step loop timings cannot provide sustained target throughput,
checkpoint cost, peak memory, storage or physical validation. After a working
target is identified, run validated, minimally contended moving-state
benchmarks for both systems with actual device/fallback counters and
checkpoints. Then price the measured allocation including equilibration,
five 50 ns analyzed POPC replicas, WALP work, retries, storage and analysis.
Do not infer a paid budget or launch the physical benchmark from this note.
