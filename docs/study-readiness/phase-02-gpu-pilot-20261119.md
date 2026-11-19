# POPC GPU pilot: partial result, 19 November 2026

The user subsequently authorized a separate four-thread attempt; its
[completed scoped result](phase-02-gpu-pilot-20261119-completed.md) is retained
separately. The failed attempt below remains part of the evidence.

Hugging Face job `6aff28fc4fdc5ab3c55a0290` ran one RTX PRO 6000 with the
pinned input bundle SHA-256
`41849907974900bba7b92404eab6cab44a046970384dce71b775de2ee07207b1`.
The job started at 16:51:08 UTC and ended at 17:41:12 UTC after its internal
work deadline. The one-hour provider limit was not exceeded. It was a single
attempt, ended with exit code 1, and did not complete the planned 1,000 steps.

The runner stopped its simulation process after approximately 2,599 seconds.
The retained, consecutive step and constraint records cover **859 steps**:
the first 500-step segment completed and the resumed segment records steps
501–859. The first segment has a complete constraint-history footer; the
second is partial. All 859 retained step records contain 25,856 constraints,
and the largest recorded relative error is below `1.0e-10`. The 214 retained
pressure trials follow the four-step schedule; 191 were accepted. These are
engineering records, not a membrane equilibrium assessment.

The initial same-state CPU/GPU force comparison passed its component limits
for all 97,536 components, with maximum absolute difference
`1.3136e-7 kJ/mol/nm`. NVRTC reported CUDA 12.9 and support for compute 12.0;
the sampled device-wide memory peaked at 815 MiB. Strict mode was configured,
but the original program wrote execution-counter snapshots only in its final
manifest. Because that manifest was never produced, this attempt does **not**
provide the required recorded pair and Coulomb device counters over both
segments. The final force and energy comparison, eight-step replay, and their
acceptance checks were not completed. The checkpoint inspector validated the
recorded inputs and component metadata at steps 500 and 508; this alone does
not prove trajectory continuity.

Across the 859 measured steps, propagation averaged 2.993 seconds per step.
The 214 proposal steps averaged 10.714 seconds and used about 89% of the
recorded propagation time; the other 645 steps averaged 0.432 seconds. The
earlier 11.2-minute estimate used a fixed-cell benchmark and is not applicable
to this pressure-coupled workflow. A simple projection at the observed mean
is about 49.9 minutes for 1,000 propagation steps alone, before initialization,
replay, the independent reference and artifact finalization. It is an
extrapolation from one incomplete run, not a guarantee or a long-run rate.

All 21 artifacts listed by the watchdog and all 15 files listed by the pilot
result matched their downloaded SHA-256 hashes. A copy of the private output
is retained locally under
`dev_archive/generated/phase2-hf-pressure-pilot-20261119-v1/output/`. The
watchdog result SHA-256 is
`b5f85999803ddd61ac1cf0d70d2d0221069a2a5406e12d565e9b267cee880877`, and the
pilot result SHA-256 is
`7a65431abf04f1ba7b9605373acbdbc223cc338d6877062e6ac73e4e72c6f5a6`.
This local copy is not a durable independent archive. Actual account charges
must be checked in Hugging Face billing.

## Local threading follow-up

The same saved geometry was used for a CPU-only eight-step pressure benchmark
with one and four Rayon threads, sequentially on the local eight-logical-CPU
host. The one-thread loop took 77.62 seconds and the four-thread loop took
21.94 seconds. Each run made two accepted pressure proposals; both retained
constraint histories passed with the same SHA-256, and final potential energies
differed by about `3.0e-8 kJ/mol`. The benchmark executable SHA-256 is
`319a22fdda83fdfa866ed366728f72f9a7fb46ae57ac31c81977990de911377b`.
Captures and histories are retained under the same generated evidence directory
in `thread-benchmark/`.

This very short CPU-only result suggests a four-thread pilot is worth testing;
it does not establish the speed or reproducibility of the cloud GPU workflow.
The cloud script now exposes an explicit thread-count override and retains the
previous one-thread default. The pilot also records device counters at every
completed step so an interrupted future run can retain that evidence. These
changes postdate the GPU job above and require fresh applicable verification.
No second billed job is authorized by the original single-attempt design.
