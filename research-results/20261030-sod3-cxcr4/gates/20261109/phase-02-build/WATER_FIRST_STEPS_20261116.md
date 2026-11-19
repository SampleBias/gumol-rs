# Water first-step repeat: prospective protocol

The initial static force calculation was exactly reproducible in two
processes per binary, while the 500-step same-binary trajectories were not.
Use the same historical and current executables, fixture, settings and
single-thread resource limits as the preceding tests, but set warmup to zero,
sample steps to five and the sample interval to one. This records every one
of the first five completed steps and schedules no pressure trial. Run each
binary twice, verify every constraint history, and report the largest
same-binary differences in position, force, energy and box at each step.
Record input and output hashes and reject incomplete or non-finite data.

These are descriptive numerical diagnostics, not a new acceptance test.
Differences at the first completed step would narrow the observed onset to
initialization or early propagation, but would not identify the cause. Equal
first steps would not rule out later variability. No previous failure is
reclassified, and no physical or ensemble validity follows from this probe.
