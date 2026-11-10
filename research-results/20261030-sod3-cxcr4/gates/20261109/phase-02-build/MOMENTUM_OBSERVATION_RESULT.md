# Bounded momentum observation and replay

Phase 2 remains open. The [prospective observation protocol](momentum-observation-protocol-v1.json)
records two 1,000-step CPU water runs, one at each of 1 and 2 fs, followed by
an uninstrumented 1 fs control. This uses the earlier locally available
`tip3p-minimized-fixture-20261109`, not the later Phase 2 build fixture. The
new example option records mass-weighted momentum and kinetic decomposition
after setup and every 50 completed steps; it does not select a new thermostat
or degrees-of-freedom convention.

Both instrumented runs completed, each with all 342 constrained distances
checked at all 1,000 steps. Maximum relative distance errors were
9.9993e-11 at 1 fs and 8.6802e-11 at 2 fs. Initial center-of-mass kinetic
energies were approximately 2.1e-29 and 2.8e-29 kJ/mol; the largest sampled
values were 2.12e-9 and 1.02e-9 kJ/mol, respectively. At initialization the
same internal kinetic energy corresponds to approximately 304.49 K using
681 internal degrees of freedom, versus 303.15 K reported using 684.
These are short, single-seed observations, not equilibrium estimates.

The originally predeclared byte-identical instrumentation control **failed**:
sample, constraint and capture files all differed between the 1 fs logged
and unlogged runs. The original attempt manifest incorrectly states that
logging changed the trajectory; the comparison alone does not establish a
cause. The driver error message has been corrected for future runs, and the
original manifest and output remain preserved.

Under the separately recorded [replay protocol](momentum-replay-protocol-v1.json),
two additional uninstrumented runs with the same binary, input, settings and
one-thread environment also differed byte for byte from the original
uninstrumented control in all three files. Their maximum sampled temperature
differences from that control were 2.50e-8 and 1.59e-7 K, and maximum sampled
potential-energy differences were 5.42e-8 and 5.06e-7 kJ/mol. Both replay
constraint histories passed all 1,000 steps. This demonstrates process-level
non-identity, so the original control does not isolate a logging effect.
It does not prove the logger has no effect; the cause of the variation and a
validated instrumentation comparison remain open.

The source builds constraint lists from a hash set. An isolated candidate
sorted the light bonds before constructing the constraint model, as specified
in the [ordering protocol](momentum-constraint-order-protocol-v1.json).
Two uninstrumented 1 fs candidate runs had identical sample, constraint and
capture bytes; their 1,000-step constraint histories both passed, with a
maximum error of 9.9993e-11. Relative to the original uninstrumented run,
their largest sampled temperature and potential-energy differences were
8.13e-8 K and 2.52e-7 kJ/mol. This supports constraint ordering as a source
of the original process variation for this case; two repeats do not establish
general determinism. The candidate was built in an isolated copy based on
commit `e50df2b`, with the local diagnostic example copied in. No ordering
change was applied to this checkout's engine.

The separate [candidate logging control](momentum-logger-candidate-protocol-v1.json)
then compared a logged 1 fs candidate run with its unlogged candidate control.
All three output files matched byte for byte and the 342-constraint history
passed all 1,000 steps. This is a narrow instrumentation check on the candidate;
the original engine's byte-identical control remains failed. Wider topology,
reference, timestep and performance checks are needed before considering an
engine change, and the isolated candidate does not close an ensemble gate.

The observation and replay manifests are retained in ignored local paths
`dev_archive/generated/phase2-momentum-observation-20261109-1/manifest.json`
and `dev_archive/generated/phase2-momentum-replay-20261109-1/manifest.json`,
with SHA-256 values `019eb860245548e0bff9eaa57e60f6d6ed8b025043edd9a6cf936bdbd42e182d`
and `b3e64ae55ffe7575c54723ac7e918572e377b9eea2e082d3c8b9e263cbe8bcd1`.
Those directories include raw outputs and source/input/executable snapshots;
they are not included in Git and need separate retention. The observation
manifest pins the original driver, before the correction to its error wording.
The ordering probe and candidate logger control are retained in
`dev_archive/generated/phase2-constraint-order-probe-20261109-1` and
`dev_archive/generated/phase2-candidate-logger-control-20261109-1`; their
manifest SHA-256 values are
`810057c7c9ea40b3d6246ed5bf69489c8cb55b83375465e7effc761a42b3a446` and
`450d0c4a651a051962c90874017fc1c49812ece1d33b1c3491a2b62c8ebf1156`,
respectively. The scripts now also snapshot their shared `phase2.py` helper in
future runs; the earlier three attempts did not pin that helper separately.

The matched independent reference, periodic momentum convention, longer
sampling and ensemble qualification remain outstanding. The Phase 2 build's
later fixture and continuation artifacts are on another machine, and the
OpenMM reference environment was not available in this execution environment.
