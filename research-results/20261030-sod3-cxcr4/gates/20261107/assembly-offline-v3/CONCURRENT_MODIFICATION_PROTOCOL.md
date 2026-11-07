# Controlled concurrent file modifications during offline analysis

Use the established synthetic, wrapped, multi-component trajectory and an
independently verified baseline. A Linux-only interposer pauses the real CLI
at explicit file-operation boundaries, not at an estimated time. The parent
changes one file in place, resumes the child, and records both the command
response and a separate verification while the mutation is still present.
The parent restores source bytes before the next case.

Cases specified before execution:

* During report writing, change the source run record, capture or source TRR,
  or the analysis selection, assembly policy or trajectory snapshot. Require
  the analysis to reject each persistent change and its record not to verify.
* Immediately before report hard-link publication, after the existing input
  rechecks, change the source run record, capture, selection snapshot, policy
  snapshot, trajectory snapshot or temporary report. Record the command's
  result and independently verify all successful outputs while the change
  remains. Do not assume late modification is detected by the command.
* During verification, just before the first open of the report, change the
  source run record, capture, source TRR, selection snapshot, policy snapshot,
  trajectory snapshot, analysis record or report. Record the verifier's
  result and run a second uninstrumented verifier while the change remains.
  For local snapshots and record, require detection by the in-progress
  verifier. Do not assume the source is rechecked at the end.

Require the pipe marker and a live paused process for each case; permit a
bounded timeout. All cases use same-length mutations, and JSON record/capture
mutations change trailing whitespace to retain valid structure. Verify the
baseline with all four independently supplied local pins before each phase.
Restore each mutation and verify the original baseline afterward. Report bytes
and diagnostics, the modified file's original and modified digests, exit codes,
markers and record states. Reproducibility is limited to the tested file
operations, scheduling and local filesystem. These experiments do not test
atomic replacement, symlinks, adversarial change-and-restore, other paths,
network filesystems, true simultaneity, authenticated provenance, or prove
absence of time-of-check/time-of-use races.

## Observed outcomes

All six early changes were rejected by analysis. Five of the six pre-link
changes (source record, capture and three local snapshots) were not detected by
the analysis command; the final report mutation was detected after linking.
All six resulting outputs failed a separate verification while altered. In the
verification phase, local snapshots, analysis record and report changes were
rejected by the paused invocation; the three source changes escaped it but
were rejected by a subsequent uninstrumented verification. These are observed
race windows, not guarantees for other schedules.
