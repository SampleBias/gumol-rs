# Wrapped offline-analysis filesystem error injection

Declared before this diagnostic. Recreate and verify the previous synthetic
wrapped multiaxis source and all local pins. First complete and verify an
uninstrumented offline analysis, retaining its report as the comparison
baseline. Run every fault case in a new output directory against the same
source, selections, policy and executable.

Use a test-only Linux `LD_PRELOAD` interposer to make exactly one selected
filesystem operation fail and notify the parent of the injected fault. Inject:

| Stage | Operation | Error |
|---|---|---|
| prepared-write | write prepared record temporary file | ENOSPC |
| prepared-sync | synchronize prepared record temporary file | EIO |
| prepared-rename | rename prepared record | EIO |
| prepared-dir-sync | synchronize directory after prepared record rename | EIO |
| selection-write | write selection snapshot | ENOSPC |
| trajectory-sync | synchronize trajectory snapshot | EIO |
| report-write | write temporary report | ENOSPC |
| report-sync | synchronize finalized temporary report | EIO |
| report-link | publish report by hard link | EACCES |
| report-dir-sync | synchronize directory after report publication | EIO |
| completed-write | write completed record temporary file | ENOSPC |
| completed-sync | synchronize completed record temporary file | EIO |
| completed-rename | rename completed record | EIO |
| completed-dir-sync | synchronize directory after completed record rename | EIO |

For each case require exactly one matching injection marker and an error JSON
with a nonzero exit. Inspect and hash all remaining files and the authoritative
record, including temporary files and any visible report. Attempt independent
verification: absent, prepared or failed records must be rejected; a completed
record that is visible after the final directory-sync error must pass all
available pins. A visible report or complete-looking temporary record alone is
not completion. Require read-only verification and a rejected same-directory
retry to leave the files unchanged. Then retry in a new sibling directory,
verify all pins, and compare its report bytes with the baseline. Recheck the
source, baseline, interposer and input hashes after all cases.

Record the injected error, command, actual response, states, file identities
and fresh retry. The interposer forces one syscall failure; this is not a real
full disk, power failure, concurrent-writer test or guarantee for other
filesystems. A completed record visible after a failed directory sync may not
survive power loss. Local digests check consistency, not producer
authentication. Keep trajectories, compiled interposers and temporary output
outside the repository.

## Post-observation error-reporting correction

The first complete run rejected all 14 injected errors, but the report-write
ENOSPC case returned only a generic finalization message in JSON; the original
OS error appeared on stderr. Preserve that initial evidence separately. Update
offline analysis to retain textual panic details in its error message, then
repeat the same stages and criteria. Record whether each original OS error is
visible in JSON and stderr. This correction was made after observing the first
run; no fault cases or publication criteria are omitted or retuned.
