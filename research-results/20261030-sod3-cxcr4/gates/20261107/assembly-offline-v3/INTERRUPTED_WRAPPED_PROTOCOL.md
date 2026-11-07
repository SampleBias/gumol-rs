# Interrupted wrapped offline-analysis and retry protocol

Declared before this diagnostic. Recreate the earlier passing, wrapped,
simultaneous multiaxis source and verify its capture and offline analysis with
locally calculated pins. Use the same fixed topology, segment, selections,
assembly policy and current executable throughout. First run a normal offline
analysis in a new directory and verify its completed record and report.

In five further new directories, run the real `offline-analysis` process with a
small test-only Linux `LD_PRELOAD` interposer. The interposer signals the
parent and waits at a named file-operation boundary; the parent sends SIGKILL
and waits for the process to exit. Exercise these stages:

1. After the prepared record is renamed into place, before its directory sync.
2. During a write to the temporary report, after a forced short prefix write.
3. After the final report hard link is created, before its temporary link is
   removed and before the completed record is written.
4. Before the completed record's atomic rename, after its temporary file is
   written and synced.
5. After the completed record's rename, before its directory sync.

Inspect the exact on-disk files, authoritative record state and temporary
records. Require incomplete records to fail `verify-offline-analysis`, even
when a final report or a complete-looking temporary record exists. At stage 5,
require the completed record to pass all supplied verification pins. Reject a
retry into every existing interrupted directory and check that verification
and the rejected retry did not change its contents. Then retry each case in a
new sibling directory, require completed pinned verification, and compare the
report bytes with the uninterrupted baseline. Check that the source record,
capture, segment, selections and policy are unchanged throughout.

Record the commands, executable and input identities, interposer source and
binary hashes, actual process signal, stages and file snapshots. The forced
short write is a controlled fault injection, not a claim about a naturally
occurring interruption. SIGKILL on this filesystem is a process-interruption
test; it does not simulate power loss, cache loss, concurrent writers or all
filesystems. A verified completed record after stage 5 is a completed result
despite the killed process; the test does not establish crash durability before
the directory sync. Never infer completion from an output filename alone.
Keep generated trajectories, interposer binaries and attempt directories out
of the repository. Local pins check consistency, not producer authentication.
