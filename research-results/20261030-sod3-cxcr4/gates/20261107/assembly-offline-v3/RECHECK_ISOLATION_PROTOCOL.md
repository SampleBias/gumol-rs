# Offline analysis: narrowing concurrent-modification windows

The prior concurrent-modification experiment documented five late analysis
changes and three late verification source changes that escaped the running
command. This follow-up adds a second source verification and local snapshot
identity checks after report publication and before completing the analysis
record, and a second source verification near the end of offline verification
before final local identity and record checks. A source recheck must also match
the initially verified capture digest. These checks do not lock files, form an
atomic snapshot, prevent concurrent writes or establish authenticated origin.
They add extra source verification and I/O, including trajectory validation.

Repeat the previous 20 controlled in-place modification cases using a separate
probe and harness. Require all six early analysis changes, all six pre-link
analysis changes and all eight verification changes to be rejected by the
running CLI. Also change the source trajectory before publication. Check a
separate verification rejects every changed/incomplete result, and verify the
unchanged baseline after restoring shared source bytes.

To demonstrate remaining windows, pause immediately before the completed
record's rename and change the source record, capture, source trajectory or
one of the three local snapshots. Separately, pause a successful verification
at its first stdout write, after its checks, and change the same six files.
Record each command result and require an uninstrumented verifier to reject
the persistent change. Do not use these observations as claims about every
schedule: an error from a strengthened future implementation is acceptable;
if a command reports success, the follow-up check must still reject the changed
files. The test reports the actual result in each case.

Each change is the same length, with valid JSON record/capture whitespace
mutations, occurs in a private temporary fixture, and is restored after each
case. Marker-pipe handshakes prove the paused syscall was reached. Verify all
four pins and compare the baseline before and after all cases. Use a pinned
GROMACS multicomponent source fixture and record executable, source, fixture,
interposer and library hashes. This is Linux syscall-boundary interposition on
one filesystem; it does not test atomic replacement, symlinks, file change
and restore between checks, all schedules, other filesystems, shared-writer
coordination, durability, or scientific validity.

## Observed outcome

All 21 changes at the earlier boundaries were rejected in the running command.
The 12 changes after the new final checks escaped the running command, and a
subsequent verifier rejected all of them while they remained present. These
observations demonstrate a narrower check window, not isolation from writers.
