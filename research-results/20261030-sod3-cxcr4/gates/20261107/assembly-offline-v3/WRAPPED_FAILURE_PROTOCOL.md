# Wrapped multiaxis offline-analysis failure checks

Declare this follow-up before running it. Reproduce the earlier calibrated
six-atom, three-component simultaneous-crossing fixture as fresh controlled
runs, and require its wrapped trajectory, version-3 analysis and all local
pins to verify. Require all six atoms and three component centers to cross in
the declared interval. These are synthetic, locally pinned records.

Independently decode the exact single-precision TRR coordinates and inspect
bond and explicit-link distances over all 20 frames. For one analysis choose a
valid maximum bond length between observed early and later distances; for
another choose a valid maximum link length the same way. Calculate each bound
from the recorded values before invoking the corresponding analysis, retain
the exact binary64 policy bytes and expected first violating frame, and require
at least a `1e-6` Å separation from every tested distance. Both policies must
accept all frames through the simultaneous jump and fail on a later frame.
Check the specific geometry error, failed analysis record, and absence of a
published completed report; record any retained temporary report and its
actual sampled steps without treating it as completed output.

Create two separate controlled wrapped captures with the same six-atom Amber
topology, selections and 30 Å cubic cell, using near-zero seeded velocities.
One fixture places a bonded pair at a half-cell x separation with that bond's
equilibrium length set to 15 Å; the other places an assembly link at a
half-cell x separation while keeping all bonds at their 1 Å equilibrium.
Record the actual decoded binary32 coordinates and check the half-cell tie
against the algorithm's numerical margin. Require the corresponding specific
ambiguous-bond and ambiguous-link errors, failed records, and no published
completed reports. These ambiguity fixtures need not contain the multiaxis
jumps; distinguish them from the valid simultaneous-crossing source.

On the valid source, separately test wrong record and policy digest arguments,
an altered source trajectory, an altered offline trajectory snapshot, an
altered policy snapshot, and wrong offline verification pins. Check that
creation failures do not create an output directory when rejected before
publication, that verification failures do not alter the valid record or
report, and that restoring the exact bytes restores successful verification.
The trajectory has no independent trajectory-pin argument: its identity is
bound through the source record and snapshot checks. Never rewrite a record to
make a modified trajectory appear genuine. Preserve each command, exit code,
error, file identity and pre/post-restoration hash. Keep temporary trajectories
outside the repository. Local pins check consistency, not producer
authentication; these are software diagnostics, not study validation.
