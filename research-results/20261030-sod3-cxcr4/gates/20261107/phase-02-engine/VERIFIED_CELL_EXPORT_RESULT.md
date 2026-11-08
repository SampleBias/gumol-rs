# Verified fixed-cell export to the POPC numeric screen

**Result: the fixed-cell data path and its rejection controls passed; the
membrane gate remains open.** The [protocol](VERIFIED_CELL_EXPORT_PROTOCOL.md)
adds a read-only CLI export that re-verifies a controlled source and offline
analysis with both record digests, reads the verified TRR frames and reports
fixed-step times and fixed orthorhombic cell vectors. A separate adapter checks
five externally pinned exports and feeds their vectors into the existing POPC
numeric screen. The [CLI contract](../../../../../docs/AGENT_CLI.md) describes
the command, adapter manifest and integrity limitations.

A release-build [workflow smoke test](../../../test_verified_popc_real_capture.py)
created five separate short controlled run records, performed offline
analysis, exported the real cell vectors, and consumed each export in the
adapter. The combined screen correctly rejected them for spanning less than
50 ns. Its [result record](verified-cell-real-capture.json) records the binary,
test and adapter hashes and run/export hashes; temporary input, trajectory and
output files were removed after the test. The test derives its own pins, so it
does not demonstrate independent authentication. Synthetic unit tests cover a
numerical pass, tampering, duplicate sources and JSON keys, incompatible
schedules/cells, missing pins and insufficient time. The CLI integration test
also rejects altered source or analysis pins, changed analysis record bytes,
and changed TRR snapshot bytes.

The release integration suite passed before a final iteration-style cleanup;
the affected CLI integration test and five-capture workflow were rerun after
that cleanup and passed. Formatting, CPU workspace clippy and binary check
also passed, with existing workspace warnings. GPU tests did not run. The
existing CSVR ideal-gas distribution regression passed for three seeds and
three unconstrained system sizes; it is not a constrained or membrane test.

An initial export test failed because a nominally orthorhombic cell contained
roundoff-sized off-diagonal values. No result was published. The documented
[setup correction](VERIFIED_CELL_EXPORT_SETUP.md) retains the original vectors
and permits off-diagonal values only up to 1e-10 Å; the corrected test passed.

The JSON export is not signed, and independent trust in the exact record and
export bytes remains the caller's responsibility. Rechecks narrow but do not
eliminate concurrent-writer races. The adapter cannot establish lipid identity,
composition, physical settings, equilibration, seed independence or valid
sampling. Current controlled captures are fixed-cell and limited to 10,000
steps; they cannot supply the required variable-cell 50 ns replicas. No
production thermostat, membrane observable, WALP23 or study system is
validated by this result.
