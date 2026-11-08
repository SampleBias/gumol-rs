# Variable-cell isolated research analysis record v1

Define a separate `experimental-variable-cell-offline-analysis`, schema 1. It
accepts only the previously implemented `experimental-variable-cell-research`
source record, never a fixed-cell isolated Amber record or a user-supplied
unverified trajectory. Require the source record digest from the caller. First
verify the source and capture exact bounded copies of `record.json`,
`trajectory.trr` and `trace.json` inside a new analysis directory; verify those
copies against the original source digest and repeat source verification.
Compute the in-plane cell area in Å² for every frame from the independently
decoded TRR. This is box geometry for the synthetic fixture; no topology,
selections, membrane, area-per-lipid or biological observable is inferred.

Publish a separate completed v1 record binding the source-record digest, the
three snapshot file identities, the exact result JSON identity, frame count,
analysis mode, workflow and protocol identities. Verification requires externally supplied
source and analysis-record digests, re-verifies the snapshots, independently
recomputes every result, compares exact results and output identities, and
rechecks the analysis record. The output directory must not exist. A failed
run before linking the record leaves no completed record; an error or crash
after linking may leave a visible record with uncertain durability. Callers
must treat such an operation as failed and verify any surviving record using
independent pins. Preserve finite positive orthorhombic cells and all per-frame
steps and times. Refuse unsupported source and analysis versions and corrupted
or mismatched pins, snapshots and output.

This is an isolated **research** analysis schema, not schema 4 of Gumol's
existing Amber `offline-analysis`; the source is the bounded, force-driven,
synthetic variable-cell fixture. Do not loosen `walk_segment`, accept the
research source as an Amber capture, or label this a POPC gate. The source
producer and its decoder remain trusted code; external hashes provide integrity,
not authentication, and sequential checks cannot exclude concurrent writers.
For a future integrated Amber implementation, use new capture and offline record
versions, explicit barostat and coordinate/thermostat settings, independently
pinned inputs and executable, per-frame variable-cell geometry, matching final
state, time and segment identities, and backward-compatible rejection rules.
Do not allocate those version numbers until that producer is implemented.
