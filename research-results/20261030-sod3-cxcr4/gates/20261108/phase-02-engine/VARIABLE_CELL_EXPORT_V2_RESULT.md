# Verified variable-cell export v2

**Result: the experimental variable-cell export reaches the POPC numeric
adapter; the POPC and production gates remain open.** The
[protocol](VARIABLE_CELL_EXPORT_V2_PROTOCOL.md) adds the distinct
`verified-variable-cell-series` CLI operation. It accepts only a completed
experimental Amber variable-cell capture and schema-4 offline analysis,
requires both caller-supplied record digests, rechecks the source and analysis,
verifies each captured cell against the TRR snapshot, and emits a schema-2 JSON
series with the exact experimental profile and trace policy. The existing
fixed-cell operation retains its schema-1 response and rejects variable-cell
inputs; the new operation rejects fixed-cell inputs.

The research adapter accepts five pinned v2 variable-cell exports or five v1
fixed-cell exports and rejects mixed modes. It uses result schema 2 for
variable exports and retains its schema-1 fixed-cell result. Synthetic tests exercise changing
cell areas, unsupported profiles, mismatched modes and file/pin failures.
A separate [real-capture smoke record](variable-cell-popc-real-capture.json)
uses five two-step Amber runs and reaches the adapter; the existing 50 ns
requirement correctly rejects them. Its pins were derived by the test itself,
not independently authenticated. The fixture contains two dimers, not a
membrane; its supplied lipid counts are deliberately only test metadata.
No raw trajectories are stored in the repository.

Record and export hashes establish integrity only relative to independently
trusted pins. The JSON is unsigned, and sequential rechecks cannot exclude
concurrent writers. The adapter cannot establish lipid composition, leaflet
counts, equilibration, physical settings or replica independence. The
experimental producer is bounded to 128 atoms and 10,000 steps and uses
unvalidated diagnostic pressure coupling. At the intended 2 fs step that
limit is 20 ps, far shorter than the required 50 ns POPC production replicas.
A numeric screen pass would not complete the
membrane or study gate.

The protocol's duration limitation was clarified after the initial smoke test
to state the 2 fs assumption explicitly; no numerical criterion changed.
