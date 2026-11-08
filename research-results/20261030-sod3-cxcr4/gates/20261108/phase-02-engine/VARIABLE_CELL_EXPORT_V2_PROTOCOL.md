# Verified variable-cell series export v2 for the POPC screen

Add a distinct opt-in CLI operation `verified-variable-cell-series` with a
schema-version-2 JSON response. Preserve the existing `verified-cell-series`
fixed-cell operation and schema-version-1 response without modification.
Require both independently supplied source-run and offline-analysis SHA-256
pins. Accept only the bounded experimental controlled Amber source capture v5
and variable-cell offline analysis v4. Run their existing full verification,
including the captured per-frame cell trace, before and after extraction.
Read the pinned offline TRR snapshot, verify frame/time/cell consistency and
snapshot identity, then return the per-frame in-plane cell vectors and times,
source identities, exact experimental pressure profile and cell-trace policy.
Reject unsupported versions, mismatched profile, non-orthorhombic or invalid
cells, altered trajectory/record bytes and missing pins. Write no files.

Extend the research POPC numeric-screen adapter to accept strict v2 variable
exports as well as existing v1 fixed exports, keeping the versions distinct and
rejecting a mixture of fixed and variable replicas. Preserve the exact export
hash, source/analysis identities and clear limitations. Test one real variable
Amber capture end-to-end, mismatched and changed pins/files, malformed policies,
synthetic five-replica variable cases, and rejection of the short real capture
by the 50 ns requirement. Existing fixed-cell exports and their tests must
continue to work. Synthetic passes test the calculation only; no captured short
run or exported JSON proves a membrane or production gate.

Source and export hashes attest consistency only relative to trusted external
pins; JSON is unsigned, and the caller must independently establish the
identity and trustworthiness of exact export bytes. Sequential rechecks cannot
exclude a concurrent writer changing bytes between reads. This path does not
establish composition, leaflet counts, equilibration, independent replicas or
thermodynamic validity. The current experimental pressure profile and 10,000
step / 128 atom limit remain unsuitable for the required POPC production run;
at the intended 2 fs step, 10,000 steps cover only 20 ps.
