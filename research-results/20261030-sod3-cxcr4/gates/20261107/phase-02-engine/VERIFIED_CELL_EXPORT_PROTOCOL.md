# Verified fixed-cell trajectory export for the POPC numeric screen

Connect the existing completed offline-analysis record and its pinned TRR
snapshot to a read-only cell-series export. Require independently supplied
SHA-256 digests for both the source run record and offline-analysis record.
Run existing source and analysis verification before and after walking the
recorded segment; verify the trajectory snapshot identity, frame schedule,
atom count, finite data and final capture as in the existing verifier. Export
the verified fixed-step times and orthorhombic cell vectors in Å as one JSON
response. Reject altered records, snapshots, unsupported cells and incomplete
or non-integrated captures. The export does not create or overwrite files.

Provide a separate read-only adapter that accepts five distinct externally
pinned export files plus caller-supplied replica IDs, seeds, equilibration
times, leaflet counts and temperature. Check the complete export schema,
source/analysis pin flags, unique run and capture identities and exact export
file hashes. Construct the existing POPC numeric-screen manifest from their
recorded frame times and vectors, then apply its unchanged criteria. Record
which exact export bytes were consumed. Tests use synthetic short controlled
runs and fabricated adapter inputs to exercise matching, corruption, missing
pins, duplicate sources and the 50 ns duration requirement.

The present controlled capture only supports a fixed cell and at most 10,000
steps, so it cannot supply the five variable-cell 50 ns production trajectories
needed for the actual POPC gate. File hashes establish integrity only relative
to independently trusted pins; exported JSON is not signed or authenticated.
The adapter cannot establish lipid composition, leaflet membership, physical
settings, equilibration, independent seeds or scientific validity. Sequential
rechecks narrow but do not eliminate concurrent-writer race windows. Never
label a numeric pass as a completed membrane or study-readiness gate.
