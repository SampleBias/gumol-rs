# Rigid-water diagnostic checkpoint read-back

Read the pinned exploratory Amber diagnostic checkpoint and independently
recreate its constraints with explicit water H–H distances using the audited
topology and angle targets. Require finite coordinates, the original
orthorhombic cell, 30,976 atoms, 5,109 water H–H additions, and relative
distance errors at most 1e-4 over all 24,867 constraints after serialization.
Record the maximum error and input hashes. This is a serialization and
geometry check for an exploratory checkpoint, not a minimization, membrane
or production acceptance gate.
