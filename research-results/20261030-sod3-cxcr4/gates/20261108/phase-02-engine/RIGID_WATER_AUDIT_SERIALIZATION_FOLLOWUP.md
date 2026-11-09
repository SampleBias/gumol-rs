# Rigid-water audit serialization follow-up

The [initial audit](rigid-water-import-audit-20261109.json) constructed the
full POPC constraint list but failed while serializing a NumPy integer
counter. Preserve that failure and repeat the same protocol after converting
that counter to a Python integer. All scientific checks and resource limits
are unchanged.
