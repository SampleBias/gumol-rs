# Orthorhombic export tolerance: setup correction

The first controlled-run export test rejected a nominal orthorhombic cell
because its decoded matrix contained nonzero floating-point off-diagonal
components. No cell series was emitted. Requiring exact zero was too strict
for the encoded 90° cell.

For the repeat, retain the decoded in-plane vectors without rounding or
normalizing them, but require every off-diagonal cell-matrix component to have
absolute magnitude at most `1e-10 Å` and all diagonal lengths to be finite
and positive. Apply the same bound in the adapter. This is a numerical
representation tolerance for the fixed orthorhombic export, not support for
triclinic cells. Keep all other source, record, duration and trust checks.
