# Periodic read-back follow-up for full POPC pressure

The [matched-state attempt](full-popc-gromacs-matched-pressure-20261109.json)
failed its literal coordinate read-back: GROMACS wrapped atoms into the cell,
so some components differed by a full box length. Preserve that failure.
Repeat the same source-topology evaluations and pressure criteria, but check
read-back differences using the minimum-image convention for the recorded
orthorhombic cell, requiring every component within 1e-7 nm. Report both the
maximum unwrapped and periodic difference and the count of atoms that were
wrapped. Continue to reject ambiguous bond images and inconsistent molecular
cycles in the independent molecular reconstruction. This is a separately
specified periodic-equivalence check, not an independent configuration or
confirmation of ensemble behavior.
