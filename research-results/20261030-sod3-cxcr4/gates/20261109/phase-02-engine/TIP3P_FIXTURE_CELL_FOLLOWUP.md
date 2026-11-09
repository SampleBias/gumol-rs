# TIP3P Amber periodic-cell export follow-up

The first [trajectory capture](tip3p-molecular-trajectories.json) failed at
setup because the independently built Amber topology and restart omitted the
periodic cell. The earlier fixture audit checked coordinates and parameters
but did not check box serialization, so its reported pass was incomplete.
Preserve both records. Repeat fixture creation after explicitly setting the
1.55 nm orthorhombic box in the exported structure. Verify both Amber files
and the PDB contain the same cell within 1e-7 nm, in addition to all original
particle, exception, coordinate and charge checks. Retry the same 1 and 2 fs
trajectory protocol only if this corrected fixture passes. No scientific
settings or acceptance bounds change.
