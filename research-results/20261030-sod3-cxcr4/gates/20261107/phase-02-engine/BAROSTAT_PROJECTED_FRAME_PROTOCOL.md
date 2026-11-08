# Exploratory projection-aligned comparison of the failed water test

The original held-out matched-time water test failed its position limit. The
subsequent moving-water pressure-on/off control found that GROMACS saves its
first-step water coordinates after scaling an already projected geometry.
Use this observed phase difference as a post-hoc hypothesis to examine the
previously recorded water frames; do not relabel the failed test as passing.

For each 1 and 2 fs case in `barostat-feedback-candidate-initial.json`, apply
an independent dense three-distance, mass-weighted position projection to
each GROMACS saved frame. Use each preceding independently projected reference
frame as the old constraint direction, starting from GROMACS frame zero. Use
the reported frame cell for minimum images. Compare every projected coordinate
with the archived experimental Gumol candidate at the same timestamp and
record the maximum absolute component error. Also record the original
unprojected discrepancies as a sensitivity control. The previously used
`1e-5 Å` position limit is an exploration threshold here because the projection
was chosen after the original failure. Require finite, well-formed four-frame
data, expected timesteps, masses, cells and target geometry, and independently
check the reconstructed constraints.

This is an offline derived-state comparison, not a pressure algorithm,
independent application validation, or a replacement for comparing the actual
recorded trajectories. In particular it does not establish whether the two
engines evaluate forces or pressure at equivalent internal stages. Keep the
experimental candidate withdrawn unless a separate prospective physical and
timing validation establishes a consistent convention.
