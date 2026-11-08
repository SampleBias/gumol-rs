# Synchronized SETTLE pressure investigation: development result

**Status: investigation limits met, 07 Nov 2026.** The predeclared
[protocol](CONSTRAINT_PRESSURE_SYNC_PROTOCOL.md) used the previously studied
fixed-cell SETTLE/Lennard-Jones state at 0.1, 1 and 2 fs, without a thermostat
or barostat. Gumol's arithmetic mean of endpoint stresses plus the candidate
step-average constraint virial was compared with the arithmetic mean of the
two saved GROMACS endpoint pressure tensors. Every matched position, velocity,
physical force and pressure component met its investigation limit.

The largest pressure-component differences were `6.31e-6`, `6.23e-5` and
`1.24e-4 bar` at 0.1, 1 and 2 fs, respectively, below the predeclared
`0.005 bar` trigger. The [first observation](constraint-pressure-sync-initial.json)
is retained. The [repeated result](constraint-pressure-sync-reference.json)
adds stricter validation of numeric types and shapes; neither the physical
fixture nor the limits changed. The record includes each comparison,
commands, input and executable hashes, versions and reference values.

GROMACS `grompp` was run with `-maxwarn 0` and reported no warnings. It noted
that the neighbor-list update interval was below its suggested performance
setting. `mdrun` noted the small-system parallelism limit and that thread
affinity was not set. Intermediate trajectories and logs were written under a
temporary directory; their hashes are recorded, while the result JSON retains
the values needed to assess the comparison.

The pressure threshold was chosen after earlier exploratory work on this same
fixture. This is not a held-out scientific validation. Averaging saved endpoint
pressures does not establish an instantaneous pressure time level, and there
was no pressure coupling or cell scaling in this test. Constraint virial is
still not connected to either barostat; thermostat interaction, synchronized
variable-cell comparisons and realistic membrane validation remain open.
