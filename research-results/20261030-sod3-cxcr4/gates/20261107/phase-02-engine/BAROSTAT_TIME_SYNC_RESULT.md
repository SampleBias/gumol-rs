# Matched-time constrained barostat comparison

**Result: failed.** The [prospective protocol](BAROSTAT_TIME_SYNC_PROTOCOL.md)
compares a force-free constrained dimer at matched timestamps with pinned
double-precision GROMACS, at 1 and 2 fs, for isotropic and reference-linear
semi-isotropic coupling. Both the [initial result](barostat-time-sync-initial.json)
and [repeat with strengthened output validation](barostat-time-sync-reference.json)
are retained with input and binary hashes. Each of the four repeat cases has
30 failed component checks.

Each GROMACS preprocessing run emitted one warning that Berendsen coupling
does not generate a strictly correct ensemble; it was explicitly allowed for
this short diagnostic and is not accepted as a production ensemble decision.

At 1 fs the largest box, position and scalar-pressure discrepancies were
`0.01333 Å`, `0.00360 Å` and `0.53276 bar`; at 2 fs they were `0.02667 Å`,
`0.00720 Å` and at most `0.26700 bar`. The respective predeclared limits were
`1e-6 Å`, `1e-5 Å` and `0.005 bar`. Velocities met their `1e-6 Å/fs` bound.
Gumol applies its first scale one integration step later in this setup; its
feedback pressure also omits constraint virial. The endpoint pressure and
reference pressure need not have the same time convention, so these facts do
not identify a single cause for every difference.

The [post-hoc exploration](barostat-impulse-candidate-exploration.json) compares
different timestamps. Twice the position impulse divided by volume was close
to one reference pressure for this dimer, while the sum of the two impulse
terms nearly cancelled. This is a hypothesis, not a matched-time validation or
an established pressure formula. The subsequent independent fixture and its
failure are documented in [the feedback result](BAROSTAT_FEEDBACK_RESULT.md).
