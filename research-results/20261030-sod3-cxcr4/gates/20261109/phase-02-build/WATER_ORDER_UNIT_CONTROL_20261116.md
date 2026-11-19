# Constraint-order unit control: prospective protocol

In separate copies of the baseline and candidate source, add the same test
without changing either production implementation. Construct 128 separate
three-site water systems, then require the symmetric SETTLE site's hydrogen
indices to be `(1, 2)` and the asymmetric SHAKE constraints to be in the order
`(0, 1)`, `(0, 2)`, `(1, 2)`. Run the identical test against both copies,
retaining its source, build commands, exit status and complete logs. The
baseline is a negative control expected to reveal unordered iteration; the
candidate should satisfy the explicit ordering. Since the baseline uses
randomly seeded hash sets, a baseline pass in a single execution is
inconclusive rather than proof of ordering.

This is a test of constraint-model construction, not a pressure, dynamics or
physical-accuracy reference. Retain earlier tests and failures, and do not
promote the candidate based on this check alone.
