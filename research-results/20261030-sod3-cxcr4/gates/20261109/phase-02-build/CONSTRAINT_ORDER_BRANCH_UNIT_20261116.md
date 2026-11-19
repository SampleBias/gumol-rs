# Branched constraint-order construction test

Before executing this test, add the same test-only code to separate baseline
and isolated candidate source copies. Construct a carbon center with three
hydrogens, keeping atom indices and coordinates fixed while adding its three
bonds in all six insertion orders. Repeat each order 32 times to exercise the
standard randomly seeded `HashSet`. Require the resulting SHAKE constraints to
be exactly `(0,1)`, `(0,2)`, `(0,3)` in that order for every construction.
Use separate Cargo target directories so a baseline test binary cannot be
reused for the candidate. Preserve the baseline and candidate source and test
hashes, logs, commands and exit codes. A baseline pass in one run cannot prove
ordering because of hash randomization. A candidate pass demonstrates only
construction ordering in this fixture, not numerical physics, pressure or
ensemble validity; retain the separate branched-system comparisons.
