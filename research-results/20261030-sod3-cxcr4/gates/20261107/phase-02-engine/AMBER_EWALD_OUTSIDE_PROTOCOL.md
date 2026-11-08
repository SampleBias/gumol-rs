# Phase 2: electrostatic exceptions beyond the cutoff

Predeclared stress test using the same charged six-atom setup, electrostatics,
reference engine, two scaling values, force and energy-change criteria, and
negative controls as `AMBER_EWALD_PAIRS_PROTOCOL.md`, but with the distinct
fixed configurations in `amber-ewald-pairs-outside-fixture.json`. In each
frame both the explicitly excluded 1–5 pair and the scaled 2–5 pair exceed
the 1 nm direct-space cutoff. The zero-strength chain is intentionally
stretched to isolate this algorithmic boundary; it is not a realistic model.

Compare all 144 force components and six energy changes against the reference.
Both the wrong-SCEE and removed-exclusion controls must be detected using the
unchanged frame-0 reference. Record failures without adjusting these positions
or limits. Any implementation repair requires repeat validation on a new,
independently fixed case as well as this regression case.
