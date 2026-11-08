# Targeted 2 fs CSVR and variable-cell investigations

**Result: the new studies disagree in their point estimates; the larger
replication passes the selected interval checks, but the earlier failures
remain unresolved.** The [targeted protocol](CSVR_MULTISEED_TARGETED_PROTOCOL.md)
specified a 512-seed-per-engine comparison of the original interacting-dimer
fixture and an exploratory 128-seed comparison of a different geometry. Both
used separate, disjoint seed-label ranges for Gumol and pinned GROMACS, and
analyzed the engines as unpaired ensembles.

In the original fixture, the [512-seed record](csvr-multiseed-targeted-reference.json)
failed seven original point-estimate checks: three positions and four
velocities at step 100. The three previously failed velocity components
differed by `+0.0262` to `+0.0282 nm/ps` (Gumol minus GROMACS), exceeding
the `0.02 nm/ps` investigation bound. Their uncertainty intervals also
extended outside the bound. This sign is opposite the initial 64-seed
failure; the earlier 256-seed point-estimate follow-up passed. On the
different `slanted` geometry, three position point-estimate checks failed;
its velocity point estimates remained within the original bounds. The latter
128-seed run is exploratory and was not powered as an equivalence test.

After observing the 512-seed result, a separately specified
[replication](CSVR_MULTISEED_REPLICATION_PROTOCOL.md) used 2,048 new labels
per engine on the original fixture. The [record](csvr-multiseed-replication-reference.json)
passed all original point-estimate checks and all three targeted interval
checks:

| Step-100 velocity | 512-seed difference, nm/ps | 2,048-seed difference, nm/ps | 2,048-seed interval, nm/ps |
| --- | ---: | ---: | ---: |
| C1 x | `+0.02748` | `-0.00437` | `[-0.01308, +0.00435]` |
| C2 y | `+0.02617` | `-0.00418` | `[-0.01247, +0.00412]` |
| H2 y | `+0.02816` | `-0.00449` | `[-0.01342, +0.00444]` |

Intervals use the prespecified `2.15` multiplier on the unpaired standard
error. All three replication intervals fit within the investigation margin
`(-0.02,+0.02) nm/ps`; the 512-seed intervals did not. Their interpretation
depends on the stated assumptions about seed samples and distributional
approximation. The margin was adopted from the earlier investigation, not
approved as a production acceptance margin. These selected endpoints, one
time and one fixture cannot establish equivalence of the full dynamics.

The [post-hoc seed-order audit](csvr-seed-order-audit.json) checks hashed raw
velocity and kinetic-energy artifacts, reproduces the recorded ensemble means
and reports descriptive lag-one and same-index correlations. It does not
establish independence or explain the differing results. Six selected seed
pairs were rerun in a separate [reproducibility audit](csvr-seed-repro-audit.json);
their extracted states and observables repeated exactly in this environment.
This checks repeatability, not independent scientific validation. The first
reproducibility [record](csvr-seed-repro-audit-first.json) and its
[validator](csvr-seed-repro-audit-first-validator.py.txt) are retained; the
repeat strengthened the loaded reference binary and library identity checks.
The first
seed-order audit is [preserved](csvr-seed-order-audit-first.json). A later
audit initially [failed](csvr-seed-order-audit-unit-failure.json) because
its velocity-to-energy calculation omitted Gumol's mass/Avogadro conversion
factor; the [exact failed validator](csvr-seed-order-audit-unit-failure-validator.py.txt)
is retained. Correcting the conversion to the pinned Gumol constants made the
velocity-derived and recorded kinetic energies agree, without changing the
scientific comparisons or limits.

The pre-existing 64-seed failure and 256-seed follow-up remain in the
[earlier result](CSVR_VARIABLE_CELL_RESULT.md). These tests do not establish
why the estimates differ, validate long-time CSVR/pressure sampling, repair
the legacy barostat, validate POPC or WALP23, or authorize study production.
Reviewer selection remains deferred. Raw trajectories and logs are in
temporary storage; the records retain their hashes and aggregate checks.
