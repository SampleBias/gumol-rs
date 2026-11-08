# Seed-batch CSVR kinetic-energy investigation

**Result: all 120 prespecified analytical checks passed.** The checks cover
four new hash-selected seed batches and the two historical seed ranges for
each engine, after one and 100 thermostat steps. A post-hoc comparison found
that, within each engine and for the reused labels, the force-free and earlier
interacting runs had highly correlated final kinetic energies. This is
consistent with a strong influence of the sampled thermostat stream in those
specific runs; it does not establish why the engine ensemble estimates
differed or validate production dynamics.

The [protocol](CSVR_SEED_BATCH_ANALYTICAL_PROTOCOL.md) defines two force-free
constrained dimers in a fixed cell, with translational-only initial velocities.
Gumol's actual CSVR thermostat and pinned GROMACS v-rescale were tested
against an independently evaluated noncentral chi-square conditional
kinetic-energy law. Each new batch contained 1,024 labels per engine; the
historical batches contained 512 and 2,048 labels per engine. The
[seed generator](../../../generate_phase02_csvr_seed_batches.py) uses
domain-separated SHA-256 and rejects collisions. Reproducible, distinct labels
do not by themselves prove independent random streams.

For each batch, engine and time, the sample mean, unbiased variance and three
CDF values passed the predeclared six-standard-error investigation bounds.
The largest absolute standardized discrepancy was approximately `2.856`.
The no-thermostat GROMACS control showed no recorded kinetic-energy drift.
The [machine record](csvr-seed-batches-reference.json) contains the analytical
values, per-check statistics, seed and input identities, settings, and a hash
of the temporary artifact manifest. Raw energy records and that manifest live
in temporary storage; their availability is not guaranteed.

At 100 steps, the analytical mean was approximately `1.762 kBT`. For the
reused 512-label ranges, the Gumol and GROMACS sample means were approximately
`1.818` and `1.663 kBT`; for the 2,048-label ranges they were `1.768` and
`1.801 kBT`. The 512-label GROMACS mean was about `2.86` analytical mean
standard errors below the expectation, within the prespecified bound. These
are selected, post-discrepancy ranges; the check is not a proof of seed
independence or a general equivalence test.

The [post-hoc cross-fixture audit](csvr-cross-fixture-seed-audit.json)
matched the same labels **within each engine**, verified the saved artifact
hashes and GROMACS seed settings, and compared the force-free energies with
the earlier variable-cell interacting results. Final kinetic-energy
correlations were at least `0.999998` in both historical batches and engines;
correlations with the selected interacting velocity components were at least
`0.984`. The two engines' streams were not paired. This association is
descriptive and does not identify a unique cause or establish that their
underlying distributions are identical.

For one representative GROMACS label from each batch, a separate
[velocity-output audit](csvr-seed-velocity-audit.json) confirmed the
translation-only velocities remained uniformly scaled, their kinetic energy
matched the reported energy, and the energy trajectory reproduced the
original output. This audit was selected after the main comparison and is not
independent application validation.

The earlier failed 64- and 512-seed comparisons and passing follow-ups remain
recorded in the [targeted result](CSVR_MULTISEED_TARGETED_RESULT.md). This
force-free kinetic marginal does not validate stochastic coordinate sampling,
the interacting pressure-coupled ensemble, the legacy barostat, POPC, WALP23,
the study systems or the completed application. Reviewer selection remains
deferred.
