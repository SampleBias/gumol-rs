# Constrained CSVR kinetic-energy comparison with GROMACS

**Result: the prospective kinetic-energy checks passed; production
thermostat validation remains open.** The [protocol](CSVR_MULTISEED_GROMACS_PROTOCOL.md)
compared fixed-cell, force-free constrained dimers using five thermostat seeds
in Gumol and pinned double-precision GROMACS 2024.5. Each trajectory retained
10,000 correlated samples over 200 ps after 40 ps equilibration. Numeric seeds
are recorded but the engines use different random streams.

The pooled Gumol mean and population variance of K/(kBT) were 4.9414 and
4.9202; GROMACS gave 4.9995 and 4.9274. The analytical canonical expectation
for each is 5. All 15 predeclared checks for means, variances and three CDF
points passed. The [machine-readable evidence](csvr-multiseed-gromacs-reference.json)
contains individual-replica summaries, all checks, source and executable
hashes, commands, warning information and temporary artifact hashes. Raw
energies and logs are kept only in the specified temporary artifact directory,
which may be cleaned up. The investigation limits are not confidence intervals:
sampled steps are correlated and the sample count is not an independent count.

GROMACS reported ten kinetic degrees of freedom and the expected single warning
about deliberately disabled COM removal. It used its modular velocity-Verlet
path and LINCS; Gumol used velocity Verlet with SHAKE/RATTLE. A prior
[single-seed setup](CSVR_MULTISEED_GROMACS_SETUP.md) used the same settings;
the final comparison is therefore not wholly held out. The acceptance limits
were declared before setup and were not changed.

After the first comparison passed, the validator was strengthened to check the
processed GROMACS thermostat, integration, seed and constraint settings for
each replica. The [initial result](csvr-multiseed-initial-reference.json) and
its [validator](csvr-multiseed-initial-validator.py.txt) are retained. The
strengthened comparison was repeated with the same inputs and seeds, and all
checks passed with identical pooled statistics; it is a repeat, not a new
independent held-out comparison.

This result concerns only a kinetic-energy marginal in a tiny, force-free,
fixed-cell fixture. It does not establish coordinate sampling, interacting
systems, pressure-coupled CSVR, membrane physics, the actual study, or the
independent validation of the finished application.
