# Constrained CSVR conditional-moment result

**Result: the targeted analytical comparison passed; production thermostat
validation remains open.** The [prospective protocol](CSVR_CONSTRAINED_PROTOCOL.md)
uses two constrained force-free dimers, three seeds, two coupling times, two
initial kinetic energies and 100,000 thermostat draws per case, each starting
from the same reset velocity state. The independently calculated noncentral chi-square reference predicts
the conditional kinetic-energy mean and variance with ten degrees of freedom.
All 12 cases passed their predeclared asymptotic six-standard-error bounds. The largest
absolute deviations were 3.21 standard errors for the mean and 1.22 for the
variance. The wrong 12-degree mean is at least 22.6 mean standard errors away
in the specified sensitivity cases. The [machine-readable evidence](csvr-constrained-reference.json)
records all cases and source and binary hashes.

The same fixture also ran 100 constrained velocity-Verlet and CSVR applications,
checking finite velocities, bond lengths and tangent velocities. The explicit
per-step finiteness and tangency assertions were added after the initial
moment comparison, then the run and comparison were repeated without changing
the prescribed statistical limits. Unit tests reject altered moments, wrong
degree metadata and non-finite constraint measurements.

The reference concerns one thermostat operation with reset initial states;
it is not an independent MD-engine trajectory comparison. The 100-step
integration is a constraint smoke test without a statistical reference. Neither
result validates integrator splitting, constrained ensemble sampling,
pressure-coupled CSVR, membrane observables or the actual study systems.
