# Thermostat scaling-bound investigation after failed comparison

The first thermostat comparison [failed](sync-thermostat-initial.json). Its
initial temperatures are approximately 0.54 K; the uncapped Gumol thermostat
therefore requests first-step velocity scales approximately 1.45 and 1.79 at
1 and 2 fs. Source inspection of the upstream [GROMACS 2024.5 thermostat](https://github.com/gromacs/gromacs/blob/v2024.5/src/gromacs/mdlib/coupling.cpp#L1312-L1341)
shows that it bounds the corresponding scale to `[0.8, 1.25]`. The pinned
conda binary is identified by hash, but its build source was not independently
verified byte-for-byte against the upstream tag. This is a plausible cause,
not proof of the entire trajectory discrepancy.

Add a separately named, explicitly opt-in reference-bounded thermostat path
to the synchronized experimental prototype. Compute the same Berendsen scale
as the existing Gumol thermostat and bound it to `[0.8, 1.25]` only in this
new path. Preserve the existing thermostat and uncapped prototype defaults.
Test the modified prototype on the same fixture and settings from the failed
[protocol](SYNC_THERMOSTAT_PROTOCOL.md), using the same two-timestep, 100-step
comparison and exact numerical limits. The same-fixture result is post-hoc
diagnosis, not an independent validation. Keep the original failure, source and
warning records; the three explicitly documented diagnostic-only GROMACS
warnings remain allowed.

If this repeat passes, independently test a new prospective moving fixture
before treating the bounded path as supported development evidence. Neither
result validates canonical sampling, a production thermostat, a pressure
ensemble, membrane behavior or the finished application.
