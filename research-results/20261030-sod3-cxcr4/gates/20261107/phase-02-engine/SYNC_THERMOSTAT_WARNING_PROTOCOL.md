# Follow-up warning policy for the thermostat timing diagnostic

The original [thermostat protocol](SYNC_THERMOSTAT_PROTOCOL.md) allowed only
the Berendsen-barostat and disabled-center-of-mass-removal warnings. GROMACS
also warned that the Berendsen thermostat does not generate the correct kinetic
energy distribution, so preprocessing stopped before any reference trajectory
or numerical comparison. The [log](sync-thermostat-initial-grompp.log.txt),
[input](sync-thermostat-initial.mdp.txt), and
[validator](sync-thermostat-initial-validator.py.txt) are retained. Gumol's
1 fs diagnostic trajectory had already run, but no GROMACS comparison existed.

For this deterministic time-ordering experiment only, permit exactly those
three warnings: the Berendsen thermostat, Berendsen barostat and disabled
center-of-mass removal. Reject every other warning. The thermostat warning is
a production-relevant limitation: these calculations do not establish the
correct canonical distribution or approve a production thermostat. No physical
setting, timestep, sampling interval or numerical acceptance limit changes.
