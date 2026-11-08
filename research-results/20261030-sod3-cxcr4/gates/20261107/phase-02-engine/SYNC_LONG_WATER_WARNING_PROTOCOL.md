# Follow-up warning policy for the 100-step diagnostic

The original [protocol](SYNC_LONG_WATER_PROTOCOL.md) allowed only GROMACS's
Berendsen ensemble warning. The first preprocessing attempt was rejected
because it also warned that center-of-mass removal was disabled. The
[preprocessing log](sync-long-water-initial-grompp.log.txt),
[generated input](sync-long-water-initial.mdp.txt), and
[initial validator](sync-long-water-initial-validator.py.txt) are preserved.
Gumol had produced its 1 fs trajectory, but GROMACS preprocessing stopped and
no GROMACS trajectory or numerical comparison was produced.

For this short 0.1/0.2 ps deterministic diagnostic, keep center-of-mass
removal disabled in both codes so the declared equations and initial motion
remain matched. Permit exactly two GROMACS preprocessing warnings: the
already declared Berendsen ensemble warning and the warning that without
center-of-mass removal numerical rounding can accumulate center-of-mass
kinetic energy. Reject all other warnings. These allowances apply only to
this investigation and do not establish suitability for production.

All physical settings, output timestamps and numerical limits in the original
protocol remain unchanged. Record all comparisons and failures after this
warning policy is fixed.
