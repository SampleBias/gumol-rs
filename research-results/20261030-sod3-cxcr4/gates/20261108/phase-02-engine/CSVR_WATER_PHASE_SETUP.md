# Constrained-water reference setup

The first setup stopped before a numerical comparison because the
thermostat-off GROMACS control emitted one warning (the diagnostic Berendsen
barostat), while the harness required two. The control had no thermostat and
did not emit the disabled-COM warning expected from earlier dimer runs. The
[failed setup record](csvr-water-phase-initial-setup.json), its pinned original
[validator](csvr-water-phase-initial-validator.py.txt) and the temporary
GROMACS preprocessing transcript are preserved. The validator was initially
corrected to require one control warning and two warnings for thermostatted
runs. The thermostatted water setup also emitted only the barostat warning; the
second [failed setup](csvr-water-phase-retry-setup.json) and its
[validator](csvr-water-phase-retry-validator.py.txt) are retained. The check
now requires exactly one warning in both cases and verifies that `comm-mode`
is disabled. Absence of a warning is not evidence that COM drift is safe.
No physical settings or comparison thresholds changed.
