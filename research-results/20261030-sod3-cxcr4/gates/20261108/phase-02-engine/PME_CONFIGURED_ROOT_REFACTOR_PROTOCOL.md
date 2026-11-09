# Repository PME result reproduction after input validation refactor

After moving Amber option validation into a helper and adding a non-Amber
TOML guard, rebuild the repository diagnostic and repeat seed 13061 at the
original `1e-5` and follow-up `1e-9` requested accuracies. Use the same
fixture, solver settings, single-thread limits, OpenMM Reference and bounds.
Verify archived prior stdout and fixture hashes before running. Require
energy to agree with each earlier repository output within `1e-7 kJ/mol` and
every force component within `1e-8 kJ/mol/nm`. Require the original `1e-5`
reference comparison to remain failed and the `1e-9` comparison to remain
passed. Record both signed differences and errors, exact source and executable
hashes, resource use, and any failures. These are repeatability checks on a
single reused state; neither result independently validates a force field,
pressure, membrane or production setting.
