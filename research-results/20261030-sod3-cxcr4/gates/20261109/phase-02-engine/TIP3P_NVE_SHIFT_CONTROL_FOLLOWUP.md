# TIP3P NVE cutoff-shift control follow-up

After the initial NVE analyses pass, extract the cutoff-shift calculation into
a testable helper. Test a two-particle Lennard-Jones cutoff crossing against
an independent OpenMM energy calculation: the raw energy must exhibit the
cutoff jump, while the corrected energy must be continuous to 1e-5 kJ/mol
across distances 0.699999 and 0.700001 nm. Check intramolecular exclusions
and periodic imaging in the helper tests. Repeat the existing two NVE
reference analyses with unchanged inputs and acceptance limits and require
identical reported maximum shifted energy deviations within 1e-9 kJ/mol.
Preserve the prior validator and results. These checks do not validate an
ensemble or expand the scope of the original trajectory test.
