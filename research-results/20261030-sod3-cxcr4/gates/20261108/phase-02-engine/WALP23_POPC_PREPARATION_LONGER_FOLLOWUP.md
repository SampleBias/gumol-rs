# Longer bounded WALP23/POPC cleanup follow-up

The [second 50-iteration stage](walp23-popc-preparation-second-stage.json)
reduced energy and maximum force but failed its prespecified 2,500 kJ/mol/nm
force screen at 2,844 kJ/mol/nm. It did not write an accepted restart.
Preserve that failure and start again from the checked first-stage restart,
with the same physical settings, screens, 4 GiB address-space cap and
180-second wall limit, but at most 75 minimizer iterations. This follow-up is
motivated by the observed failure and is not a held-out confirmation. Require
separate read-back validation before using any resulting candidate.

Passing remains a coarse cleanup screen, not proof of minimizer convergence,
equilibrated membrane behavior or ensemble validity.
