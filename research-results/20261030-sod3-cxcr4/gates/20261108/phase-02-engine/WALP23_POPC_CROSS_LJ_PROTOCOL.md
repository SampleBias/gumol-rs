# WALP23/POPC cross Lennard-Jones audit

The repaired assembly preserved source and peptide internal A/B coefficients,
but that audit did not check the newly created peptide–environment type pairs.
For every distinct peptide and retained-environment Amber atom-type pair,
reconstruct the Lorentz–Berthelot cross coefficients from the exported
particle sigmas and epsilons and compare both A and B values to the combined
Amber parameter table. Require `1e-8 + 1e-6 |expected|` in Amber coefficient
units, including zero-epsilon cases; reject non-finite or unsupported table
entries. Check the repaired topology hash first. This is a parameter-mixing
audit, not independent validation of the chosen force fields or membrane.
