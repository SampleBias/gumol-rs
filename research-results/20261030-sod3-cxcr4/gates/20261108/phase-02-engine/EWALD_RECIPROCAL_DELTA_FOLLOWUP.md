# Post-hoc reciprocal-vector difference audit

After the first comparison, test whether the observed change between the
baseline and the long-axis candidate is explained by the reciprocal vectors
added by the candidate. Use the same pinned 8,273-atom Amber coordinates,
charges, cell and 1e-5 splitting parameter as the recorded comparison. Compute
the vector-set difference independently with a direct NumPy structure-factor
sum, using Gumol's documented Coulomb and unit constants. Compare the sum's
energy and every force component against the differences between the two Gumol
snapshots. Require absolute energy difference below 1e-4 kJ/mol and maximum
force-component difference below 1e-4 kJ/mol/nm. A match isolates the changed
reciprocal terms; it is not an accuracy or production-validation result.

This follow-up was specified after seeing the first comparison and is not a
held-out validation. The independent OpenMM comparison, its failed 1e-5
tenfold force-improvement criterion and all prior limitations remain intact.
