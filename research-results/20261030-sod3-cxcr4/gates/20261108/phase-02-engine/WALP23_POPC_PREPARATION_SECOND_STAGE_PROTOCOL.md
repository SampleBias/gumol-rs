# Second bounded WALP23/POPC preparation stage

The [first successful 50-iteration stage](walp23-popc-preparation-budget-followup.json)
passed coarse screens but had a 4,869 kJ/mol/nm maximum unprojected force,
close to its 5,000 limit. Starting from its independently checked serialized
restart, perform a second 50-iteration OpenMM CPU stage. Keep the original
peptide-heavy-atom restraint targets and all other force field, constraint,
cell, time and 4 GiB address-space settings unchanged. Require another energy
decrease, finite data, the same 1e-4 constraint bound and 2 Å intermolecular
heavy distance, and a maximum unprojected force at most 2,500 kJ/mol/nm.
Record failure if any screen or resource limit is exceeded; do not call the
minimizer converged solely because these screens pass. Validate the resulting
serialized restart separately before using it.

This is still exploratory cleanup of an idealized assembly, not a validated
equilibration or a membrane/ensemble result.
