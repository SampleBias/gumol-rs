# Exploratory WALP23/Lipid21 POPC assembly

Prepare, but do not equilibrate or run dynamics on, one exploratory combined
system using the pinned cleaned capped WALP23 scaffold and the previously
source-checked full Lipid21 POPC/water Amber conversion. The peptide uses
ff14SB; the lipid parameters remain those of the retained Lipid21 conversion.
This combination is a candidate for evaluation, not a production
force-field decision or a claim of compatibility.

Align the peptide's principal C-alpha axis with the membrane normal, orient
the N-to-C direction toward positive z, and place its C-alpha centroid at the
in-plane cell center and the median source phosphorus z. Use periodic
minimum-image heavy-atom distances. Remove complete lipid molecules whose
closest heavy atom to the peptide is below 2.5 Å. Remove the nearest remaining
lipids on the other leaflet as needed to make the numbers removed from the two
leaflets equal; cap the removal at eight lipids per leaflet. Remove complete
waters whose oxygen lies within 2.5 Å of a peptide heavy atom. Retain all other
source molecules and the source cell. Require at least 20 waters per remaining
lipid, no cross peptide/retained-environment heavy-atom distance below 2.5 Å,
and a cell larger than twice the 1 nm cutoff. Record all source atom mappings,
removed molecule indices and leaflet counts, positions, construction steps,
hashes and any failure.

Audit every retained particle mass, charge, LJ sigma and epsilon against its
source (absolute tolerance 1e-8 in the respective OpenMM units), all retained
nonbonded exception pairs and their parameters at the same tolerance, and all
retained Amber A/B Lennard-Jones type-pair coefficients using `1e-8 + 1e-7
|source|`. Require the peptide's independent ff14SB nonbonded particle and
exception values to survive as well. Check every retained bond, angle and
periodic torsion against the corresponding source, including multiplicities
and parameters, using absolute tolerance 1e-7 plus relative tolerance 1e-7.
Reject added cross-molecule exceptions or missing/extra bonded terms. Limit the
preparation child to one CPU thread, 2 GiB address space and 180 seconds.

This insertion can leave steric, electrostatic and membrane packing defects.
A passing assembly audit is not an energy minimization, equilibration, force
comparison, peptide-tilt measurement, membrane validation, production
ensemble or approval to run a physical benchmark. If any parameter cannot be
preserved by the chosen converter, retain the failure and do not use the
result as a simulation input.
