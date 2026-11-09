# Capped WALP23/water XML-to-Amber static comparison

Use the [restrained-cleaned peptide scaffold](walp23-scaffold-cleanup.json),
restore OpenMM's `NH2` PDB name to the ff14SB `NHE` template, and add TIP3P
water with 1.1 nm cubic padding, seed 20261108 and no added ions. This is a
water-only engineering test; it is not a proposed study condition. Construct
the reference directly from OpenMM ff14SB/TIP3P XML templates and separately
export the resulting topology to Amber with ParmEd, explicitly preserving
particle masses. Require 500–15,000 waters, a box larger than 2 nm in every
direction, matching atom order/names, charges within 1e-6 e and masses within
1e-4 Da, a neutral system, complete caps and finite parameters.

Use serialized Amber positions for both arms, a 1 nm unshifted cutoff, no
dispersion correction, no constraints, and periodic electrostatics. Compare
Gumol CPU order-6 PME, 0.05 nm target spacing and requested accuracy 1e-9
against independently parameterized OpenMM Reference direct Ewald at 1e-10.
Require every force component to meet `0.01 + 0.0001 |reference|` kJ/mol/nm
and absolute energy to meet `0.01 + 0.00001 |reference|` kJ/mol. Check the
reference at 1e-9 against 1e-10 using `1e-5 + 1e-7 |reference|` for each
force component and energy, in the corresponding kJ/mol units. A reference
control with all particle charges halved and exception charge products
quartered must cause at least one force-component failure. Require finite
results and record exact atom counts, resource usage, versions and hashes.

Bound each computational subprocess to one CPU thread, 2 GiB address space
and 180 seconds. This is a single idealized, cleaned, water-only WALP23 state;
it does not validate its membrane insertion, Lipid21 protein/lipid
compatibility, dynamics, observables, ensemble or production settings. The
choice of ff14SB is a test fixture and not a production force-field decision.
