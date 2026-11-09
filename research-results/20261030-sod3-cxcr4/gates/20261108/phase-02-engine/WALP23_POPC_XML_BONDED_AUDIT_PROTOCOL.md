# WALP23/POPC bonded terms against the independent ingredients

The independently assembled OpenMM reference has fewer bonded-force entries
than the combined Amber export. Audit the lists rather than assuming the
difference is harmless. Reconstruct every retained membrane bond, angle and
periodic torsion from the original source Amber system and every peptide term
directly from the ff14SB XML system. Map them to the combined atom order and
require each term, multiplicity and parameter to occur in the exported Amber
system within `1e-7 + 1e-7 |reference|` in the corresponding OpenMM units.
Allow additional terms only when their force constant is at most 1e-12 in the
same units, and report their counts by type. Reject missing, changed or extra
nonzero terms. Pin both ingredients, the assembly, reference result and audit
script; use a 2 GiB address-space cap and 180-second wall limit.

This is a static parameter audit of the assembled force field, not evidence of
correct lipid force-field derivation, membrane equilibration, pressure or an
ensemble.
