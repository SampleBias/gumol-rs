# WALP23 restrained scaffold cleanup

The [capped heavy-atom scaffold](walp23-scaffold-amide-followup.json) passed
the initial 0.8 Å gross-overlap check, but its closest unbonded heavy atoms
are only 1.81 Å apart and its maximum force component is about
137,000 kJ/mol/nm. It is not ready for embedding or dynamics. Preserve it and
perform a bounded, peptide-only geometry cleanup on the OpenMM Reference
platform with the same ff14SB templates and no solvent or periodic cell.

Harmonically restrain ACE, peptide and NHE backbone heavy atoms (N, CA, C, O,
and ACE CH3) to their initial coordinates with force constant 1,000
kJ/mol/nm². Minimize for at most 5,000 iterations with a 1 kJ/mol/nm RMS
force tolerance. Require the unrestrained peptide potential to decrease,
combined energy and forces to remain finite, combined force-component RMS to
be below 10 kJ/mol/nm, each restrained atom to move less than 0.2 nm, and
serialized peptide sequence, caps, and bonds to remain intact. Record the
maximum physical force component, closest unbonded heavy-atom distance and
RMS heavy-atom displacement without treating them as experimental validation.
Use a 120-second wall bound and preserve all failures and source hashes.

Vacuum minimization with positional restraints is a geometry preparation
operation only. It does not establish membrane packing, solvent equilibrium,
the helix tilt, force-field compatibility with Lipid21, or a production model.
