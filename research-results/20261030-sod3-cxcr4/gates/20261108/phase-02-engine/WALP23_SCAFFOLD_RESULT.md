# WALP23 capped scaffold preparation

An idealized scaffold for `Ac-GWWLALALALALALALALALWWA-NH2` was built using
the SHA-256-pinned PeptideBuilder 1.1.0 wheel and the OpenMM ff14SB protein
templates. The [initial preparation](walp23-scaffold.json) stopped when the
OpenMM PDB reader renamed the terminal amide. The
[name-normalization follow-up](walp23-scaffold-amide-followup.json) preserved
that failure, restored the `NHE` template name explicitly, and verified the
23-residue sequence, both caps, connectivity, atom mapping, neutrality,
finite forces, and the prespecified ideal backbone angles.

The original geometry was unsuitable for direct use: its closest nonbonded
heavy-atom pair was 1.81 Å and its largest force component was approximately
137,000 kJ/mol/nm. A separate [restrained cleanup](walp23-scaffold-cleanup.json)
reduced the unrestrained vacuum potential from 20,616 to -771 kJ/mol and the
maximum physical force component to 60.5 kJ/mol/nm. The largest restrained
atom displacement was 0.063 nm; the minimum nonbonded heavy-atom separation
became 2.21 Å. The [cleaned scaffold](walp23-cleaned-scaffold.pdb) preserves
the sequence, cap atoms and bonds after serialization.

This is an idealized, restrained-vacuum peptide scaffold, not an experimental
structure, equilibrated peptide, membrane-embedded model or WALP23 reference
result. The ff14SB selection is a test fixture; protein/lipid compatibility,
POPC insertion, hydration and the study force field remain to be validated.
The scripts, pinned wheel and reports retain the preparation provenance.
