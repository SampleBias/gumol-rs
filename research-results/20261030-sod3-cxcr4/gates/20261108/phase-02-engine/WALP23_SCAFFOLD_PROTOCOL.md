# WALP23 capped peptide preparation scaffold

Construct a reproducible, idealized starting peptide for the study's specified
`Ac-GWWLALALALALALALALALWWA-NH2` sequence. This is a preparation scaffold, not
a membrane or physical validation. Use PeptideBuilder 1.1.0 with the pinned
official wheel SHA-256, Biopython, and fixed backbone angles phi -62°, psi
-41° and trans peptide bonds. Construct one extra glycine at each end, then
retain its CA/C/O as the N-terminal ACE cap and the trailing N as the C-terminal
NHE cap. Parameterize and add hydrogens with the installed OpenMM Amber ff14SB
protein templates; add the explicit NHE bond and local NHE hydrogen definitions
needed by the PDB reader. Do not add a lipid force field or claim Lipid21
compatibility at this stage.

Require exactly ACE, the 23 prescribed amino-acid residues in order, and NHE;
check peptide/cap connectivity, finite coordinates, all nonterminal backbone
angles within 0.5° of the specified values, a neutral system, complete OpenMM
force-field assignment, finite potential energy and forces, and absence of
nonbonded heavy-atom pairs closer than 0.8 Å. Record the minimum distance and
all input, package, output and template hashes. Use an unrestrained vacuum
force-field evaluation solely as a parameter-completeness/geometry check; do
not interpret it as a stable or equilibrated peptide. Preserve any failures.

The ideal helix and caps are a modeling choice, not experimental coordinates.
This does not embed the peptide, define a force field for the combined system,
minimize or equilibrate a membrane, validate tilt, thickness or lipid order,
or meet the WALP23 or Phase 2 acceptance gates. WALP23's capped sequence is
described in [Strandberg et al.](https://pubmed.ncbi.nlm.nih.gov/15189867/);
the pinned [PeptideBuilder distribution](https://pypi.org/project/PeptideBuilder/1.1.0/)
is MIT-licensed.
