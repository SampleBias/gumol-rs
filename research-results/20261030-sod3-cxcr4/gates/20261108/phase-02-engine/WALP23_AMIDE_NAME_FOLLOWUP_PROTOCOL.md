# WALP23 terminal amide name follow-up

The [initial scaffold preparation](walp23-scaffold.json) generated the
prescribed idealized heavy-atom backbone, then stopped because OpenMM's PDB
reader renamed the terminal `NHE` residue to `NH2`. Before matching the
installed ff14SB `NHE` template, explicitly restore that residue name in the
in-memory topology and verify that it contains exactly one nitrogen. Repeat
the original [scaffold protocol](WALP23_SCAFFOLD_PROTOCOL.md) without changing
its geometry, atom, force-field, or safety checks. Preserve the original error
and script. A named cap is not by itself evidence of physical peptide or
membrane validation.
