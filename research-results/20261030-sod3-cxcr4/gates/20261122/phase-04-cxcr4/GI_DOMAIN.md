# Phase 4 · Giα helical-domain reconstruction

The second coordinate build fills the 121-residue gap in Giα (author chain C, residues 59–179) on each of the eight Phase 4 starting models. The same insert is used across constructs and C-tail conformations. Each file preserves every coordinate from its parent. The original 8K3Z scaffold and C-tail archive retain their experimental chain break as a reference. [Eight reconstructed complexes](gi-domain/complexes.tar.xz) · [First build and construct inventory](README.md) · [Model hashes and geometry](gi-domain/gi-manifest.json)

## Structural evidence

8K3Z has coordinates through C58 and from C180 onward. Its sequence records identify the intervening residues. The audit now checks identities and accessions even where the coordinate count is zero. It also compares author and label numbering, observed atom counts and reported missing-atom names against the pinned deposition. The shared reader rejects non-finite coordinates before computing geometry or reducing errors to a maximum. [Residue map](scaffold/deposition-map.tsv) · [8K3Z](https://www.rcsb.org/structure/8K3Z)

The primary donor is the open Giα domain in the canonical neurotensin receptor–Gi nanodisc complex 7L0Q. Chain A supplies heavy atoms for positions 64–177. A proper rigid transformation fits 148 shared Giα Cα atoms from the observed Ras-like domain to the 8K3Z scaffold. The superposition RMSD is 0.874 Å. This locates a domain orientation observed with a different receptor. Its pose and side-chain contacts in the CXCR4 system remain model assumptions. The reader uses the first deposited alternate for residues with alternate conformations. [7L0Q deposition](https://www.rcsb.org/structure/7L0Q) · [Zhang et al.](https://www.nature.com/articles/s41594-020-00554-6)

Residues 59–63 and 178–179 have no coordinates in the primary donor. A second structure, the human RGS1–Giα crystal complex 2GTP, supplies their residue templates and starting backbone geometry for the flanking hinges. The build uses author chain B and checks the actual residue names across the local interval against 8K3Z. The ligand, RGS1 and the closed-domain placement from 2GTP are excluded. [2GTP deposition](https://www.rcsb.org/structure/2GTP)

## Reconstruction and readback

The builder closes the hinge backbones between fixed flanks at 58/70 and 168/180 by rotating peptide φ and ψ torsions. It limits non-glycine φ rotations to the side of zero occupied in the donor. It then fits side chains to these backbones and refines the local heavy-atom geometry with the rest of the complex fixed. The refinement uses bonded terms from PDBFixer's `soft.xml`, positional and torsional restraints, and a short-range repulsion. The published working files contain only the inserted heavy atoms plus the original parent coordinates. The local refinement energies have no study thermodynamic interpretation. [Builder](build_gi_domain.py)

The readback measures the printed coordinates against explicit static limits. Peptide C–N distances must lie within 1.20–1.45 Å, trans-peptide deviations within 25°, backbone angles within 95–135° and O–C–N angles within 105–140°. Modeled chiral centres must preserve handedness. Interresidue heavy atoms, apart from the bonded peptide C–N pair, must stay at least 2.20 Å apart. The Cα RMSD at 67–172 must remain within 1.5 Å of the placed donor. Each assembled model is checked for the expected chain order, continuous Giα numbering, exact parent coordinates, additional contacts with its receptor tail, and the two new boundary peptide bonds. These engineering limits address geometry in a single starting conformation. [Readback](audit_gi_domain.py)

A direct transfer left peptide endpoints too far apart. Refinement of linearly blended hinge positions still produced a broken join and an inverted stereocentre. Closing the hinges using backbone torsions before refinement corrected those defects. Across the 122 peptide joins spanning the insert, C–N distances were 1.333–1.338 Å and the largest trans-peptide deviation was 11.69°. The closest screened interresidue atoms were 2.223 Å apart. The restrained central Cα atoms moved 0.294 Å RMS from the placed donor. The manifest lists φ and ψ for both hinges. Lys180 has φ near −26°, an uncertain conformation at the downstream join. This build has no independent Ramachandran or density validation. Hinge sampling and alternative domain orientations remain open before simulation.

## Reproduce

From this directory use Python 3.12, NumPy, OpenMM and PDBFixer. This build used NumPy 2.5.4, OpenMM 8.6.1 and PDBFixer 1.12.0 with the OpenMM Reference platform. The two compressed donor depositions are included for offline use. Their uncompressed SHA-256 digests accompany the output.

```sh
OPENBLAS_NUM_THREADS=1 python -B build_gi_domain.py rebuilt-gi
cmp gi-domain/gi-manifest.json rebuilt-gi/gi-manifest.json
cmp gi-domain/gi-insert.pdb rebuilt-gi/gi-insert.pdb
gumol pdb validate --output-format json rebuilt-gi/CXCR4_reference-41001.pdb
python -B -m unittest discover -v
```

The output directory contains eight PDBs, the common insert and a manifest binding each model to its parent and donors. An existing directory is preserved. Gumol's PDB validator reads the four explicit disulfide CONECT records. Production preparation still needs a complete force-field topology, the receptor N-terminus, partner termini and missing atoms, chemical-state choices and a validated hydrated bilayer. The background discrepancy between the experimental and deposited Giα identities at 203 and 326 also remains open.
