# Phase 4 · Gi partner atoms and chain coverage

The third coordinate build supplies all 38 heavy atoms that 8K3Z explicitly lists as missing in the retained Gi residues. It also adds the second carboxyl oxygen (OXT) at the end of Giα. Each of the eight structures gains the same 39 modeled atoms. The deposited coordinates, the earlier Giα insert and the two receptor-tail conformations are preserved. [Eight PDB files](partner-atoms/complexes.tar.xz) · [Per-model hashes, coverage, donor residues and geometry](partner-atoms/partner-manifest.json) · [8K3Z deposition](https://www.rcsb.org/structure/8K3Z)

## Residue coverage

Author numbering is used throughout. The reference ranges for Gi follow the mature-chain annotations in the pinned UniProt records. The ligand target is full-length CXCL12α after removal of its 21-residue signal peptide. The receptor target follows each approved study construct. These ranges specify the inventory to audit. A final choice of terminal chemistry is still needed. [Gi reference records](sources/gi-reference.tsv) · [CXCL12α reference sequence](sources/P48061-2.fasta) · [CXCL12 processing annotations](https://rest.uniprot.org/uniprotkb/P48061.txt)

| Chain | Coordinates in the working model | Remaining sequence or processing decision |
| --- | --- | --- |
| A · CXCR4 | 25–352, or 25–333 for R334X | Positions 1–24 are absent. R334X ends at 333 by design. |
| B · Gβ1 | 3–340 | Ser2 is missing from the annotated mature chain. The terminal OXT at 340 was observed. |
| C · Gαi1 | 1–354, including the previously modeled domain at 59–179 | All mature positions 2–354 are present. The model retains deposited Met1. Resolve processing and the experimental construct discrepancy at 203 and 326 before parameterization. |
| D · CXCL12α | 1–62 | Mature positions 63–68 are absent. Residue 62 has no terminal cap. |
| G · Gγ2 | 9–63 | Mature positions 2–8 and 64–68 are absent. Precursor positions 69–71 lie beyond the annotated mature chain. Residue 63 has a backbone carbonyl and no terminal cap. |

## Placement and checks

The builder reads the experimentally reported atom gaps from the audited 8K3Z map. Gβ1 accounts for 12, Gαi1 for 24 and Gγ2 for two. It uses observed residues of the same amino-acid type in the Gi chains of 8K3Z as local coordinate templates. It aligns on the observed atoms around the attachment point, screens contacts with the reference complex, and chooses a placement using short-contact penalties followed by local backbone fit. It reflects the C354 carbonyl direction in its plane to place OXT. The reference placement is shared across all eight models. These coordinates are hypotheses for unresolved sites. Experimental density and side-chain conformational preferences have yet to be assessed. [Builder](build_partner_atoms.py)

Readback checks every present residue against its reference identity and expected non-hydrogen atom names. It checks that all parent positions survive exactly, that the four explicit disulfides retain their endpoints, and that each repair preserves Cα handedness. Every affected intraresidue heavy-atom bond and bond angle is compared with its Amber ff14SB equilibrium value. The limits are 0.09 Å and 15°. A 2.20 Å contact screen covers the added atoms against other residues and against atoms in the same residue separated by more than two bonds. The largest observed deviations were 0.0183 Å and 9.031°. The closest screened contact was 2.4977 Å. These local static checks leave force-field assignment, protonation, membrane embedding and equilibration open. [Readback](audit_partner_atoms.py)

The Gγ2 backbone at Glu63 needs a specific follow-up. Its modeled φ is +24.23°. All 26 qualifying glutamate templates gave +22.99° to +24.49° with the deposited N, Cα and Cβ fixed. The limited range makes the choice of template a poor way to resolve this unusual angle. Review the local backbone and the missing downstream segment together before using the Gγ2 terminus in a simulation. For comparison, the 22 qualifying Giα placements at Phe354 gave −138.14° to −134.26°. [Terminal template sensitivity](partner-atoms/partner-manifest.json)

## Reproduce

From this directory, use Python 3.12 with NumPy 2.5.4, OpenMM 8.6.1 and PDBFixer 1.12.0, the versions used by these Phase 4 builders. The source files are bundled for offline replay. The builder checks the pinned deposition and parent manifests, validates the two sequence-file digests, and records the digest of the Amber XML used for geometry. The Gi sequence and chain annotations and the CXCL12α sequence are from the UniProt Consortium, licensed under CC BY 4.0. [Gβ1](https://www.uniprot.org/uniprotkb/P62873/entry) · [Gαi1](https://www.uniprot.org/uniprotkb/P63096/entry) · [Gγ2](https://www.uniprot.org/uniprotkb/P59768/entry) · [CXCL12α](https://rest.uniprot.org/uniprotkb/P48061-2.fasta) · [UniProt license](https://www.uniprot.org/help/license)

```sh
OPENBLAS_NUM_THREADS=1 python -B build_partner_atoms.py rebuilt-partners
cmp partner-atoms/partner-manifest.json rebuilt-partners/partner-manifest.json
gumol pdb validate --output-format json rebuilt-partners/CXCR4_reference-41001.pdb
OPENBLAS_NUM_THREADS=1 python -B -m unittest discover -v
```

The reference and E343K models each contain 8,991 atoms. E343D has 8,990 and R334X has 8,855. The archive regression compares each file byte for byte with a fresh build.
