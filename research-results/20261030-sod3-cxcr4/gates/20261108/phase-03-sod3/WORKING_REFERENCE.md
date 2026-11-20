# SOD3 working reference and terminal states

The subsequent [intact coordinate build](INTACT_PANEL.md) provides all four full-length working models, two processing alternatives and a Cys219 pairing sensitivity test.

20 November 2026 · Development build by Codex on baseline `bf65464`.

The [partial working reference](working-core.pdb) covers 671 of the 888 residue
positions in the four-chain intact target. The [intact panel alignment](intact-panel.ali)
maps each target residue to that template or a gap. The Cu/Zn sites, solvent,
terminal chemistry and topology still require preparation.

## Placement and sequence decisions

Use the deposited A/B/C/D positions as the **working placement of the crystal
core**. Antonyuk and colleagues explicitly identify a tetramer in the
asymmetric unit in the results section of the structure paper. This supplies
a rationale for preserving the relative positions of the observed chains.
The placement of the flexible full-length ends remains uncertain.
[Antonyuk et al., 2009](https://www.sciencedirect.com/science/article/pii/S0022283609003088)

The [pinned PDBe PISA export](sources/2jlp-pisa-multimers-20261120.xml)
contains two protein dimers in its assembly set, A/B and C/D. Each protein has
an identity Cartesian transform. The XML field `mmsize` counts two
macromolecules in each, while `size` includes the nonprotein components.
This agrees with the dimer listing in the deposited PDB.
NCBI displays a tetramer, but its coordinate export returned a challenge page.
The NCBI transforms therefore remain unverified. The pinned XML was retrieved
on 20 November 2026 and has SHA-256
`de08c04bc70dd2bfea725ce75bab586454167cb0559bd6337d58d72ad136c15e`.
[PDBe PISA](https://www.ebi.ac.uk/pdbe/pisa/cgi-bin/multimers.pisa?2jlp) ·
[RCSB 2JLP](https://www.rcsb.org/structure/2JLP) ·
[NCBI MMDB 2JLP](https://www.ncbi.nlm.nih.gov/Structure/pdb/2JLP)

Use intact mature Trp1–Ala222 (P08294 precursor 19–240) on all four chains
for the initial matched panel. This keeps residue 213 and the Cys219 region
in every primary target. For sensitivity to processing, the
[alternative alignment](processed-alternatives.ali) contains a reference
ending at Glu209 (precursor 227) and R213G ending at Gly213 (precursor 231).
Olsen and colleagues identified the latter endpoint in purified human
variant protein. Each row represents a homogeneous four-chain hypothesis.
The evidence does not assign proportions or terminal states to the study's
cell context, C195S or the control. Mixed proteoforms remain possible.
[Olsen et al., 2004](https://pubmed.ncbi.nlm.nih.gov/15044467/)

## Coordinate build

The builder first reproduces the canonical Ala40, blank/A alternate,
protein-only core from the pinned 2JLP file. It then tests each missing
terminal segment within positions 37–205 using chain D, the only deposited
chain that covers that whole span. The rigid transfer uses a local backbone
frame at the adjacent observed residue. Upstream fragments align CA/N/C and
downstream fragments align CA/C/O. A rotation about the joining C–N bond puts
the added fragment in a trans peptide geometry while holding the observed
coordinates fixed. Experimental occupancies and B factors stay on retained
source atoms. Modeled atoms have placeholder occupancy 1 and B factor 0.

The screen measures serialized coordinates in Å. A fragment is removed as a
unit for any heavy-atom pair below 2.0 Å involving the graft and a different
residue, except for the directly joined peptide C/N pair. The check includes
all deposited heteroatoms and the selected protein alternates. It also requires
a joining C–N distance strictly between 1.15 and 1.8 Å and an absolute omega
of at least 179.9° after rounding. These are engineering checks for a
deliberately constructed trans join. An initial trial aligning N/CA/C at both
ends gave severe protein contacts and copied a twisted donor peptide at
37–38. The carbonyl-frame and trans adjustment were introduced after inspecting
that trial. The results below describe the revised method on the same data.

| Chain | Deposited mature span | Tested additions | Retained working span |
| --- | --- | --- | --- |
| A | 38–205 | 37 overlaps protein and a deposited water | 38–205 |
| B | 39–204 | The 37–38 segment and 205 each overlap protein | 39–204 |
| C | 38–204 | 37 retained. 205 overlaps protein and water | 37–204 |
| D | 37–205 | Donor | 37–205 |

The output preserves all 4,946 canonical core atom records apart from serial
numbers and trailing whitespace. Its eight new atoms are a modeled Asp37 on
chain C. At C37–C38 the C–N distance is 1.3403 Å and omega is 179.979°.
Chain D's donor Asp37 has partial occupancy. The assigned trans geometry,
side-chain orientation and choice of conformer remain hypotheses. The
[report](working-core-report.json) includes each failed trial and the
overlapping atom pairs. The screen does not establish energetics, allowed
backbone/side-chain conformations, alternative protein occupancies or
full-length assembly stability.

## Using the build

Keep the coordinate file named `working-core.pdb` alongside the PIR alignment.
Each alignment has a structure row followed by separate target records.
Chain breaks are slashes. Each chain has 222 aligned columns in mature
numbering. A gap in the template row denotes a missing coordinate. Trailing
gaps in a processed target denote positions outside that proteoform.
The intact reference, C195S, R213G and unranked N180A/R186A control share
the same placement and numbering. The alignments are preparation inputs.
A comparative-modeling run and terminal ensemble assessment are pending.

From this directory, using Python 3.14.8 and NumPy 2.5.4:

```sh
python3 -B build_common_core.py | cmp - working-core.pdb
python3 -B build_common_core.py --report | cmp - working-core-report.json
python3 -B build_common_core.py --alignment | cmp - intact-panel.ali
python3 -B build_common_core.py --processed-alignment | cmp - processed-alternatives.ali
python3 -B -m unittest discover -v
```

OpenMM 8.6.1 independently parsed the serialized file format in a development
cross-check, reading 4,954 atoms and 168/166/168/169 residues on A/B/C/D.
Its PDB reader recognized the C37–C38 peptide link. The complete-model check
still fails with 217 missing residue positions, including residue 213 in every
chain. AlphaFold DB identified a predicted human precursor monomer, but the
versioned coordinate exports were unavailable here. No monomer prediction
was incorporated. The next structural milestone is a reproducible ensemble for
the unresolved termini on this core, with placement uncertainty and candidate
Cys219 pairings assessed across the four chains before topology construction.
