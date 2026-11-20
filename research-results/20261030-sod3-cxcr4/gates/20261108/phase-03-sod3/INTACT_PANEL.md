# Phase 3 SOD3 coordinate panel

All four intact constructs have protein heavy-atom coordinates for mature residues 1–222 on chains A–D. The common background is the canonical Ala40 sequence in the 2JLP asymmetric-unit placement. These are development models for comparing structural assumptions. Phase 3 acceptance remains open for terminal state, disulfides, glycosylation, metal-site chemistry and solvated topology.

| Intact construct | Mature substitution on each chain | Precursor position | Protein atoms |
| --- | --- | --- | ---: |
| [Reference](intact-panel/SOD3_reference.pdb) | Canonical P08294 | — | 6,796 |
| [C195S](intact-panel/SOD3_C195S_mature.pdb) | Cys195 → Ser | 213 | 6,796 |
| [R213G](intact-panel/SOD3_R213G_mature.pdb) | Arg213 → Gly | 231 | 6,768 |
| [Unranked control](intact-panel/SOD3_N180A_R186A_mature.pdb) | Asn180 → Ala and Arg186 → Ala | 198, 204 | 6,760 |

## What went into the models

The primary reconstruction adds the 217 positions absent from the [partial template](WORKING_REFERENCE.md). A seeded chain-growth search uses trans peptide joins, representative helical and extended backbone angles, and rigid L-amino acid rotamers from the working core. The exception is methionine, which is absent from the core. Its eight-atom local template comes from chain A residue 63 of the pinned project copy of 3ODU (source SHA-256 `398ddce7a1f7dbe35df064f1b38e70686ba74e30c663bc718fad4cfae24f78f1`). Only the intramolecular residue geometry enters the model. [Template excerpt](sources/3odu-A63-MET.pdb) · [RCSB 3ODU](https://www.rcsb.org/structure/3ODU)

Growth screens each trial against the other residues and deposited heteroatoms at 2.20 Å, exempting the direct peptide C–N bond. At a blocked end the builder tries alternative carbonyl orientations, then allows up to three terminal residues to be rebuilt. For seed 74191 this changed **14 of the 4,954 partial-template coordinates**. It rebuilt Ala B204 and Asp D37 and repositioned the carbonyl oxygen of C204. The remaining 4,940 coordinates retain their template occupancies and temperature factors. Added or repositioned atoms use placeholder occupancy 1 and B factor 0. All four intact primary models have an explicit terminal OXT on each chain. C195S retains the Cβ–Sγ direction and places Oγ 1.43 Å from Cβ. The Ala and Gly substitutions remove the surplus side-chain atoms. These matched edits preserve the starting placement and leave mutation-specific relaxation for later work. [Per-atom changes and geometry](intact-panel/geometry.json)

For each intact primary PDB, the sequence and heavy-atom inventory pass on all four chains. No peptide C–N distance fell outside 1.15–1.80 Å, no Cα handedness was inverted, and no inter-residue heavy-atom pair other than a direct peptide C–N bond fell below 2.0 Å. OpenMM 8.6.1 separately parsed all eight stored PDBs, including the two processed alternatives. These screens do not measure conformer populations, solvent interactions or thermodynamic stability.

## Terminal alternatives

Changing the growth seed to 74192 moved the termini substantially. In the crystal-core frame the Cα RMSD between the two open models is 45.54 Å over residues 1–36 and 33.64 Å over residues 206–222. Neither model includes an interchain disulfide. The first intact background is a reproducible starting choice. The large spread precludes using its R213 or Cys219 placement as a unique solution. [Second open reference](intact-panel/alternatives/open-74192.pdb)

Biochemical evidence motivates testing interchain Cys219 links. From the same seed-74191 reference, all three pairings were fitted by rotating backbone torsions in residues 206–222 and Cys219 side-chain torsions. The staged fit targets a 2.03 Å S–S distance, two 104° Cβ–S–S angles and an absolute 90° Cβ–S–S–Cβ torsion, while penalizing steric contacts and torsion displacement. These are geometric starting assumptions. The numerical iteration budget was reached. The table gives measurements on the serialized final coordinates. [Human SOD3 disulfide patterns](https://pmc.ncbi.nlm.nih.gov/articles/PMC283514/)

| Imposed pairs | Sγ–Sγ distances (Å), in pair order | Inter-residue contacts below 2 Å | Disposition |
| --- | --- | ---: | --- |
| A–D, B–C | 2.028, 2.029 | 0 | Retained for sensitivity |
| A–B, C–D | 2.008, 2.925 | 18 | Rejected for this starting conformation |
| A–C, B–D | 3.140, 3.042 | 102 | Rejected for this starting conformation |

The retained A–D/B–C fit has S–S torsions of 88.19° and 89.79°. The fit tests whether those connections can be placed on this core. It cannot establish which cysteines pair in the biological tetramer or exclude solutions from different starting conformations. Deposited intrachain Cys107–Cys189 sulfur distances also reach 2.604 Å in chain B and 2.513 Å in chain C. Specify explicit disulfide and protonation states before constructing topology. A separate full-length PDBFixer 1.12 reconstruction contained 102 inverted Cα centers and 82 inter-residue contacts below 2 Å and was excluded. [Retained paired reference](intact-panel/alternatives/paired-AD-BC.pdb) · [All six sulfur distances and comparison metrics](intact-panel/terminal-comparison.json)

Two homogeneous processing alternatives truncate the open intact models at experimentally motivated endpoints. Both include a newly placed planar terminal OXT and exclude Cys219. The processed R213G model retains Gly213. Sample-specific processing and mixed tetramers remain unresolved. [Reference through Glu209](intact-panel/alternatives/reference-through-E209.pdb) · [R213G through Gly213](intact-panel/alternatives/R213G-through-G213.pdb) · [Olsen et al.](https://pubmed.ncbi.nlm.nih.gov/15044467/)

## Metal sites and selections

The coordinate builder can add a single deposited copper alternate and one zinc per chain, with optional deposited water oxygens within 3.5 Å of either copper alternate or zinc in that chain. It checks the reference frame and preserves the deposited coordinates and occupancies. The alternate labels identify observed positions. Their correlation across chains, redox assignments and water occupancy remain open. These files carry no metal bonds, charges or parameters. In chain A the nearest Arg186-to-Cu-A distance changes from 5.731 Å (NE) in the reference to 6.736 Å (CB) in the control. This measures the effect of removing a side chain at fixed coordinates. It warrants a separate control-site assessment. [Per-construct site measurements](intact-panel/site-comparison.json)

The SOD3-specific QM/MM supplement provides optimized Cartesian coordinates for oxidized bridged and reduced protonated states. At the descriptive 2.6 Å cutoff, the Cu shell contains four versus three nitrogens and the Cu–Zn separation is 5.837 versus 6.854 Å. Both Zn shells contain three nitrogens and two oxygens bonded by proximity to the same carboxyl carbon. In 2JLP chain A only Asp127 OD1 is inside that radius. Subsequent first-shell calculations supply constrained dry Hessians for both redox hypotheses and test the influence of water and second-shell control residues. The metal model still requires an electrostatic charge fit, transferable force parameters and a justified treatment of the control. [Side-by-side comparison](qmmm-geometry.json) · [Metal-site calculations](METAL_CLUSTER.md) · [Lintuluoto et al., supporting information](https://doi.org/10.1021/acs.jpcb.7b03589.s001)

The provisional common backbone selection has **2,624 atoms** (N, CA, C, O on residues 39–202 of each chain). This span retains the same crystal backbone in both open builds and the paired alternative. The TSV gives actual serial numbers for each of the four **primary** PDBs, chain IDs, mature and precursor numbers, metal-site donor candidates, cysteines, mutation sites and Asn89. Map selections again after any conversion or processing. Asn89 is represented by protein atoms only. A subsequent [Asn89 build](ASN89_GLYCAN.md) adds a disialylated glycan alternative on the intact panel. The study-specific glycoform remains open. [Atom selection map](intact-panel/atom-selections.tsv) · [Biochemical characterization of glycosylation](https://pubmed.ncbi.nlm.nih.gov/1939427/)

## Reproduction

Run from this directory. Panel generation and audits used Python 3.14.8 and NumPy 2.5.4. The pairing fit used Python 3.12, NumPy 1.26.4, SciPy 1.13.1 and Numba 0.61.0. The terminal comparisons share a crystal coordinate frame. Rejected fit outputs can be generated in a scratch directory.

```sh
python3 -B grow_terminals.py | cmp - intact-panel/SOD3_reference.pdb
python3 -B grow_terminals.py --seed 74192 | cmp - intact-panel/alternatives/open-74192.pdb
python3 -B build_intact_panel.py --construct SOD3_R213G_mature | cmp - intact-panel/SOD3_R213G_mature.pdb
python3 -B build_intact_panel.py --construct SOD3_C195S_mature --conformation AD-BC > /tmp/C195S-paired.pdb
python3 -B build_processed_model.py SOD3_reference | cmp - intact-panel/alternatives/reference-through-E209.pdb
python3 -B build_site_coordinates.py pdb SOD3_reference --copper-alt B --water include > /tmp/SOD3-CuB.pdb
python3 -B inspect_intact_panel.py | cmp - intact-panel/geometry.json
python3 -B inspect_intact_panel.py --selections | cmp - intact-panel/atom-selections.tsv
python3 -B build_site_coordinates.py report | cmp - intact-panel/site-comparison.json
OPENBLAS_NUM_THREADS=1 python3 -B fit_terminal_pairing.py AD-BC | cmp - intact-panel/alternatives/paired-AD-BC.pdb
OPENBLAS_NUM_THREADS=1 python3 -B fit_terminal_pairing.py AB-CD > /tmp/SOD3-AB-CD.pdb
OPENBLAS_NUM_THREADS=1 python3 -B fit_terminal_pairing.py AC-BD > /tmp/SOD3-AC-BD.pdb
python3 -B inspect_terminal_alternatives.py --ab-cd /tmp/SOD3-AB-CD.pdb --ac-bd /tmp/SOD3-AC-BD.pdb | cmp - intact-panel/terminal-comparison.json
python3 -B compare_qmmm_geometry.py /path/to/jp7b03589_si_001.pdf | cmp - qmmm-geometry.json
python3 -B -m unittest discover -v
```
