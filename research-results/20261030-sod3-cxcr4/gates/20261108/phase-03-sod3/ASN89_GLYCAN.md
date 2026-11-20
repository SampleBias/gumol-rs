# SOD3 Asn89 glycan alternative

All four intact constructs now have a reproducible glycosylated coordinate alternative. Each tetramer has one 12-sugar N-glycan on Asn89 of each chain, equivalent to Asn107 in the precursor. The reference PDB contains the protein, 644 glycan heavy atoms and explicit sugar connectivity. The metal-coordinate builder can also combine each glycosylated construct with either deposited copper alternate, zinc and optional nearby deposited waters. These combined views preserve sugar bonds and carry deposited metal coordinates and occupancies. The build report identifies the other three products by SHA-256 and gives the placement measurements for every chain. [Reference coordinates](intact-panel/alternatives/reference-Asn89-glycan.pdb) · [Panel and glycopeptide checks](intact-panel/glycan-alternatives.json)

## Chemical hypothesis

Native human serum EC-SOD carries sialylated biantennary glycans. Earlier peptide analysis localized glycosylation to mature Asn89 and supported a core-fucosylated complex glycan. The modeled alternative assumes full occupancy, core α1,6 fucose and two terminal α2,6-linked Neu5Ac residues on each glycan. The corresponding composition is Hex5 HexNAc4 Fuc1 Neu5Ac2. Source-specific occupancy, sialic linkages, heterogeneity and their relation to C-terminal processing remain open in the intended adipose-derived MSC context. Preserve the protein-only builds as a matched sensitivity comparison. [Human serum SOD3 measurements](https://pubmed.ncbi.nlm.nih.gov/29029079/) · [Asn89 and core-fucose findings](https://pubmed.ncbi.nlm.nih.gov/1939427/) · [GlyTouCan G56749GV structure](https://glycosmos.org/glycans/G56749GV)

## Coordinates and checks

On reloading all 16 combinations of construct, copper alternate and water treatment, OpenMM retained the 48 glycan links and the deposited metal and water positions. Each file also retained the chain, mature residue number, atom name and PDB serial for all 2,708 entries in the protein selection table, including the 2,624 shared backbone entries. These identifiers can be used on the combined coordinate files. Solvating or reordering the protein requires another mapping check. [Protein selection table](intact-panel/atom-selections.tsv) · [Per-file checks and coordinate hashes](intact-panel/glycan-alternatives.json)

The core and first galactose come from 3C2S chain B, attached there to Asn A297. A copy of its GlcNAc–Gal geometry supplies the second galactose. The Neu5Ac residues use the Gal F6–SIA F7 fragment of 4Q6Y. Both donors are Fc structures. The 4Q6Y deposited Gal O6–SIA C2–SIA O6 angle is 83.8°. Using the three retained C2 substituents to orient the fourth bond restores a tetrahedral attachment at 1.45 Å and preserves the source anomeric handedness. One terminal Neu5Ac was then rotated 90° about its glycosidic bond to remove an internal clash. The scripts preserve each ring and its deposited bond graph. [3C2S deposition](https://www.rcsb.org/structure/3C2S) · [4Q6Y deposition](https://www.rcsb.org/structure/4Q6Y)

The downloaded legacy PDBs have SHA-256 `920a94b5d1633f4dd6c0b1bfc697cd14c5c3997d0b804462a99ec47537d35a10` (3C2S) and `2188f32c096635b49ec6156cead15e460c342a47ada683a724c6242b64765321` (4Q6Y). The stored excerpts retain the donor coordinate lines, LINK records ending in the selected sugar residues and CONECT records centered on their atoms. [3C2S excerpt](sources/3c2s-glycan-fragment.pdb) · [4Q6Y excerpt](sources/4q6y-glycan-fragment.pdb)

The builder aligns the donor and target Asn amide frames. It screens discrete Asn side-chain and ND2–C1 rotations against the full protein, deposited metal alternatives, nearby deposited waters and previously placed glycans. It requires at least 2.20 Å between checked heavy atoms after PDB rounding, with direct glycosidic bonds excluded. Across the four constructs, the closest sugar contact outside its attachment residue ranges from 2.25 to 3.30 Å by chain. The short end warrants relaxation in the assembled solvent model. This screen selects feasible starting coordinates and provides no conformer weights.

OpenMM read all 48 inter-residue glycan LINK connections from each tetramer's bond graph. For each of the four reference sites, the local ACE–Asn89–NME glycopeptide received ff14SB and GLYCAM06j-1 atom types for the specified stereochemistry and linkage. All 173 local bonds involving a sugar match the PDB CONECT records and the selected force-field templates. The capped system has 331 atoms, 342 bonds and charge −2 e. Hydrogen-only minimization in vacuum produced finite energies and forces in all four cases. This check covers local parameter assignment. The protein, glycan and solvent still need joint relaxation and a complete metal-containing topology. [OpenMM force fields](https://docs.openmm.org/latest/userguide/application/02_running_sims.html) · [GLYCAM residue naming](https://glycam.org/docs/forcefield/glycam-naming-2/index.html)

## Reproduction

Run from this directory with NumPy for coordinates and OpenMM 8.6.1.dev-b399af4 for the force-field checks. Change the construct argument to generate the C195S, R213G or unranked N180A/R186A alternative. The peptide command writes an OpenMM system with physical masses and its hydrogenated coordinates. Fixed heavy atoms apply only during hydrogen minimization.

```sh
out=$(mktemp -d)
export OPENMM_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B build_asn89_glycan.py SOD3_reference > "$out/reference.pdb"
python -B build_site_coordinates.py pdb SOD3_reference --glycosylated --copper-alt B --water include > "$out/reference-CuB-water.pdb"
python -B check_glycopeptide.py panel > "$out/glycan-alternatives.json"
python -B check_glycopeptide.py peptide "$out/reference.pdb" A --output-dir "$out/peptide-A"
```
