# Phase 4 · CXCR4 active-state starting coordinates

The current panel contains eight complete CXCL12–CXCR4–Gi complexes embedded in hydrated POPC. All eight Amber packages passed Gumol import and static force comparison with OpenMM. Both seeds of every construct passed unrestrained fixed-cell conditioning, the fine-grid comparison and four native CPU startup steps. Local preparation closed on 24 November 2026. [Current panel results and remaining qualification](PANEL_CONDITIONING.md) · [First reference startup](REFERENCE_STARTUP.md) · [Current packages, checks and reproduction](MEMBRANE_PREPARATION.md)

## Coordinate build history

On 22 November 2026, the first development build produced eight coordinate models of the CXCL12–CXCR4–Gi complex. Each of the four study constructs has two matched C-terminal starting conformations. All 7,764 retained experimental atom positions come from the same 8K3Z assembly. Only the C-tail has new coordinates. The models support inspection of construct identity, partner geometry and sensitivity to starting coordinates. Comparing heat responses requires complete membrane systems and trajectories. [Coordinate archive](terminal-models.tar.xz) · [Model hashes](terminal-manifest.json) · [Coordinate audit](coordinate-audit.json)

A second build fills Giα residues 59–179 in each model. The first-build coordinates and checks below preserve the deposited gap for reproduction. [Giα build, coordinate archive and remaining limits](GI_DOMAIN.md)

The third build restores 38 deposition-listed Gi atoms and a terminal oxygen. It records the missing mature residues and the retained initiator methionine. [Third-build coordinates and coverage](PARTNER_ATOMS.md)

## What is in the scaffold

8K3Z supplies the active, agonist-bound receptor and Gi in one experimental frame. Assembly 1 uses the identity transformation. The build retains the five human protein chains and omits the experimental scFv16 stabilizer (label F, author S). Removing the stabilizer is a working assumption about the intended system. Record its possible effect on Gi conformation when choosing partner models. The antagonist-bound 3ODU structure remains a separate inactive-state comparator with a receptor L125W substitution and a fusion. An isolated receptor can support sequence and core-geometry inspection. Partner contacts and the intended active complex require the retained chains. [8K3Z](https://www.rcsb.org/structure/8K3Z) · [3ODU](https://www.rcsb.org/structure/3ODU) · [Phase 1 protocol](../../../../../docs/study-readiness/phase-01-working-protocol-v0.2.md)

| Molecule | Author chain | Observed author residues | Reference mapping and limits |
| --- | --- | --- | --- |
| CXCR4 | A | 25–320 | P61073 positions 25–320 match the canonical sequence, including L125. All 296 observed residues share one background across the panel. |
| Gβ1 | B | 3–340 | P62873, same numbering. The deposition reports 12 missing atoms in observed residues. |
| Gαi1 | C | 1–58 and 180–354 | P63096, same numbering. A chain break preserves the 121-residue gap. The deposition reports 24 missing atoms in observed residues, including backbone atoms at 354. |
| CXCL12 | D | 1–62 | Author 1 maps to P48061 precursor 22. The experiment used CXCL12α. Six C-terminal positions of the mature 68-residue isoform lie beyond the scaffold. |
| Gγ2 | G | 9–63 | P59768, same numbering. The mmCIF label chain is E. Both reported missing atoms belong to the backbone at 63. |

The paper describes receptor fusion tags, a receptor–Gβ tether, a tagged ligand and an engineered Giα. In particular, the methods report G203A and A326S in Gαi1. The deposited coordinates contain **Gly203 and Ala326**. All eight files follow the deposited identities. The experimental protein and the study partner require reconciliation before parameterization. The coordinate records have four explicit disulfides, A28–274, A109–186, D9–34 and D11–50 in author numbering. The build carries these bonds into the PDBs. [Liu et al., STAR Methods](https://www.cell.com/article/S2211124724009070/pdf) · [CXCL12 isoforms](https://rest.uniprot.org/uniprotkb/P48061.txt) · [Residue and missing-atom map](scaffold/deposition-map.tsv)

## Tail hypotheses and selections

| Construct | Modeled author residues | Interpretation |
| --- | --- | --- |
| Reference | 321–352 | Canonical background with a terminal carboxyl oxygen at 352. |
| R334X | 321–333 | The stop removes positions 334–352. Its terminal carboxyl oxygen is at 333. |
| E343K | 321–352 | Lys343 on the matched reference backbone. |
| E343D | 321–352 | Asp343 on the matched reference backbone. This is the study's non-ranked comparator. |

The two starts use seeds 41001 and 41002. The builder grows trans peptides from the fixed A320 carbonyl, sampling backbone torsions and complete L-amino-acid side-chain templates from the retained scaffold. Each start first builds the reference tail, then derives the three variants with matched common coordinates. It screens new interresidue heavy-atom contacts at 2.20 Å, exempts the joining peptide C–N bond and keeps modeled atoms on the cytoplasmic side of a provisional central slab (z ≤ −10 Å). These are geometric filters. Both conformations still require side-chain relaxation, chemical-state decisions, membrane packing and sampling. The reference-tail Cα RMSD between starts is 16.474 Å in the common scaffold frame. It measures the difference between the two initial coordinates. [Builder](build_termini.py) · [Readback metrics](coordinate-audit.json)

Receptor residues 1–24 remain unresolved. In an exploratory reverse-growth trial, 12 attempts from seed 41002 exhausted placements at A24 with A25 and the partner coordinates fixed, the same contact cutoff and z ≥ +10 Å. That result is specific to the tested torsions and anchor. An alternative N-terminal template or sampling method must account for ligand proximity and the experimental uncertainty.

The geometric frame uses the annotated seven P61073 transmembrane spans. Each helix contributes one unit vector from the cytoplasmic to the extracellular end, using the mean of the four terminal Cα coordinates at each end. Their mean direction defines +z. The average of the seven midpoints defines the origin, and projected TM1 fixes +x. The ligand Cα centroid is at +35.92 Å and the three Gi centroids are below −48 Å. Omitting one helix at a time changes the estimated normal by up to 5.32°. Membrane thickness, insertion depth, tilt in an explicit bilayer and lipid composition remain open. [UniProt P61073 topology, entry 213](https://rest.uniprot.org/uniprotkb/P61073.txt) · [Transform and centroid measurements](scaffold/manifest.json)

Version 1 selections use author chain, residue and atom keys. The proposed transmembrane backbone mask contains 592 atoms across 148 positions. The serial column applies only to the observed scaffold. Use the stable keys to map each full model and any future force-field topology. In the receptor table, `unresolved` describes the source deposition, and `-` in a construct column means absent from that construct. [TM backbone keys](scaffold/tm-backbone.tsv) · [Canonical construct map](scaffold/receptor-map.tsv)

## Reproduce and verify

Run from this directory with Python, NumPy and OpenMM. The recorded run used Python 3.12.14, NumPy 2.5.4 and OpenMM 8.6.1. The compressed 8K3Z deposition and P61073 sequence are included for offline replay. The builder validates their uncompressed SHA-256 digests and checks against the repository's study panel. Coordinate sources are the wwPDB deposition and UniProt Consortium sequence P61073 (CC BY 4.0). [8K3Z entry](https://www.rcsb.org/structure/8K3Z) · [UniProt sequence](https://rest.uniprot.org/uniprotkb/P61073.fasta) · [UniProt attribution](https://www.uniprot.org/help/license)

```sh
python -B build_scaffold.py rebuilt-scaffold
diff -r scaffold rebuilt-scaffold
python -B build_termini.py rebuilt-models
cmp terminal-manifest.json rebuilt-models/terminal-manifest.json
python -B audit_models.py rebuilt-models --scaffold rebuilt-scaffold > rebuilt-audit.json
cmp coordinate-audit.json rebuilt-audit.json
python -B -m unittest -v test_phase4
```

The tests also compare the rebuilt files byte for byte with the distributed archive and exercise incorrect ligand numbering, source corruption and existing output paths. The readback uses OpenMM's coordinate readers, Amber protein heavy-atom inventories, explicit bond and numbering checks, and direct geometry calculations. It checks the observed and modeled coordinates, including chirality at modeled Cα sites, peptide joins, distances and matched construct backgrounds. These checks cover the static, incomplete models. They supply no force, energy, equilibration or thermal-response measurements.
