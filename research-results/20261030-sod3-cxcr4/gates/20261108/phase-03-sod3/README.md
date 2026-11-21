# Phase 3: SOD3 source and panel sequence audit

The subsequent [intact coordinate build](INTACT_PANEL.md) provides all four full-length working models, two processing alternatives and a Cys219 pairing sensitivity test. The [metal-site calculations](METAL_CLUSTER.md) and [Asn89 glycan alternative](ASN89_GLYCAN.md) extend those structures.

All four intact constructs now have solvated Amber packages for the reduced Cu(I)/Zn(II) comparator. The package record links the per-construct checks and the metal-site transfer tests. [Solvated SOD3 panel](SOLVATED_PANEL.md) · [Three-model failure analysis and repair](METAL_REPAIR.md)

**2026-11-08 · Author: Codex · Development audit, not model validation.**
This record starts Phase 3. It pins the source files and checks the planned
sequence panel and observed residue identities. It does not establish the
biological tetramer, a mature cleavage state, a metal model, a complete
structure or a usable simulation topology.

## Sources and scope

The exact audited files are retained in [sources](sources/). The 2JLP PDB file
has SHA-256 `d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40`;
the UniProt FASTA has SHA-256
`17ba3c1db7e6521d9bbb03fc8e3b58e2af5e519a0821708133461d2108256610`.
These are copies of the previously pinned local files, not fresh downloads;
the precise original download time is not established here. Their hashes
identify the bytes, not their authenticity. The FASTA identifies Swiss-Prot
P08294, sequence version 2. [UniProt P08294](https://www.uniprot.org/uniprotkb/P08294/entry)
lists 240 residues. The [2JLP entry](https://www.rcsb.org/structure/2JLP)
describes 1.70 Å X-ray diffraction of human SOD3 expressed in CHO cells; its
current entry version is 1.5. The source file's latest REVDAT is 20 Nov 2024.
Reference entry metadata was consulted on 8 Nov 2026, but the complete source
files were not re-downloaded and byte-compared against the current servers.

The PDB DBREF records map residues 1–222 to precursor 19–240. This audit uses
that *numbering convention*: mature/PDB position + 18 = P08294 precursor
position. The resulting 222-residue sequence is a **candidate** mature
background; this mapping does not establish the biologically appropriate
cleavage and C-terminal processing state for this study.

## Results

The [machine-readable report](sequence-panel-audit.json) contains every
observed and missing position, mutation, sequence hash and file pin. The
four planned sequences are full 240-residue precursor sequence designs; the
report also hashes the 222-residue candidate mature sequences. For each
design, the entire precursor was compared against the same canonical
background; no substitutions beyond those listed below were found.

| Construct | Role | Mature/PDB substitution | Precursor substitution |
| --- | --- | --- | --- |
| Canonical | Reference | None | None |
| C195S | Candidate | C195S | C213S |
| R213G | Candidate | R213G | R231G |
| N180A/R186A | Unranked control | N180A, R186A | N198A, R204A |

All four source chains have the reference amino acid at 180, 186 and 195;
none has observed coordinates for position 213. The coordinate audit checks
residue identities, **not** the presence of all side-chain atoms. Thus R213G
requires building the missing region before mutation and cannot be evaluated
directly from the deposited coordinates.

| Deposited chain | Observed contiguous mature positions | Missing mature positions | Observed residues |
| --- | --- | --- | ---: |
| A | 38–205 | 1–37, 206–222 | 168 |
| B | 39–204 | 1–38, 205–222 | 166 |
| C | 38–204 | 1–37, 205–222 | 167 |
| D | 37–205 | 1–36, 206–222 | 169 |

In every chain, deposited Thr40 differs from canonical Ala58 (precursor).
The PDB's `SEQADV` records explicitly label this conflict. The approved
working direction is a canonical Ala40 background; reverting a structural
model and checking its geometry remain future work. The reason for the source
conflict is not inferred here. No reference structure was edited by this audit.

## Assembly and chemistry decisions still open

- The PDB asymmetric unit contains chains A–D, but its `REMARK 350` lists
  two PISA-generated **dimers**, A/B and C/D, as separate biological
  assemblies. The [2JLP structure publication](https://doi.org/10.1016/j.jmb.2009.03.026)
  describes a functional homotetramer, and the [NCBI 2JLP page](https://www.ncbi.nlm.nih.gov/Structure/pdb/2JLP)
  separately displays an A–D tetrameric biological unit attributed to PISA.
  These representations differ from the two dimer assemblies in the pinned
  PDB and current RCSB page. Their derivations and the relationship of the
  deposited chains, crystal symmetry and intended full-length biological
  tetramer must be resolved before selecting an arrangement. A four-chain
  sequence audit does not settle their relative placement.
  The subsequent [contact audit](ASSEMBLY_CONTACT_AUDIT.md) establishes that
  the deposited dimers have cross-dimer contacts; it does not distinguish a
  biological interface from crystal packing or settle the alternative
  assembly representations.
- Different terminal gaps, flexible termini, uncertain cleavage and
  proteolytic processing, and unobserved position 213 require explicit model
  assumptions and provenance. The missing mature Cys219 and its possible
  interchain links cannot be reconstructed by assuming the PDB alone fixes
  their partners. The PDB lists intrachain Cys45–Cys190 and Cys107–Cys189;
  the biologically relevant disulfide states need a separate audit. Human
  SOD3 folding variants and processing are reported in
  [Petersen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2100054/).
- Glycosylation, metal occupancy, alternate copper positions, bridging
  histidine, waters, charges and spins remain open. The existing
  [metal-cluster design](../../20261105/sod3-metal/CLUSTER_DESIGN.md) is
  provisional. No SOD1 parameter transfer is assumed valid for SOD3.
- The control must receive its own metal-site and parameter assessment. No
  source, model, chain or mutation audit here establishes catalytic activity.

## Reproduction and checks

From the repository root, with Python 3.14.8 used for this record:

```sh
python3 research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/audit_sequence_panel.py > /tmp/sod3-sequence-panel-audit.json
cmp /tmp/sod3-sequence-panel-audit.json research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/sequence-panel-audit.json
cd research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3
python3 -m unittest -v test_audit_sequence_panel.py
```

The new checker reads the pinned FASTA and coordinate files and the existing
tracked `candidate-sequences.json`; it verifies all sequence changes and
source identities and emits a deterministic report. Four tests passed,
including rejection of unexpected extra substitutions even with a recomputed
hash, a wrong substitution, a stale hash, a missing chain and a failed source
pin. The earlier separate four-chain auditor's two tests also passed. Both
parsers produced the same per-chain observed counts and missing-position lists.
Both checks use the same source data and numbering premise; neither is independent
scientific review. Record a new report after any source, design or script
change; do not silently reuse these hashes for modeled structures.
