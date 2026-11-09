# 2JLP asymmetric-unit contact audit

**2026-11-08 · Author: Codex · Exploratory structural inspection.** The
deposited A–D arrangement is a concrete starting candidate for further
tetramer investigation. The observed contacts do not establish its biological
assembly or validate a full-length model. No assembly is selected here.

## Question and method

The [sequence audit](README.md) records the differing assembly presentations:
the pinned PDB and [RCSB](https://www.rcsb.org/structure/2JLP) list A/B and
C/D as separate PISA dimers, while the [NCBI 2JLP page](https://www.ncbi.nlm.nih.gov/Structure/pdb/2JLP)
displays a PISA-attributed A–D tetramer; the [structure publication](https://pubmed.ncbi.nlm.nih.gov/19289127/)
describes a functional homotetramer. No NCBI assembly coordinates or PISA
version were acquired for a coordinate-level comparison. These descriptions
must not be assumed to use identical versions, transformations or criteria.

On 8 Nov 2026 an attempt to retrieve NCBI's default unit through its
documented `mmdb_strview.cgi` PDB endpoint (`uid=2jlp`, `buidx=1`,
`fileformat=pdb`, `complexity=3`) returned a reCAPTCHA HTML challenge, not a
coordinate file. The response was rejected as data and was not included in
this evidence set. The coordinate comparison therefore remains open.

We measured pairwise distances in the **untransformed deposited asymmetric
unit**, using protein `ATOM` heavy atoms only. Hydrogens, metals, solvent,
thiocyanate, symmetry mates and missing residues were excluded. For alternate
coordinates we measured blank+A and blank+B separately; this is a sensitivity
check, not a claim that every selected alternate is one physical global
conformation. Occupancy was not used as a weight. A contact is an atom pair
at distance ≤4.0 or ≤5.0 Å. These cutoffs were chosen for descriptive
inspection and are **not** prespecified acceptance thresholds, energies,
buried surface areas, hydrogen-bond assignments or proof of association.

## Observations

Results below show blank+A; blank+B is shown separately for the 5 Å counts.
The exact atom and residue contact pairs are in [2jlp-interfaces.json](2jlp-interfaces.json).
One residue pair can contain many atom pairs; contacts are not independent
observations.

| Chain pair | Minimum heavy-atom distance, Å (A) | Atom pairs ≤4 Å (A) | Atom pairs ≤5 Å (A / B) | Residue pairs ≤5 Å (A / B) |
| --- | ---: | ---: | ---: | ---: |
| A–B | 2.771 | 89 | 400 / 400 | 48 / 48 |
| C–D | 2.764 | 101 | 412 / 411 | 50 / 49 |
| A–C | 2.761 | 36 | 105 / 95 | 16 / 14 |
| B–D | 2.725 | 41 | 113 / 101 | 16 / 14 |
| B–C | 3.364 | 7 | 34 / 47 | 3 / 3 |
| A–D | 13.438 | 0 | 0 / 0 | 0 / 0 |

The pattern contains substantial A–B and C–D contacts and additional A–C,
B–D and smaller B–C contacts. Each pair of the listed dimers has at least
one cross-dimer contact in both alternate selections; A–D has none within
5 Å. Thus A–D are spatially connected as deposited, rather than two spatially
isolated dimers. Contact counts alone do not distinguish a biological
interface from crystal packing, quantify interface stability or identify
which assembly the NCBI viewer displays.

In blank+A, mature Cys195 appears among the ≤5 Å contacts for A–B and C–D.
This establishes only proximity in the truncated crystal coordinates; it
does not predict the structural or biological effect of C195S. Mature 213
and 219 are absent from all chains, as are the long N-terminal regions, so
these measurements cannot assess their contacts or interchain disulfides.
The primary [structure publication](https://pubmed.ncbi.nlm.nih.gov/19289127/)
describes flexible terminal regions. Full-length placement and alternative
folding/disulfide and processing states remain explicit model uncertainty.

## Verification and limitations

The Python/NumPy implementation reports each chain pair twice, with separate
alternates and both cutoffs. A separate standard-library scalar enumeration
matched minimum distances to the report's six-decimal rounding, all atom-pair
counts and exact residue-pair sets for all 12 conformer/chain pairs at both
cutoffs. Its [cross-check record](interface-crosscheck.json) pins the source,
report and script hashes. The test suite checks a small independent distance
example including the cutoff boundary, alternate selection, duplicate atoms,
invalid cutoffs and nonfinite coordinates. This is computational checking of
the same input, not independent scientific validation.

Run from the repository root (recorded environment: Python 3.14.8, NumPy
2.5.4):

```sh
python3 research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/inspect_2jlp_interfaces.py > /tmp/2jlp-interfaces.json
cmp /tmp/2jlp-interfaces.json research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/2jlp-interfaces.json
python3 research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/crosscheck_interface_counts.py > /tmp/2jlp-interface-crosscheck.json
cmp /tmp/2jlp-interface-crosscheck.json research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/interface-crosscheck.json
cd research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3
python3 -m unittest -v test_inspect_2jlp_interfaces.py
```

Before choosing a working arrangement, obtain and pin the actual alternative
assembly coordinates and their transformation/version metadata, compare them
to the deposited arrangement, and reconcile the published interface with
crystal symmetry and missing terminal/disulfide information. Then specify
reproducible full-length candidate models and alternatives; do not elevate
this contact screen into a gate pass.
