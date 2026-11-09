# SOD3 model preparation: sequence targets and reference-core scaffold

**2026-11-08 · Author: Codex · Development only.** These artifacts support
model building without depending on the concurrently changing Phase 2 engine.
They do not close a Phase 3 acceptance gate or constitute simulation inputs.

## Explicit targets

[model-targets.json](model-targets.json) records the four planned constructs,
roles, per-chain 222-residue working sequences, sequence hashes, all intended
substitutions and chain identifiers. It is generated from the pinned P08294
FASTA and the existing candidate-sequence definitions after checking every
substitution. Each construct has the same sequence on A, B, C and D; these
labels do not decide the biological placement of the chains. The unranked
N180A/R186A control is explicitly marked. The target starts at precursor 19;
the final cleavage and C-terminal processing state remain unresolved.

## Incomplete canonical inspection scaffold

[reference-core-inspection.pdb](reference-core-inspection.pdb) is an
**incomplete, protein-only inspection scaffold**, built deterministically from
the pinned 2JLP asymmetric-unit coordinates:

- Retain deposited protein `ATOM` records with blank or A alternate labels;
  clear retained alternate labels and preserve the source occupancies. Choosing
  A globally is a provisional inspection choice, not a physical ensemble or a
  scientific selection of every conformer.
- In every chain, rename deposited Thr40 to canonical Ala40 and remove its
  OG1 and CG2 atoms. N, CA, C, O and CB retain their source coordinates; no
  relaxation or geometry optimization was performed.
- Retain the source protein chain placements and TER records. Remove all
  HETATM records, including Cu, Zn, water and thiocyanate, and omit source
  header and connectivity records. Do not infer a metal, bond or disulfide
  model from this file. No hydrogens, missing termini, glycans, solvent,
  force-field terms or topology were added.

The alternate-B selection is characterized in the
[deposited atom inventory](deposited-inventory-by-alternate.json); it is not
used in this scaffold. The original deposited source remains unchanged in
[sources](sources/). The [independent record-level verification](reference-core-verification.json)
confirms 4,946 retained protein atom records, exactly eight removed Thr40
atoms and no other changes to the retained records beyond alternate-label
clearing and residue renaming. It checks file transformations, not molecular
geometry, biological tetramer placement or the correctness of the choice of
alternate coordinates.

The [reference-core audit](reference-core-audit.json) intentionally returns
**fail** for a complete-model check. On the observed residues it reports zero
reference-sequence mismatches and no missing standard heavy-atom names, but
chains A/B/C/D still lack 54/56/55/53 candidate mature residues respectively.
These include the missing R213 region and Cys219. The previous
[raw-deposition audit](deposited-model-audit.json) also fails: it rejects
alternate labels rather than treating the deposited data as a finished model.
Because it rejects those records, its raw missing-atom and residue counts are
not a count of experimental absence. The per-alternate inventory is the
appropriate source for that distinction.

## Model audit contract

[audit_prepared_model.py](audit_prepared_model.py) verifies each candidate
PDB's A–D protein `ATOM` records against the chosen target: positions 1–222,
exact standard residue identities, standard heavy-atom names, finite
coordinates and valid occupancies. It rejects duplicate heavy atoms,
unselected alternate locations, insertion codes, missing chains, wrong
mutations and incomplete or unexpected heavy-atom names. Terminal OXT is
optional only at position 222. It exits 0 on this **narrow name-and-sequence
check** and 1 when the check fails; malformed input may also raise an error.

It deliberately does **not** validate spatial geometry or clashes, atom
connectivity, bonds, chirality, protonation, glycan or metal identity, charges,
force-field parameters, disulfides, assembly placement, solvent, model
uncertainty or simulation behavior. `HETATM` records are counted and ignored;
hydrogen and deuterium atoms are not checked. A pass is not scientific or
production validation. The test suite intentionally constructs a complete
name-only synthetic fixture with coincident coordinates: it passes this narrow
check, illustrating why further physical checks are mandatory.

## Reproduction and verification

From the repository root, using Python 3.14.8:

```sh
python3 research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/build_model_targets.py > /tmp/sod3-model-targets.json
cmp /tmp/sod3-model-targets.json research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/model-targets.json
python3 research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/build_reference_core.py > /tmp/sod3-reference-core.pdb
cmp /tmp/sod3-reference-core.pdb research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/reference-core-inspection.pdb
python3 research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/verify_reference_core.py > /tmp/sod3-core-verification.json
cmp /tmp/sod3-core-verification.json research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/reference-core-verification.json
python3 research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/audit_prepared_model.py SOD3_reference /tmp/sod3-reference-core.pdb > /tmp/sod3-core-audit.json
# The preceding audit exits 1 by design because the scaffold is incomplete.
cmp /tmp/sod3-core-audit.json research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/reference-core-audit.json
cd research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3
python3 -m unittest -v test_prepared_model.py test_audit_sequence_panel.py test_inspect_2jlp_interfaces.py
```

The suite tests correct target roles and mutations; rejection of missing
chains, residues or side-chain atoms, wrong constructs, alternate labels and
nonfinite coordinates; source alternate sensitivity; and detection of an
unauthorized coordinate change. Source-byte hashes and script hashes are
recorded in the outputs. All checks concern the same source and cannot replace
independent application validation or scientific review.
