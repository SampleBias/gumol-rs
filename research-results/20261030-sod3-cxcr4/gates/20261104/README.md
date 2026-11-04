# Restored POPC and reference preparation, 2026-11-04

Status: **diagnostic only; the membrane and protein production gates remain open**.
**Correction:** These initial comparisons omitted the source topology's 45,568
explicit `[ pairs_nb ]` terms in both the OpenMM GROMACS reader and the Amber
conversion. The close source/conversion agreement below is therefore not
evidence of the original force field's preservation. The 10-step smoke used
that incomplete conversion. See `multiconfig/README.md` for the corrected
conversion and new comparisons.
Repository HEAD was `292e2b9fb47d80f593cbdd1be5ac6833468ee2eb`, with local
changes including the snapshot example and comparison tools. CPU calculations
used Rust/Cargo 1.97.0, Python 3.12.14, OpenMM 8.6.1, ParmEd 4.3.1, NumPy
2.5.4, PDBFixer 1.12, and four threads for the snapshot calculations. Hardware
and dependencies should be recorded again on the eventual production host.

## Restored inputs

`fetch_inputs.py` downloaded both deposited structures and the Zenodo POPC
topology and coordinates and verified all four recorded SHA-256 checksums.
`source/` is ignored because these are downloaded/generated artifacts. Official
UniProt FASTA files for P08294 and P61073 were also downloaded into `source/`;
their full headers and checksums are in `../../candidate-sequences.json`.
The environment used here is
`/home/s4mpl3bi4s/.cache/rust-tmp/gumol-study-venv`, and diagnostic Amber and
force snapshots are in the sibling `gumol-study-popc` directory. Those local
paths are not portable and may be cleared.

ParmEd again warned that 45,568 1–4 pairs were missing from the GROMACS pair
section and set to zero. The diagnostic conversion changed 3,456 torsion
periodicities from zero to one only where the amplitude was zero. Neither fact
establishes force-field equivalence for dynamics.

## Static energy and force comparisons

All comparisons below use the same 32,512-atom configuration, 10 Å cutoff,
no constraints during force evaluation, and OpenMM CPU. Dispersion correction
is disabled on the OpenMM reference for this table, matching the zero tail term
reported by Gumol. The OpenMM PME error tolerance is 1e-7. Gumol's Ewald
accuracy parameter is an independent implementation-specific estimate, not
the same error measure as OpenMM's tolerance.

| Gumol calculation | Gumol accuracy | Energy difference (kJ/mol) | Force-component RMS difference (kJ/mol/nm) | Maximum per-atom force difference (kJ/mol/nm) |
| --- | ---: | ---: | ---: | ---: |
| PME, 1 Å grid target and order 4 | 1e-5 | -4.3761 | 0.44277 | 3.93668 |
| Direct Ewald | 1e-5 | -17.6610 | 0.46977 | 4.14778 |
| PME, 1 Å grid target and order 4 | 1e-7 | -7.5579 | 0.12255 | 1.09136 |
| PME, 0.75 Å grid target and order 4 | 1e-7 | -2.2076 | 0.03437 | 0.44489 |
| PME, 0.5 Å grid target and order 4 | 1e-7 | -0.2634 | 0.00983 | 0.10786 |
| Direct Ewald | 1e-7 | -4.5872 | 0.02612 | 0.42425 |
| PME, 0.5 Å grid target and order 4 | 1e-9 | -2.1060 | 0.02040 | 0.22771 |
| PME, 0.35 Å grid target and order 4 | 1e-9 | -0.2985 | 0.00607 | 0.07535 |
| PME, 0.25 Å grid target and order 4 | 1e-9 | +0.0583 | 0.00311 | 0.05718 |
| Direct Ewald | 1e-9 | -0.7101 | 0.00436 | 0.07028 |
| Direct Ewald | 1e-11 | +0.1376 | 0.00239 | 0.05627 |

Energy differences are Gumol minus OpenMM. The reference is not exact: OpenMM
1e-6 versus 1e-7 differed by 0.00092 kJ/mol/nm force-component RMS, and 1e-8
versus 1e-7 differed by 0.00085. See `convergence.json` for all saved summary
values. At OpenMM 1e-7, the GROMACS original and Amber conversion differed by
about 0.00039 kJ/mol and 0.000076 kJ/mol/nm force-component RMS; see
`openmm-1e-7.json`. The previous default-dispersion comparison is preserved as
`baseline-comparison.json`.

The progressive direct-Ewald agreement supports a convergence explanation for
much of the discrepancy on this snapshot. Refining the PME grid also improved
the force agreement in this sweep. Tightening the splitting estimate while
holding the grid at 0.5 Å worsened it, so the parameters must be checked
together. `amber_pme_spacing` now exposes the target mesh spacing; its default
remains 1 Å, with order 4. These comparisons do not validate a trajectory.
We did not set prospective acceptance thresholds before seeing these results,
so there is no pass/fail conclusion. Before production, establish thresholds
from independent references, perform matched mesh/accuracy and component-wise
comparisons across configurations, confirm 1–4 and water semantics, and
validate constrained dynamics and membrane ensemble observables.

For an initial execution check, a CPU-only run at 303 K completed ten 2 fs
steps with hydrogen-bond constraints, CSVR, a 0.35 Å target mesh and Ewald
accuracy 1e-9. The CLI reported 19.95 seconds including setup and 20 fs of
physical time (`popc-10step.json`). It emitted the previously described
potential warnings. Ten steps are insufficient to assess ensemble properties,
constraint stability or reliable production throughput.

## Protein reference preparation

`../../prepare_candidate_sequences.py` verified the source PDB checksums,
checked observed 2JLP and 3ODU residues against the official sequences, and
created all eight sequence records in `../../candidate-sequences.json`. The
only mismatches in the inspected ranges are 2JLP T40 versus canonical A58
(precursor numbering) and 3ODU W125 versus canonical L125.

`../../prepare_reference_scaffolds.py` built preliminary SOD3 and CXCR4
scaffolds under `source/derived/`, reverted those positions, rebuilt three
CXCR4 sidechain heavy atoms, and verified every retained residue against its
canonical sequence. Metadata and checksums are in `reference-scaffolds.json`.
The SOD3 scaffold is a single truncated chain with Cu and Zn; the CXCR4
scaffold is split into chains A/B at the fusion gap. Missing termini, SOD3
assembly and glycan, CXCR4 loop reconstruction, metal parameters, membrane,
solvent, hydrogens and parameterization are not resolved. These are inspection
scaffolds, not validated structures or simulation inputs. Filtering removes
deposited sequence records, so PDBFixer's empty missing-residue report is not
evidence that the full protein has no missing residues.

## Reproduction

The earlier conversion path is deliberately blocked because it omitted source
pair interactions. See `multiconfig/README.md` for the corrected diagnostic
and its reproduction steps. The old values remain here as a historical record
of the incomplete system, not as a production input or validation.
