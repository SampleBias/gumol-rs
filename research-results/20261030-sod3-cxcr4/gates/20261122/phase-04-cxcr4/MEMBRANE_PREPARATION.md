# Mature CXCR4 complexes and membrane preparation

The working panel uses four CXCR4 constructs, two matched receptor C-tail starts, CXCL12α and the Gi heterotrimer. The new termini and membrane packing are shared across the panel to preserve the intended comparison. The force-field choice defines an unmodified, nucleotide-free starting state. Ligand affinity, active-state lifetime and membrane equilibration require separate evidence.

## Sequence and structural choices

| Chain | Included author residues | Working choice |
| --- | --- | --- |
| A · CXCR4 | 1–352 or 1–333 | Canonical receptor background with the reference, R334X, E343K or E343D tail. |
| B · Gβ1 | 2–340 | Include mature Ser2. |
| C · Gαi1 | 2–354 | Remove the deposited initiator Met1. Retain Gly203 and Ala326, which agree between 8K3Z and canonical P63096. The engineered G203A/A326S protein described in the experimental methods is a separate sensitivity case. |
| D · CXCL12α | 1–68 | Mature ligand, beginning at precursor position 22. |
| G · Gγ2 | 2–68 | Use the mature sequence through Cys68 with free, unmodified termini in this baseline. |

8K3Z supplies the observed complex. The pinned 2N55 NMR ensemble supplies experimental geometries for the extracellular receptor and ligand extensions. Its engineered monomeric ligand and isolated receptor peptide differ from the 8K3Z assembly. The builder checks the donor identities in the segments it uses. The earlier build records the experimental tags, receptor–Gβ tether, omitted scFv16 stabilizer and Giα reconstruction. [Active scaffold and experimental construct](README.md) · [Mature sequence references](PARTNER_ATOMS.md) · [2N55 deposition](https://www.rcsb.org/structure/2N55)

The builder places each of 20 NMR receptor conformers at the 8K3Z Lys25 backbone. It samples rotations about the Lys25 N–Cα and Met24 Cα–C bonds, ranks placements by short contacts, then refines the N-terminal heavy atoms with the rest of the complex fixed. The fixed terminal cap used to assign local bonded parameters is discarded. PDB readback checks sequence, atom inventories, handedness, peptide planes, contacts and new residue bond lengths and angles. Conformer 15 retained a short contact and was rejected. Conformer 10 passed. Its two starting rotations were 10° and 80°. These data support one extracellular starting geometry. [Fit](fit_receptor_terminus.py) · [Coordinate readback](audit_mature_complexes.py) · [Eight-model manifest](mature/mature-manifest.json)

For new partner residues, the builder uses observed amino-acid side-chain templates, trans-peptide construction and a steric screen. The ligand backbone also samples residue-specific torsions from 2N55. Gγ2 requires a −60° rotation of the previously modeled Glu63 oxygen about Cα–C to accept Lys64. The positive Glu63 φ of 24.23° persists. The four disulfides are A28–274, A109–186, D9–34 and D11–50. All retained parent atom positions except that modeled oxygen are recovered at PDB precision. The same 43 newly modeled residues are used in all eight complexes. [Builder](build_mature_complexes.py) · [Mature coordinate archive](mature/complexes.tar.xz)

## Chemical state and sensitivity

The static baseline uses ff14SB protein, Lipid21 POPC, TIP3P and its sodium and chloride parameters. The protein preparation uses charged free termini, standard charged Asp/Glu/Lys/Arg, neutral ε-protonated histidines, four oxidized disulfides and ordinary thiols elsewhere. Hydrogen placement uses pH 7.4 as a preparation setting. The choice fixes one protonation state across both temperatures. Each package records its residue templates, atom indices and force-field file hashes.

| Assumption | Consequence and sensitivity check before interpreting construct effects |
| --- | --- |
| Unsulfated, unglycosylated receptor N-terminus | Compare an independently prepared extracellular start and a justified modification state. Monitor ligand contacts at the N-terminus. Experiments resolve CXCL12 recognition of sulfated Tyr7, Tyr12 and Tyr21 with a dimeric ligand. [2K05 deposition](https://www.rcsb.org/structure/2K05) |
| Unphosphorylated receptor tails, single histidine tautomer rule | Test relevant tail phosphostates and plausible protonation microstates on matched structures. Keep tail truncation and charge changes attributable to their declared chemistry. |
| Free Gi termini, omitted Gi lipid anchors and Gγ2 terminal methylation | The free Gα and Gγ termini have different membrane affinity and charge from their modified counterparts. Compare lipidated partners and alternative Gγ2 terminal geometries before interpreting Gi placement. [Gαi1](https://www.uniprot.org/uniprotkb/P63096/entry) · [Gγ2](https://www.uniprot.org/uniprotkb/P59768/entry) |
| One modeled Giα helical-domain placement and the canonical Giα background | Compare hinge and domain poses and the experimental 203/326 background separately. Track the uncertain downstream hinge and partner contacts. [Domain model](GI_DOMAIN.md) |
| Pure POPC and a seven-helix membrane frame | Vary insertion depth and tilt, then compare a justified cholesterol-containing or mixed bilayer. Leaflet balance, hydration and periodic clearance are starting-geometry checks. A living-cell membrane has different composition and asymmetry. |

## Bilayer build and readback

The builder tiles whole molecules from OpenMM’s POPC coordinates. It uses the same box and membrane frame for both starts of every construct. It removes lipids too close to the union of all eight proteins and balances leaflet counts. It tiles intact TIP3P waters at source density, screens periodic contacts, and excludes bulk water oxygens within 15 Å of the provisional midplane. This initialization can omit internal receptor waters. Sodium and chloride replace waters to supply nominal 0.15 M added salt plus neutralization. Concentration is estimated from water count. Ion counts therefore track the construct charge. Each pair shares a topology, solvent and ions. The eight coordinate files retain their distinct protein starting states. [Packing](pack_membrane.py) · [Amber export](build_membrane_package.py) · [OpenMM force fields](https://docs.openmm.org/latest/userguide/application/02_running_sims.html)

The Amber readback checks the five sequences, peptide and disulfide bonds, every solute index, heavy coordinates after translation, the 592 transmembrane backbone indices, charges, periodic contacts, leaflet and solvent inventories. The supplied Gumol configuration requests zero steps, a 10 Å cutoff, unshifted LJ with analytical dispersion correction, and order-six PME with a 0.75 Å spacing target. A successful import covers the initialized topology and coordinates. [Amber readback](audit_membrane_package.py)

## Conditioning and pressure route

The candidate route is restrained fixed-cell minimization with progressive restraint removal, constrained heating, then semi-isotropic molecular Monte Carlo pressure coupling at 1 bar with CSVR. Before moving to pressure coupling, assess finite energies and forces, regenerated constraint targets, maximum relative constraint error of 0.0001, minimum intermolecular heavy distance of 2.0 Å, unrestrained tangent-force component RMS at most 10 kJ/mol/nm, maximum atom norm at most 100 and maximum residue RMS at most 25. Use the Phase 2 reference protocol’s force definition and recheck the serialized checkpoint. A local conditioning trial may establish engineering progress before these limits are met. [Phase 2 preparation limits](../../20261109/phase-02-build/membrane-preparation-protocol-v1.json)

The Phase 2 1,000-step pilot exercised pure POPC at 303.15 K with a 1 fs step, hydrogen-bond constraints, semi-isotropic pressure proposals every four steps and a finer 0.5 Å PME spacing. Before a CXCR4 pilot, verify forces and restart behavior on the actual complex, qualify restrained heating and release, establish a measured compute budget, and predeclare stationarity criteria for area, thickness, order and receptor insertion. Independent review is deferred to final project QC. The Phase 2 physical ensemble and study-temperature gates still apply. [Phase 2 pilot](../../../../../docs/study-readiness/phase-02-gpu-pilot-20261119-completed.md) · [Equilibration stages](../../20261109/phase-02-build/MEMBRANE_EQUILIBRATION_STAGES_20261112.md)

For each starting box, compare a Gumol CPU single point with a separately assembled OpenMM CPU calculation on the same Amber files. Use the Gumol-reported PME splitting coefficient and grid, the same cutoff and dispersion convention, and flexible water for this static force comparison. Apply the existing static development tolerances of 0.01 kJ/mol per atom in potential energy and 2 kJ/mol/nm in force-component RMS. Report the maximum atom force difference separately. Each comparison covers its packed starting geometry. [Previous static comparison](../../20261108/phase-03-sod3/SOLVATED_PANEL.md)

## Packaged inputs and measured results

Each archive contains the two Amber starting coordinates, their common topology, the zero-step Gumol input, the solute atom map, the transmembrane indices and the build manifests. The two starts use seeds 41001 and 41002. The four archives were reopened and all 48 files matched the files used for the measurements by SHA-256. All four pairs were also rebuilt with the final scripts and all 48 resulting files matched the distributed packages byte for byte. The per-model report includes the archive digests, native validation, topology readback and numerical comparisons. [Panel readback](membranes/panel-readback.json)

| Construct and archive | Atoms per box | Waters | Sodium / chloride | Solute charge |
| --- | ---: | ---: | ---: | ---: |
| [Reference](membranes/reference.tar.xz) | 266,965 | 63,648 | 173 / 174 | +1 |
| [R334X](membranes/R334X.tar.xz) | 266,712 | 63,647 | 173 / 175 | +2 |
| [E343K](membranes/E343K.tar.xz) | 266,968 | 63,646 | 173 / 176 | +3 |
| [E343D](membranes/E343D.tar.xz) | 266,962 | 63,648 | 173 / 174 | +1 |

All boxes measure 127.402 × 133.748 × 169.000 Å and contain 213 POPC molecules per leaflet. The residual exported charge is about 0.000004 e in each box. Gumol reports 54 proper dihedral paths without explicit Amber terms in each model. For each path the source protein force field also has zero active torsion. All solute exclusions and scaled 1–4 interactions match on readback. Across the eight static comparisons, the largest absolute energy difference per atom was 0.00003340 kJ/mol, the largest force-component RMS difference was 0.01406 kJ/mol/nm and the largest individual atom force-vector difference was 2.730 kJ/mol/nm. The RMS comparison uses all atoms. [Per-model counts, coefficients and static errors](membranes/panel-readback.json)

## Reproduction

Run from this directory in a clean scratch destination with Python 3.12, NumPy 2.5.4, SciPy 1.17.1, OpenMM 8.6.1, ParmEd 4.3.1 and PDBFixer 1.12.0. The offline force-field and source digests are recorded in the build manifests. The commands below rebuild one pair, compare it to its archive and replay both numerical checks. Repeat with each construct name from the table. The mature model test also rebuilds all eight upstream PDB files.

```sh
export OPENMM_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=2
phase_dir=$PWD
repo_root=$(git rev-parse --show-toplevel)
work_dir=$(mktemp -d)
construct=reference
python -B -m unittest discover -v
python -B build_membrane_package.py "$construct" "$work_dir/rebuilt"
mkdir "$work_dir/archived"
tar -xJf "membranes/$construct.tar.xz" -C "$work_dir/archived"
diff -qr "$work_dir/archived" "$work_dir/rebuilt"
(cd "$repo_root" && cargo build --locked --release -p gumol --features pme --bin gumol --example phase3_amber_singlepoint)
bin_dir=${CARGO_TARGET_DIR:-$repo_root/target}/release
for package in "$work_dir"/archived/CXCR4_*; do
    label=$(basename "$package")
    python -B "$phase_dir/audit_membrane_package.py" "$package"
    "$bin_dir/gumol" --validate --output-format json "$package/import.toml"
    "$bin_dir/examples/phase3_amber_singlepoint" "$package/import.toml" "$work_dir/$label.forces" > "$work_dir/$label.log" 2>&1
    python -B "$phase_dir/compare_membrane_point.py" "$package" "$work_dir/$label.log" "$work_dir/$label.forces"
done
```

## Historical reference conditioning through stage 9

The subsequent local build resolved the force peaks below and advanced reference 41001 through native CPU startup. [Current endpoint and remaining qualification](REFERENCE_STARTUP.md)

The conditioning trial used reference start 41001. The first two checkpoints ran on two OpenMM CPU threads. The 900-second CPU trial expired during the next stage. The remaining restrained and unrestrained stages ran locally on a GeForce GTX 1050 Ti with the OpenMM 8.6.1 CUDA 12 plugin in mixed precision. The cell stayed fixed. The preparation model contains 235,151 hydrogen-bond and rigid-water constraints, including 63,648 water H–H constraints. Protein-heavy-atom restraint strengths were 1,000, 100 and 0 kJ/mol/nm². [Conditioning program](condition_membrane.py) · [Baseline stage measurements](membranes/conditioning/baseline.json) · [Baseline restart](membranes/conditioning/stage-5.inpcrd.xz)

After the baseline schedule, the unrestrained force-component RMS was 4.759 kJ/mol/nm, below the limit of 10. The largest atom force was 790.59 against a limit of 100, and the largest residue RMS was 161.00 against a limit of 25. A tighter whole-system minimization lowered the global RMS to 2.145, but left 897.52 on Giα Asp26 CG. A subsequent minimization moved only the 8,774 atoms outside the constraint graph and lowered the maximum to 173.08 on Giα Glu116 CB. A constrained relaxation of complete residues within 3.5 Å of residual outliers reduced the potential energy further and returned the peak to Asp26. The endpoint report retains each attempt and the corresponding coordinate digest.

A second free-particle minimization after that constrained relaxation stopped after one iteration. The CPU then reloaded the final coordinates without moving them. It measured a maximum atom force of **639.13 kJ/mol/nm** at Giα Asp26 CG (Amber atom 11,156), a maximum residue RMS of **131.51**, and a system component RMS of **1.575**. The relative constraint error was 1.24 × 10⁻⁷ and there were zero intermolecular heavy-atom pairs below 2 Å. At stage 9 the atom and residue force checks failed and propagation was withheld. The lowest atom maximum through that stage was 173.08. Both historical coordinate sets are preserved. [Best peak-force checkpoint](membranes/conditioning/stage-7.inpcrd.xz) · [Final coordinates](membranes/conditioning/endpoint.inpcrd.xz) · [All conditioning stages](membranes/conditioning/endpoint.json) · [CPU readback](membranes/conditioning/checkpoint-readback.json)

A CPU force-group check at Asp26 CG traced the recurring residual mainly to its bonded geometry. Between stages 7 and 8, the harmonic bond force vector changed from (−81.85, 33.96, 13.27) to (−552.04, −1.85, 325.74) kJ/mol/nm. The nonbonded force vector changed from (−7.01, −335.91, 285.13) to (−9.25, −334.43, 289.72). The follow-up used coupled damping and rigid-water corrections, then repeated the atom and residue checks on the serialized reference. Full heating and pressure qualification on this reference precede extending the route to the remaining starts. [Follow-up evidence](REFERENCE_STARTUP.md)

To replay a saved reference endpoint, extract the reference archive into the scratch directory from the example above. The measurement reads the exact serialized Amber positions, keeps the original fixed cell, restores no restraints and evaluates all atoms on CPU. A nonzero exit with a completed report means the prescribed force or geometry checks failed. To replay the preparation from scratch, run the program without a follow-up flag on the original package, then use the new output directory as the input to each successive follow-up. The recorded follow-ups used `--refine`, `--relax-free`, `--relax-peaks` and `--relax-free` in order. Each writes a new directory and checks its parent restart digest. Mixed-precision GPU minimization can yield numerical differences across devices.

```sh
package="$work_dir/archived/CXCR4_reference-41001"
mkdir "$work_dir/endpoint"
cp membranes/conditioning/endpoint.json "$work_dir/endpoint/conditioning.json"
xz -dc membranes/conditioning/endpoint.inpcrd.xz > "$work_dir/endpoint/stage-9.inpcrd"
python -B condition_membrane.py "$package" "$work_dir/remeasured" --resume "$work_dir/endpoint" --measure
```
