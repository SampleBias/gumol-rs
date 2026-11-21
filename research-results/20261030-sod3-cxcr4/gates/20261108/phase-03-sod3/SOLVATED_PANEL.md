# Solvated SOD3 tetramers and metal-site transfer tests

The four Amber packages model intact mature human SOD3, residues 1–222, on the same canonical Ala40 background. Each contains an explicit atom map, a topology, coordinates and a zero-step Gumol PME input. N180A/R186A remains the unranked control. The packages support static sensitivity comparisons. Selection of study chemistry and biological interpretation remain open. [Phase 3 acceptance criteria](../../../../../docs/study-readiness/phase-03-sod3-models.md)

## Chemistry encoded in the packages

| Feature | Build decision |
| --- | --- |
| Assembly and processing | Use the four-chain 2JLP core and the intact terminal reconstruction. Form Cys219 A–D and B–C, plus Cys45–190 and Cys107–189 on each chain. Retain free Cys195 except in C195S. The processed and other pairing alternatives are described in the [coordinate study](INTACT_PANEL.md). |
| Glycans | Attach one core-fucosylated, disialylated FA2G2S2 glycan at Asn89 on each chain. The 12 monosaccharides and all link positions per glycan are specified in the [glycan record](ASN89_GLYCAN.md). Endogenous microheterogeneity remains unresolved. |
| Metals | Put the deposited Cu alternate A and Zn on each chain. Use four reduced Cu(I) and four Zn(II) ions. This deliberately uses the hydrated-ion nonbonded potential as the comparator. The reduced Cu(I) first shell has His96 ND1, His98 NE2 and His163 NE2. The Zn environment contains His113 ND1, His121 ND1, His124 ND1 and Asp127. No covalent metal–ligand bonds or crystallographic water are imposed. [Cu(I) TIP3P parameters](https://raw.githubusercontent.com/Amber-MD/AmberClassic/main/dat/leap/parm/frcmod.ions1lm_126_tip3p) |
| Protonation | Use neutral HIE for His96, His113, His121 and His124, HID for His98 and His163, and HIE for other histidines. Use conventional ionized Asp/Glu and Lys/Arg, charged chain termini, and CYX on disulfides. The builds represent a fixed protonation hypothesis. |
| Environment | Use ff14SB, GLYCAM06j-1 and flexible explicit TIP3P. Add at least 1.1 nm bounding-box clearance at each face before solvent placement. Neutralize and add nominal 0.15 M NaCl. Round box dimensions upward to 0.1 nm. The package manifest records actual dimensions and counts. |

## Files and reproduction

The built packages are under `dev_archive/generated/phase-03-sod3/20261120-reduced/` in this checkout. The topology and coordinates are a matched pair. Use the package's 1-based Amber indices when interpreting coordinates. The endpoint map translates the previously defined common backbone, donor atoms, cysteines, glycosylation site and panel positions through every format conversion. [Matched Amber indices](solvated-panel/atom-selections.tsv)

From the repository root, choose an empty destination under an existing directory. The Python environment for packaging needs OpenMM, ParmEd and NumPy. Quantum replay additionally uses PySCF, tblite and SciPy with the versions in the records. Example for the reference system follows.

```sh
phase=research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3
package=/tmp/SOD3_reference
OPENMM_CPU_THREADS=2 python "$phase/build_solvated_panel.py" SOD3_reference "$package"
OPENMM_CPU_THREADS=1 python "$phase/inspect_solvated_panel.py" "$package" --save-field /tmp/reference-field.npz
cargo build --release --features pme --bin gumol --example phase3_amber_singlepoint
target/release/gumol --validate --output-format json "$package/import.toml"
RAYON_NUM_THREADS=2 target/release/examples/phase3_amber_singlepoint "$package/import.toml" /tmp/reference-forces.txt > /tmp/reference-singlepoint.log
OPENMM_CPU_THREADS=2 python "$phase/compare_solvated_static.py" "$package" /tmp/reference-singlepoint.log /tmp/reference-forces.txt --matched-pme
```

The other package names are `SOD3_C195S_mature`, `SOD3_R213G_mature` and `SOD3_N180A_R186A_mature`. OpenMM's hydrogen minimization may vary numerically between platforms. Amber topology headers include a generation date. The recorded hashes identify the exact tested package bytes. The 1-based selection map includes the eight metal ions. Its `mature_or_hetero` column uses 225 for Cu and 226 for Zn. These ions have no precursor sequence position.

To replay the four static comparisons, use the archived package root as `packages`, or point it to four newly generated packages. Run this block from the repository root in Bash using the PME release build above. Diagnostics and force files go into a new scratch directory.

```sh
packages=dev_archive/generated/phase-03-sod3/20261120-reduced
logs=$(mktemp -d)
(
set -e
export OPENMM_CPU_THREADS=2 RAYON_NUM_THREADS=2
for item in 'reference SOD3_reference' 'C195S SOD3_C195S_mature' \
            'R213G SOD3_R213G_mature' 'control SOD3_N180A_R186A_mature'; do
    read -r label name <<< "$item"
    dir="$packages/$name"
    python "$phase/inspect_solvated_panel.py" "$dir" > "$logs/readback-$label.json"
    target/release/gumol --validate --output-format json "$dir/import.toml" \
        > "$logs/valid-$label.json" 2> "$logs/valid-$label.log"
    target/release/examples/phase3_amber_singlepoint "$dir/import.toml" "$logs/forces-$label.txt" \
        > "$logs/single-$label.log"
    python "$phase/compare_solvated_static.py" "$dir" "$logs/single-$label.log" \
        "$logs/forces-$label.txt" --matched-pme > "$logs/result-$label.json"
done
python "$phase/record_solvated_panel.py" "$packages" "$logs" > "$logs/comparison.json"
python "$phase/map_solvated_selections.py" "$packages" > "$logs/selections.tsv"
)
```

A separate reader identifies chains directly in the Amber residue fields and restart coordinates. All four topologies store the protein chains in A, D, B, C order. The Cα coordinates at mature residues 75, 120 and 170 identify each chain against 2JLP. All 16 sequences agree with the pinned precursor after cleavage and the specified mutations. The readback verifies all 2,716 selection rows per construct, including the 2,624 common backbone atoms and eight metals. The solute coordinates also match in each solvent-relaxed restart. Reproduce it with `python "$phase/audit_amber_endpoints.py" "$packages"`. [Per-package hashes and readback](solvated-panel/endpoint-readback.json)

## Validation and parameter derivation

The readback checks heavy coordinates, all solute identities and covalent bonds, ion and water counts, box dimensions, residue sequences, net charge, atom Lennard-Jones parameters, explicit exclusions and every solute 1–4 exception against the force-field assignment. It enumerates proper paths without a corresponding Amber term and checks those paths against active source torsions. Gumol's import and the OpenMM static check use the same periodic coordinates. An initial comparison with the default PME settings exceeded the provisional metal-force threshold on reference Zn. The refined comparison uses the same grid dimensions and Ewald splitting coefficient in both engines. [Original comparison](solvated-panel/reference-default-pme.json) · [Prospective screens and refinement](metal-cluster/environment/PROTOCOL.md)

All four packages passed the matched PME comparison. The signed energy difference is Gumol minus OpenMM. Force errors use kJ/mol/nm. The bonded energies agreed within 4.3 × 10⁻⁸ kJ/mol per box. Each topology had 104 proper atom paths with no Amber parameter. The source force field had zero active torsions on those paths, and the solute 1–4 coefficient check found zero mismatches. [Per-chain metal geometry, forces, import diagnostics and package hashes](solvated-panel/comparison.json)

The checks used Rust 1.97.0 and the working-tree Amber reader and topology changes on commit `3adb8aa`. The CLI embeds an older cached version suffix, `292e2b9`. The PME CLI executable SHA-256 was `970b513fcdeb0c069ff44ea6d61c677ef439f630cb3010881dd7d4f002853b8a`. The single-point executable SHA-256 was `4c47430722fb9da1f85d5d37cff1be75010cd8f6c7b2b13f2e0f292785bd8035`.

| Construct | Atoms | Energy difference (kJ/mol/atom) | RMS force component error | Largest metal vector error |
| --- | ---: | ---: | ---: | ---: |
| Reference | 309,516 | −0.00006547 | 0.0833 | 0.469 |
| C195S | 309,528 | −0.00005004 | 0.0718 | 0.467 |
| R213G | 307,539 | −0.00005944 | 0.0708 | 0.501 |
| N180A/R186A | 311,606 | −0.00005459 | 0.0638 | 0.450 |

The largest individual force-vector discrepancy across these boxes was 14.52 kJ/mol/nm on a solvent atom. Raw starting coordinates also produced absolute force magnitudes above 200,000 kJ/mol/nm in every box. With the solute fixed, a minimization limited to 60 iterations reduced the solvent RMS force component from 2,861–3,164 to 52.8–58.8 kJ/mol/nm. All four solutes had zero displacement. The largest remaining individual solvent forces ranged from 7,677 to 18,408 kJ/mol/nm. Each package retains the separate restart `solvent-relaxed.inpcrd` and a Gumol-validated zero-step `solvent-relaxed.toml`. The matched static comparison above uses the original coordinates. Equilibration and trajectory stability remain open. [Solvent forces, displacements and restart hashes](solvated-panel/solvent-relaxation.json)

To reproduce the diagnostic from one archived topology, run `python "$phase/relax_solvent.py" "$dir" "$logs/solvent-relaxed.inpcrd" --iterations 60` with a new output path. A copy of the original import TOML that points `amber_inpcrd` at this restart loads the relaxed coordinates.

The reference and control metal-site trials include the two explicit second-shell side chains, continuum water, both redox models and optional A2128 water. The reduced Zn-subsite test compares the same dry quantum geometry in vacuum and in protein/solvent charge fields taken from two separately built classical boxes. Both tests use chain A. A finite charge field, a single solvent snapshot and a fixed outer region introduce uncertainty.

All eight second-shell relaxations met the gradient criterion and retained the assigned hydrogen parents. The dry and water-containing reduced references passed all four geometry comparisons with the published QM/MM model. In both oxidized reference trials, Cu–Zn was about 0.232 Å longer than the published geometry and the longer Zn–Asp contact differed by 0.254–0.259 Å. Both exceed the 0.20 Å comparison band. With reduced Cu, the same water ended 5.824 Å from Cu in the reference and 2.485 Å away in the control. The published geometry comparison covers the reference. The control result measures sensitivity to its modeled second shell. [Eight geometry comparisons](metal-cluster/environment/summary.json)

At the fixed dry Zn-subsite geometry, PBE gave outward radial forces of +0.01479 and +0.01627 hartree/bohr on Asp127 OD1 and OD2 in vacuum. They increased to +0.01851 and +0.01951 in the reference field and +0.01848 and +0.01945 in the control field. Both finite charge fields preserve the outward direction. These single points leave the equilibrium Zn–Asp distances unresolved. [Reference field](metal-cluster/environment/embedded-reference.json) · [Control field](metal-cluster/environment/embedded-control.json)

For the reduced dry reference, the electrostatic potential uses the full 102-atom PBE/def2-SVP density. The fitted charges conserve the total cluster charge and allow the capped side chains to be mapped back to intact ff14SB peptide backbones. The rotated-grid test measures interpolation at one conformation. The mechanical fits use seven distance springs for either single Asp127 oxygen and eight for both oxygens. Each fit enforces nonnegative spring constants and accounts for nonbonded interactions. Their independent targets include the water-containing xTB geometry and dry PBE metal forces. The joint model needs to pass transfer tests before being incorporated in an MD topology.

The dry GFN2-xTB and PBE Zn force vectors differ by 0.02418 hartree/bohr on identical coordinates. By the triangle inequality, any single classical force vector differs from at least one of them by 0.01209 hartree/bohr or more. The corresponding discrepancy between the Cu targets is 0.00328 hartree/bohr. This limits a joint fit even before choosing springs. [Dry GFN2-xTB metal forces](metal-cluster/results/large-reduced-dry.json) · [Dry PBE gradient](metal-cluster/results/full-dft-reduced.json)

The restrained charges passed the electrostatic interpolation screen. The central fit gave a relative RMS error of 0.01276 at 2,711 training points and 0.01314 at 2,710 rotated points, compared with 0.14139 on the rotated grid using the starting charges. The maximum central charge-constraint residual was below 10⁻¹⁵ e. Halving and doubling the restraint weight moved the fitted Cu charge from +0.413 to +0.555 e and Zn from +0.982 to +1.239 e. These are effective force-field charges for this geometry. [PBE surface grids](metal-cluster/environment/reduced-esp.npz) · [Charge fits at three weights](metal-cluster/environment/reduced-charges.json)

All three mechanical candidates passed the 0.20 relative curvature limit and the hydrated GFN2 force check. All three failed the dry PBE force check. The table gives the larger of the two metal-vector errors in hartree/bohr. The limit was 0.005 for each metal.

| Asp127 spring attachment | Relative dry curvature error | Hydrated GFN2 error | Dry PBE error |
| --- | ---: | ---: | ---: |
| Both oxygens | 0.0652 | 0.00213 | 0.02418 |
| OD1 only | 0.0741 | 0.00213 | 0.02418 |
| OD2 only | 0.1050 | 0.00213 | 0.02448 |

At the exported chain A geometries, even the two-oxygen candidate exceeded the 0.005 force limit in the reference (0.00563), C195S (0.00565), R213G (0.00562) and N180A/R186A (0.00565). These vacuum cluster calculations use the side-chain hydrogens from each Amber package. All four share the deposited first-shell heavy coordinates. The test measures local transfer and cannot distinguish whole-protein responses to the substitutions. [Both-oxygen fit](metal-cluster/environment/reduced-springs-both.json) · [OD1 fit](metal-cluster/environment/reduced-springs-OD1.json) · [OD2 fit](metal-cluster/environment/reduced-springs-OD2.json) · [Per-construct forces and coordinates](metal-cluster/environment/exported-site-forces.json)

**Study decision.** Retain the solvated packages for static import checks. The three original distance-only fits failed the joint force screen. Adding angular terms and fitting new conformations subsequently repaired all four exported chain A GFN2 comparisons. Across all 16 sites the OD1 fit passes 15 and the other two pass 12 each. The reduced-site repair record gives the quantum-method and control checks used to decide whether a fitted surface can advance to a study topology. [Metal-model repair](METAL_REPAIR.md)

```sh
python "$phase/relax_site_environment.py" reduced reference --water
python "$phase/inspect_site_environment.py"
python "$phase/embedded_zinc_forces.py" "$phase/metal-cluster/environment/reference-field.npz"
python "$phase/check_metal_dft.py" "$phase/metal-cluster/results/reduced-dry-crystal.json" --prepare-seed "$logs/reduced-seed.chk"
python "$phase/site_electrostatic_potential.py" "$logs/reduced-esp.npz" --seed "$logs/reduced-seed.chk"
python "$phase/fit_site_charges.py" "$logs/reduced-esp.npz" "$amber14_xml/protein.ff14SB.xml" > "$logs/reduced-charges.json"
for oxygen in both OD1 OD2; do
    python "$phase/fit_metal_springs.py" "$logs/reduced-charges.json" "$amber14_xml" \
        --aspartate "$oxygen" > "$logs/reduced-springs-$oxygen.json"
done
python "$phase/check_exported_site_forces.py" "$packages" "$amber14_xml" --records "$logs"
```

Here `amber14_xml` is OpenMM's installed `app/data/amber14` directory. The cross-engine comparisons and quantum references have distinct roles. Agreement on a complete classical energy checks the Amber conversion. Agreement with a quantum reference tests the chemical model used by those engines. [Published SOD3 QM/MM reference](https://doi.org/10.1021/acs.jpcb.7b03589.s001)
