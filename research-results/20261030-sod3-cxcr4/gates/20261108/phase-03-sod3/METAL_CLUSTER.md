# SOD3 metal-site calculations

## Scope and inputs

The calculation tests whether both Asp127 oxygens can coordinate Zn when the first-shell ligands are allowed to move. The two starting orientations use the deposited carboxylate and a rigid rotation around CB–CG that puts both oxygens 2.421 Å from Zn. The rotation preserves every internal distance in the carboxylate. Both starts use the same Hamiltonian and free coordinates. No Cu–ligand or Zn–ligand distance restraint is applied.

The [102-atom reduced small model](metal-cluster/reduced-small.pdb) is the exact chain A output of the earlier AmberTools MCPB step-1 probe. The model includes six histidines and Asp127. Each ligand retains its side chain and a methyl cap in place of the backbone at Cα. The earlier record supplies the original atom IDs and SHA-256. For the oxidized hypothesis the builder removes His113 HE2 and selects the deposited Cu-B coordinates. The reduced hypothesis retains HE2 and uses Cu-A. Both clusters have formal charge +2. The dry models have 407 electrons in the doublet and 408 in the singlet. Including a neutral water adds ten electrons. Total spin and the His113 proton are model choices. A copper alternate alone cannot establish its oxidation state. [MCPB build record](../../20261105/sod3-metal/reduced-mcpb-step1.json) · [Ligand-state design](../../20261105/sod3-metal/CLUSTER_DESIGN.md)

The water-present alternatives start from the deposited A2128 oxygen and the previously screened hydrogen orientations. The water can translate, rotate, bind to a metal or leave the first shell. In every relaxation the 14 cap and Cβ carbons retain their starting coordinates. All other atoms, including the metals, are free. These isolated, gas-phase clusters omit the bulk protein field, explicit bulk solvent and conformational sampling. [Water inputs](metal-cluster/water-starts.json) · [Source orientations](../../20261105/sod3-metal/water-orientation-record.json)

## Electronic and numerical methods

The development calculation uses GFN2-xTB in tblite 0.8.0 with spin polarization enabled in both states. It uses an SCC accuracy setting of 0.01, a 500-iteration electronic limit and an L-BFGS-B geometry optimization. The stored free Cartesian gradient maximum must be at most 0.0002 hartree/bohr. The two redox states have different compositions. Compare energies across starts only within a given redox and hydration state. [GFN2-xTB method](https://doi.org/10.1021/acs.jctc.8b01176) · [tblite calculator](https://tblite.readthedocs.io/en/latest/api/python.html)

Central differences of electronic gradients at ±0.002 and ±0.004 bohr give the six-by-six Cartesian Hessian block for Cu and Zn, with all ligand positions held fixed during the displacement. For crystal-start structures, the calculation also obtains three-by-three ligand-row/metal-column blocks. It projects each block along the metal–donor axis with a minus sign and checks the result by displacing the ligand instead. Four single-point energies at joint Zn and OD2 displacements of ±0.008 bohr give a separate check on that mixed derivative. All curvatures are in hartree/bohr². These local responses include coupled interactions. Assigning independent MD bond and angle terms requires a force-field derivation, consistent nonbonded terms and validation. Positive eigenvalues of the six-coordinate block test only metal displacement with fixed surroundings.

The control calculation adds explicit, fixed methyl-capped fragments of residues 180 and 186 to the same crystal-start relaxed geometry. The reference contains neutral Asn and protonated Arg. The control contains two neutral alanines, giving cluster charges of +3 and +2 respectively. RDKit 2025.09.6 placed fragment hydrogens and relaxed them using MMFF94s with all heavy atoms fixed. Force differences compare the two electronic calculations at the same first-shell coordinates. C195S and R213G share the reference atoms in this truncated region. Effects mediated through the rest of those proteins remain open. [Second-shell atom maps and source hashes](metal-cluster/second-shell.json)

The reference check uses the published optimized SOD3 QM/MM tables. The 209–215 region contains a five-membered imidazole ring. Its two nitrogens are rows 210 and 213 in both tables. Removing the H inserted at S2 row 214 restores the S1 element order for every subsequent atom. This supports the His113 assignment from the reported bridge and protonation. Cu–N213 is 1.980 Å in the oxidized reference and 3.263 Å in the reduced reference. Both tables contain eight geometrically identified waters. Their nearest Cu–water distances are 4.836 and 3.457 Å respectively. Water identities across these models and 2JLP are unassigned. [Distances and row identities](metal-cluster/qmmm-bridge-water.json) · [Lintuluoto et al., supporting information](https://doi.org/10.1021/acs.jpcb.7b03589.s001)

## Results

The two starting carboxylate orientations reached similar geometries in every matched comparison. The largest difference in a measured site distance was 0.019 Å. Each run met the free-gradient criterion and retained the initial nearest C, N or O parent of every hydrogen within 1.3 Å. Distances below are in Å for the deposited carboxylate start. The published table gives element identities and coordinates, so the two published Zn–oxygen lengths are sorted without assigning OD1 or OD2. [Eight relaxed coordinate sets and derivative calculations](metal-cluster/results/) · [Numerical comparisons](metal-cluster/summary.json)

| Model | Cu–Zn | Cu–His113 NE2 | Zn–Asp127 OD1 / OD2 | Cu–water O |
| --- | ---: | ---: | --- | ---: |
| Oxidized, dry | 6.113 | 2.041 | 1.999 / 2.189 | — |
| Oxidized, water present | 6.098 | 2.037 | 1.998 / 2.170 | 2.319 |
| Published oxidized QM/MM | 5.837 | 1.980 | 2.150 / 2.158 | 4.836 |
| Reduced, dry | 6.869 | 3.207 | 1.999 / 2.121 | — |
| Reduced, water present | 6.728 | 3.318 | 1.998 / 2.143 | 3.595 |
| Published reduced QM/MM | 6.854 | 3.263 | 2.090 / 2.205 | 3.457 |

Both Asp oxygens enter the 2.6 Å zinc shell, including OD2, which starts at 2.745 Å. This supports keeping a two-oxygen model in the comparison. The wet oxidized small cluster pulls its water 2.52 Å closer to Cu than the nearest water in the published structure. The reduced models reproduce the longer Cu–His113 separation. The reference uses a different environment and eight explicit waters. A match in one distance cannot determine water occupancy or identify a fixed metal bond.

### Force and electronic-state comparisons

For the two dry, crystal-start structures, central differences at ±0.002 bohr cover every Cartesian coordinate of every mobile atom. All 261 oxidized and 264 reduced eigenvalues of the symmetrized GFN2-xTB Hessians are positive. The smallest curvatures are 0.00005854 and 0.00002009 hartree/bohr², respectively. Separate gradient displacements at ±0.008 bohr along each state's three softest eigenvectors reproduce their curvatures within 0.00000013 hartree/bohr². This supports a local minimum on each fixed-anchor surface at the stated optimizer tolerance. [Oxidized matrix record](metal-cluster/results/hessian-oxidized-dry.json) · [Reduced matrix record](metal-cluster/results/hessian-reduced-dry.json) · [Oxidized displacements](metal-cluster/results/modes-oxidized.json) · [Reduced displacements](metal-cluster/results/modes-reduced.json)

Mass weighting gives constrained wavenumbers of 19.5–3457.0 cm⁻¹ for the oxidized cluster and 11.5–3458.2 cm⁻¹ for the reduced cluster. The 14 fixed carbons define the reference frame, so all mobile-coordinate modes are retained. These spectra describe the dry truncated models. [Abridged atomic weights](https://ciaaw.org/abridged-atomic-weights.htm) · [CODATA constants](https://physics.nist.gov/cuu/Constants/)

The projected Zn–OD2 mixed response is 0.00361–0.01376 hartree/bohr² across the four crystal-start cases. Zn–OD1 is 0.02439–0.02636. Reciprocal gradient displacements agree within 0.000001 hartree/bohr², and the four-energy check agrees within 0.000006. The considerable variation in the second oxygen response makes a single transferable spring constant premature.

The [199-atom reduced MCPB large template](metal-cluster/reduced-large.pdb) provides a separate test of the cap and backbone treatment. The builder preserves the backbone, amide caps and intervening glycine representations from this probe, transfers the relaxed side chains and metal coordinates, and omits 21 artificial small-model methyl hydrogens from the map. It checks original coordinates and elements by residue and atom name before transfer. Oxidized large models remove His113 HE2, and hydrated variants add the same neutral water. The dry models contain 857 and 858 electrons. The reported net atomic populations sum to +2 and serve only as electronic diagnostics. No electrostatic potential was fitted. The OD2 force changes by 0.00865–0.00890 hartree/bohr when the larger environment replaces the small caps at fixed first-shell coordinates. In the oxidized state the Mulliken spin on Cu changes from 0.490 to 0.393 (dry) and from 0.518 to 0.424 (hydrated). The doublet spin is distributed over copper and ligands.

In the dry N180A/R186A fragment comparison, changing the second shell changes the force on Cu by 0.00476 and 0.00385 hartree/bohr for the oxidized and reduced models respectively. The corresponding Zn changes are 0.00137 and 0.00506. These calculations give a specific reason to examine the control separately. In the hydrated fixed-coordinate models, adding the fragments creates short contacts, down to 1.46 Å between the reduced water oxygen and an Asn180 carbon-bound hydrogen. Initial hydrated control forces therefore include strain from insertion.

To test the insertion strain, each hydrated reference and control was recalculated with all nine water coordinates free and every other atom fixed. For the oxidized model, the initial Cu–O distance of 2.319 Å relaxed to 2.552 Å with the reference fragments and 2.309 Å with the control. In the reduced state the same starting oxygen (Cu–O 3.595 Å) finished 5.730 Å from Cu with the reference fragments and 2.856 Å with the control. The two O–H lengths stayed between 0.95 and 0.97 Å in all four results. These are separate local relaxations in finite clusters. They show that the surrounding residues affect water placement and preclude reading the fixed-insertion force difference as an equilibrium control effect. [Oxidized water relaxations](metal-cluster/results/control-water-oxidized.json) · [Reduced water relaxations](metal-cluster/results/control-water-reduced.json)

The second electronic method uses the complete three zinc-coordinating imidazole rings, acetate and Zn on the two dry crystal-start geometries. At each ring the broken CG–CB bond is capped with H at 1.08 Å along that bond. Acetate receives a 1.09 Å cap at CB. Both subsites are closed shell with 168 electrons. Removing copper and its other three ligands leaves the imidazolate model neutral and the protonated model +1. The two methods evaluate **identical coordinates within each subsite**. PBE/def2-SVP uses all-electron restricted Kohn–Sham DFT, the def2-universal-jfit auxiliary basis, quadrature level 2 and analytic gradients with grid and auxiliary-basis response. PySCF 2.15.1 converged both single points. [PySCF DFT](https://pyscf.org/user/dft.html) · [Density fitting](https://pyscf.org/user/df.html)

| Dry zinc subsite | PBE force on OD1 / OD2 | GFN2-xTB force on OD1 / OD2 |
| --- | --- | --- |
| From oxidized geometry | +0.01783 / +0.01907 | +0.00774 / +0.00524 |
| From reduced geometry | +0.01479 / +0.01627 | +0.00021 / −0.00038 |

Forces are in hartree/bohr. Positive points away from Zn along the Zn–oxygen axis. PBE favors outward motion of both oxygens at these coordinates. The test does not locate a DFT equilibrium or determine whether chelation persists in the protein. [Oxidized-parent zinc subsite](metal-cluster/results/zinc-dft-oxidized.json) · [Reduced-parent zinc subsite](metal-cluster/results/zinc-dft-reduced.json)

Restoring Cu and the complete modeled first shell gives a separate same-geometry comparison for the 102-atom dry reduced cluster. PBE yields outward forces of +0.01431 and +0.01566 hartree/bohr on OD1 and OD2. GFN2-xTB gives +0.00011 and −0.00002 on those same atoms. Restoring the other ligands therefore preserves the direction and approximate magnitude of the reduced zinc-subsite PBE result. The largest free Cartesian PBE gradient is 0.03616 hartree/bohr. The net force over all 102 atoms is 1.1 × 10⁻¹¹ hartree/bohr. A fixed-geometry force comparison cannot establish an equilibrium bond length. Whole-first-shell DFT coverage here is limited to the dry reduced state. [Full PBE gradient](metal-cluster/results/full-dft-reduced.json) · [Matched GFN2-xTB forces](metal-cluster/results/large-reduced-dry.json)

The default orbital guess oscillated in the full calculation. A bounded STO-3G Newton calculation supplied orbitals for projection into the 985-function def2-SVP basis. The full-basis guess used a 0.5-hartree level shift for nine cycles. The final calculation restarted at 0.12 hartree for three cycles and then removed the shift. The restricted singlet converged in 11 cycles, with 204 electrons of each spin and energy −5511.519138886 hartree.

## Open parameter decisions

The Cu–water discrepancy in the oxidized cluster and the reduced reference/control water placements make the protein and solvent environment consequential for this fit. Compare the two redox hypotheses and their control environments with an embedded first-shell model before assigning Cu–water or Zn–Asp bonded terms. The larger capped model supplies population diagnostics. State-specific electrostatic potential data, a documented charge fit and tests of the resulting force field in each assembled construct are still required.

## Reproduction

From this directory, use Python 3.12 with NumPy 2.5.5, SciPy 1.18.1, tblite 0.8.0 and PySCF 2.15.1. The study calculations used one BLAS/OpenMP thread per tblite process. The coordinate-only tests also run with system Python and NumPy. Use a new scratch directory for generated results. The loop uses Bash.

```sh
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for state in oxidized reduced; do
    for treatment in dry wet; do
        water=()
        if [[ $treatment == wet ]]; then water=(--water); fi
        for start in crystal balanced; do
            python -B relax_metal_cluster.py "$state" "${water[@]}" --start "$start" > "$out/$state-$treatment-$start.json"
        done
        geometry="$out/$state-$treatment-crystal.json"
        python -B probe_metal_ligands.py "$geometry" > "$out/ligands-$state-$treatment.json"
        python -B check_control_environment.py "$geometry" > "$out/control-$state-$treatment.json"
        python -B check_large_cluster.py "$geometry" > "$out/large-$state-$treatment.json"
        if [[ $treatment == wet ]]; then
            python -B check_control_environment.py "$geometry" --relax-water > "$out/control-water-$state.json"
        else
            python -B check_zinc_dft.py "$geometry" > "$out/zinc-dft-$state.json"
            python -B free_cluster_hessian.py "$geometry" "$out/hessian-$state-dry.npz" > "$out/hessian-$state-dry.json"
            python -B free_cluster_hessian.py --check-modes "$geometry" "$out/hessian-$state-dry.npz" > "$out/modes-$state.json"
        fi
    done
done
python -B check_metal_dft.py "$out/reduced-dry-crystal.json" --prepare-seed "$out/seed.chk"
python -B check_metal_dft.py "$out/reduced-dry-crystal.json" --seed "$out/seed.chk" > "$out/full-dft-reduced.json"
python -B inspect_cluster_results.py "$out" > "$out/summary.json"
python -B -m unittest discover -v
```

Rebuild the stand-alone second-shell inputs with `python -B build_second_shell.py` in the RDKit environment. Regenerate the published bridge and water measurements using `python -B inspect_qmmm_bridge.py /path/to/jp7b03589_si_001.pdf`. The PDF hash is verified before extraction. Numerical coordinates, derivatives and digests of freshly computed JSON can vary across solver and BLAS builds. Compare the measurements at their reported precision.
