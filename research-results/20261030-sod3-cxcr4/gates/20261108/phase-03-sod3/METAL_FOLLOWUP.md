# Zinc-force follow-up after the Phase 3 development closeout

**The reduced OD1 refit repairs the chain D GFN2 failure. The joint scientific gate is still no-go.** On 21 November the refit passed both metals at all 16 exported sites and 12 new perturbations. The hydrated zinc references still disagree beyond tolerance with protein and solvent charges included. An independent MP2 calculation at two basis sizes favors PBE along the disputed zinc-force direction in the smaller dry site. The frozen solvated packages use the reduced nonbonded comparator. [Prospective protocol](metal-cluster/environment/FIELD_TEST_PROTOCOL.md) · [Original scientific decision](METAL_REPAIR.md)

## Transfer across the four tetramers

We kept the OD1 model's energy function, charges, Lennard-Jones terms, fitting weights, bounds and dry GFN2 curvature target. We added eight dry perturbations around each subunit of the reference package to the 36 original configurations. Each perturbation translates each metal or ligand separately. The fit uses 68 configurations. All 16 unperturbed exports were excluded. Those exports had been examined previously. The 12 new perturbations around the four R213G subunits use a separate random seed and were evaluated after freezing the coefficients. [Frozen parameters, training forces and coordinate hashes](metal-cluster/environment/tetramer-fit.json)

Each dry site contains only the capped coordinating residues and the two metals. The R213G substitution lies outside that fragment, so these results establish local force transfer on the extracted coordinates. A causal mutation effect requires the surrounding protein.

| Check | Result with the refitted OD1 model |
| --- | --- |
| Unperturbed exports against GFN2 | Both metals pass at all 16 sites. The largest error is 0.003449 for R213G chain D zinc, previously 0.005168. |
| Fresh R213G perturbations against GFN2 | Both metals pass all 12. The largest error is 0.003978. |
| Previous six withheld dry perturbations and two hydrated GFN2 sites | Both metals pass all eight. |
| Relative dry GFN2 curvature error | 0.03394 against the 0.20 limit. |
| Training residuals | Zinc exceeds 0.005 on three of the 68 fitted configurations. The largest training error is 0.008599. |
| Held-out hydrated PBE geometries | Zn errors are 0.024169 on the reference and 0.011792 on the control. Control Cu also exceeds the limit at 0.006503. |

OpenMM evaluated the serialized local potential at 30 geometries, including each of the 16 unperturbed sites. Its largest metal-force difference from the fitting implementation was 1.47 × 10⁻¹¹ hartree/bohr. The frozen candidate repairs the observed GFN2 chain D failure. Its remaining training residuals and PBE failures limit its use as a reduced-state comparator. [All force comparisons](metal-cluster/environment/tetramer-score.json) · [Independent engine replay](metal-cluster/environment/tetramer-openmm.json)

## Effect of surrounding protein and solvent charges

The hydrated reference and control each contain 105 quantum atoms including Cu, Zn and one water. Each calculation retains its archived coordinates and nominal reduced singlet. We applied the 400 external charges from the reference Amber box and the 415 from the control box to their respective sites. The nearest external atom is 2.51 Å from the quantum region in the reference and 2.31 Å in the control. These finite fields come from the initial packaged coordinates. They describe one environment per construct. [Field selection and package provenance](SOLVATED_PANEL.md)

PySCF used point charges. Standalone xTB used the same positions and charges with external hardness 99 in its damped electrostatic model. The two programs differ in their electronic treatment of that field. In vacuum the standalone xTB force on either metal agreed with the archived tblite force within 0.00000050 hartree/bohr. We also displaced zinc along its embedded force and differentiated the total energy. The discrepancy was below 0.000000036 hartree/bohr for xTB in both full sites and for PBE in a separate small zinc–water check. [Energy-derivative checks](metal-cluster/environment/field-gradient-check.json) · [xTB embedding](https://xtb-docs.readthedocs.io/en/latest/pcem.html)

| Hydrated site | Zn separation in vacuum | Zn separation in the field | Minimum worst Zn error in the field | Force limit |
| --- | ---: | ---: | ---: | ---: |
| Reference | 0.022607 | 0.022359 | 0.011180 | 0.005 |
| N180A/R186A control | 0.012086 | 0.011478 | 0.005739 | 0.005 |

Values are vector norms in hartree/bohr. Embedding changed the zinc forces by 0.00838 and 0.00824 in the reference for PBE and GFN2 respectively. The control changes were 0.00860 and 0.00849. These external charges affect zinc substantially, yet the two methods' predictions remain too far apart to satisfy the joint test in either geometry. The corresponding embedded Cu lower bounds are 0.001773 and 0.003149. [Embedded reference](metal-cluster/environment/field-reference.json) · [Embedded control](metal-cluster/environment/field-control.json)

We scored three frozen models on these new metal forces. Each classical model receives the Coulomb force from the field on its original fitted Cu and Zn charges. The electronic model uses its embedded GFN2 force plus its original local energy correction. The table gives each metal's error against embedded PBE.

| Model | Reference Cu | Reference Zn | Control Cu | Control Zn |
| --- | ---: | ---: | ---: | ---: |
| OD1 tetramer refit | 0.003558 | 0.024444 | 0.006930 | 0.011807 |
| PBE-corrected OD1 angular model | 0.001833 | 0.004946 | 0.005617 | 0.003403 |
| GFN2 with dry PBE correction | 0.001246 | 0.004932 | 0.003709 | 0.005136 |

The PBE-corrected OD1 model passes zinc on both embedded PBE sites and misses copper in the control. The tetramer refit passes both metals on both embedded GFN2 sites, with a maximum error of 0.004183. No candidate passes both electronic descriptions. [Frozen predictions and per-method scores](metal-cluster/environment/field-model-scores.json)

## Independent check on the zinc-force direction

We took the previously recorded 35-atom, closed-shell Zn(II) subsite and displaced only zinc along the direction of maximum disagreement between PBE and GFN2. A positive force points along PBE minus GFN2. The calculation retains the three coordinating imidazole rings and acetate. Copper, explicit water, protein and solvent are outside this calculation. We used energy differences from density-fitted MP2, a wavefunction method, with 24 frozen core orbitals. The force along this direction is +0.016186 hartree/bohr with def2-SVP and +0.016782 with the larger def2-TZVP basis. Halving the displacement from 0.004 to 0.002 bohr changed each estimate by less than 0.000009. [Small-basis energies](metal-cluster/environment/mp2-svp.json) · [Larger-basis energies](metal-cluster/environment/mp2-tzvp.json)

On these same atoms the archived PBE/def2-SVP projection is +0.019391 and GFN2 is −0.001575. Both MP2 estimates lie within 0.00321 of the archived PBE projection and at least 0.01776 from GFN2. The third method favors the PBE direction and magnitude for this component. A directional force can disqualify an inaccurate vector, but agreement on one component leaves its two orthogonal components untested. These data do not determine the force on zinc in the full hydrated enzyme. [Original geometry and both force vectors](metal-cluster/results/zinc-dft-reduced.json)

At def2-TZVP, differentiating the PBE energies gives +0.019860 hartree/bohr. Halving the displacement changes that value by 0.00000044. PBE and MP2 differ by 0.003078 on this component at the same larger basis. Increasing the basis changes the PBE projection by 0.000469 and the MP2 projection by 0.000596, both small beside the original 0.020965 PBE–GFN2 difference. [Larger-basis PBE energies](metal-cluster/environment/pbe-tzvp.json)

## Decision for subsequent study use

Phase 3 development is closed. The reduced tetramer refit is available for GFN2-based comparisons, and the PBE-corrected OD1 model has passed both embedded PBE zinc checks. The full study gate is still no-go. The matched-field calculations rule out omission of these particular external charges as the explanation for the joint failure. They say little about other solvent configurations, polarization of the surrounding protein, or the intended oxidized state.

The next study-level decision is whether PBE provides a suitable force reference for the hydrated Cu/Zn site in the intended redox and coordination state. An independent benchmark on that full site should include copper in the control, which failed even for the PBE-corrected model. Record the evidence and review before changing reference criteria or selecting a production topology. Phase 4 CXCR4 development has its own prerequisites. [Study decision](../../../../../docs/STUDY_DECISION_RECORD.md) · [Phase 3 status](../../../../../docs/study-readiness/phase-03-sod3-models.md)

## Reproduction

All 64 Phase 3 regression tests passed after the new force and energy records were archived. Replaying the earlier six fits and the original 16-site comparison also reproduced their coefficients and per-metal errors without numerical differences.

Run from the repository root. Use a fresh scratch directory. Set `qmpython` to the quantum Python interpreter, `ommpython` to the OpenMM interpreter, `amber14_xml` to its Amber14 data directory, and `xtb` to the standalone xTB 6.7.1 executable. Use the matching converged vacuum PBE checkpoints from the earlier hydrated probes as the initial densities. The quantum records and the force-field comparators can be rescored separately. [Earlier calculation and checkpoint instructions](METAL_REPAIR.md)

If a hydrated vacuum checkpoint needs rebuilding, run `"$qmpython" -B "$phase/probe_pbe_transfer.py" "wet-$group" "$dry_seed" --checkpoint "$vacuum_checkpoints/wet-$group.chk"` for the corresponding group. The embedded calculation checks its geometry, basis, electron count and energy against the archived vacuum result before using it. [xTB external-charge convention](https://xtb-docs.readthedocs.io/en/latest/pcem.html) · [PySCF electrostatic embedding](https://pyscf.org/user/qmmm.html) · [PySCF MP2 implementation](https://pyscf.org/user/mp.html)

```sh
phase=research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3
packages=dev_archive/generated/phase-03-sod3/20261120-reduced
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$qmpython" -B "$phase/refit_tetramer_sites.py" fit "$packages" "$amber14_xml" > "$scratch/tetramer-fit.json"
"$qmpython" -B "$phase/refit_tetramer_sites.py" score "$packages" "$amber14_xml" "$scratch/tetramer-fit.json" > "$scratch/tetramer-score.json"
"$ommpython" -B "$phase/verify_sampled_openmm.py" "$amber14_xml" "$scratch/tetramer-fit.json" --packages "$packages" > "$scratch/tetramer-openmm.json"
for group in reference control; do
    "$qmpython" -B "$phase/compare_hydrated_field.py" "wet-$group" "$vacuum_checkpoints/wet-$group.chk" "$xtb" "$scratch/field-$group.json"
done
"$qmpython" -B "$phase/score_hydrated_field.py" "$amber14_xml" "$scratch" > "$scratch/field-model-scores.json"
"$qmpython" -B "$phase/check_field_gradient.py" "$xtb" > "$scratch/field-gradient-check.json"
"$qmpython" -B "$phase/probe_zinc_direction.py" MP2 def2-svp > "$scratch/mp2-svp.json"
"$qmpython" -B "$phase/probe_zinc_direction.py" MP2 def2-tzvp > "$scratch/mp2-tzvp.json"
"$qmpython" -B "$phase/probe_zinc_direction.py" PBE def2-tzvp > "$scratch/pbe-tzvp.json"
"$qmpython" -B -m unittest discover -s "$phase"
```
