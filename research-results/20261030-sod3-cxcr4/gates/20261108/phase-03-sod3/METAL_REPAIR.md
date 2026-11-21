# Reduced SOD3 metal-model repair

**Full study gate, 21 November 2026 — no-go.** The PBE-corrected OD1 angular model meets the 0.005 limit for both metals on both held-out hydrated PBE geometries. It fails the original GFN2 force and curvature checks. On the hydrated reference and control, the two quantum methods give Zn forces farther apart than twice the permitted error. A single force prediction cannot satisfy both. The four solvated packages retain their status as reduced-state import comparators. [Phase 3 decision](../../../../../docs/study-readiness/phase-03-sod3-models.md)

The three original models attached Zn to Asp127 OD1, OD2 or both oxygens. Each kept the same Cu–histidine terms, charges and Lennard-Jones parameters. Two separate problems appeared in their transfer checks. The distance terms missed forces as the ligands moved, and the quantum methods gave different Zn forces even with the atoms in the same positions. The reduced Cu(I)/Zn(II) first shell carries total charge +2 and was evaluated as a singlet in vacuum. All force errors below are Euclidean vector norms per metal in hartree/bohr, except where explicitly identified as component bounds. The acceptance limit is 0.005. [Original results](SOLVATED_PANEL.md) · [Repair protocol](metal-cluster/environment/REPAIR_PROTOCOL.md)

## What failed in the original fits

On the original dry PBE check, the three models missed Cu by 0.00515 and Zn by 0.02418–0.02448. On the four exported GFN2 sites, all three missed Cu by 0.00550–0.00565. The largest exported Zn error was 0.00563 for both oxygens, 0.01239 for OD1 alone and 0.01672 for OD2 alone. Changing the Asp attachment moves the Zn error while leaving the Cu terms identical. At the same dry coordinates the PBE-minus-GFN2 Zn force points almost directly away from the Asp127 carboxyl carbon. Its component along the axis from Zn toward that carbon is −0.02396 hartree/bohr, compared with 0.02418 for the full difference. Both Zn-to-oxygen projections are also negative. This local force difference identifies the direction in which the electronic descriptions disagree. [Original per-construct metal forces](metal-cluster/environment/exported-site-forces.json)

A separate calculation differentiated the scalar Coulomb, Lennard-Jones and spring energies in all six metal coordinates. Across the six original test geometries and all three fits, the largest difference from the archived force components was 2.70 × 10⁻¹¹ hartree/bohr. The force signs, length conversions and metal ordering reproduce the stored predictions. [Finite differences and optimization certificates](metal-cluster/environment/spring-feasibility.json)

With the nonbonded parameters fixed, the force is affine in two nonnegative coefficients for each distance term. Their sum gives the stiffness and their ratio sets the equilibrium distance within the original ±0.5 Å interval. We dropped the dry curvature requirement and allowed the fit to use all six original test geometries. A linear program bounded the largest Cartesian component error from below. A per-metal vector error is at least as large as any component. The dual weights in the record satisfy the inequalities for the recorded numerical design matrix, checked with rational arithmetic. [Audit implementation](audit_spring_feasibility.py)

| Asp127 donors | Lower bound on worst original force error | Original force limit |
| --- | ---: | ---: |
| Both oxygens | 0.010921 | 0.005 |
| OD1 | 0.011542 | 0.005 |
| OD2 | 0.010939 | 0.005 |

These bounds rule out fixing the original families by tuning spring constants, equilibrium distances or the force-versus-curvature weight alone. The hydrated and exported GFN2 sites and the dry PBE site all contribute to the joint feasibility question. Lower bounds on a subset of cases can be smaller.

## Repair of transfer to the exported sites

We calculated GFN2 forces on 36 new dry first-shell geometries. They sample ligand and metal displacements about four points between the relaxed and original source coordinates. Each force field was fitted twice, once with the original distances and once with additional metal–donor–neighbor angles. We reserved six other perturbations with a separate random seed. The four previously failed export geometries remained outside the fit. They share deposited heavy coordinates, so their four tests mainly probe changes in local hydrogens. [Sampled quantum forces](metal-cluster/environment/sampled-gfn2-forces.json) · [Fitted physical parameters](metal-cluster/environment/sampled-fits.json)

| Asp127 donors, with angles | Relative dry GFN2 curvature error | Hydrated GFN2 reference | Worst of four exports | Worst of six new dry perturbations | Dry PBE |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both oxygens | 0.0301 | 0.00119 | 0.00441 | 0.00335 | 0.02464 |
| OD1 | 0.0303 | 0.00152 | 0.00400 | 0.00375 | 0.02467 |
| OD2 | 0.0304 | 0.00107 | 0.00454 | 0.00345 | 0.02459 |

All three angular fits pass the original hydrated GFN2 reference, all four exported sites, all six fresh dry perturbations and the 0.20 relative curvature limit. Every distance-only refit to the same 36 configurations still exceeds the force limit on at least one export. OpenMM's Reference platform evaluated the serialized interaction parameters independently at 14 geometries per model. The largest difference from the fitting implementation was 1.47 × 10⁻¹¹ hartree/bohr across all six fitted forms. This comparison checks the local energy and force implementation. The dry PBE errors in the table still exceed the study limit. [OpenMM replay](metal-cluster/environment/sampled-openmm.json)


## Transfer across the tetramer

After this 15-of-16 result, a separate OD1 refit used perturbed geometries from all four subunits. See the [follow-up and independent quantum comparisons](METAL_FOLLOWUP.md) for that candidate.

Each of the four exported packages contains four distinct deposited metal-site geometries. We extracted the same seven capped side chains and their metals from every subunit, preserving the exported side-chain hydrogens. For chains B, C and D we placed the three synthetic methyl hydrogens using the local CA–CB–CG frame. The same procedure reproduced the original four chain A coordinates and GFN2 forces. No subunit was used to refit these angular models. [Per-construct, per-chain metal errors](metal-cluster/environment/tetramer-transfer.json)

| Asp127 donors, with angles | Sites passing out of 16 | Worst chain A | Worst chain B | Worst chain C | Worst chain D |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both oxygens | 12 | 0.00441 | 0.00392 | 0.00342 | 0.00608 |
| OD1 | 15 | 0.00400 | 0.00389 | 0.00342 | 0.00517 |
| OD2 | 12 | 0.00454 | 0.00418 | 0.00342 | 0.00633 |

All failures occur on Zn in chain D. The OD1 model passes 15 sites and misses R213G chain D at 0.005168, above the unchanged limit of 0.005. These are vacuum first-shell calculations. The R213G residue lies outside the extracted fragment, so the difference cannot establish a causal mutation effect. Chain D has a Zn–OD2 distance of 2.771 Å and a Zn–His113 ND1 distance of 1.977 Å. The corresponding ranges in the 36 dry training geometries were 2.021–2.605 Å and 2.029–2.194 Å. Chain A also exceeds the training range for Zn–OD2 and passes. These distances describe where the fit is extrapolating. They do not identify a single causal interaction.

## Response to a dry zinc displacement

The full-site PBE force placed Zn out of equilibrium at the dry GFN2-relaxed coordinates. We moved Zn 0.04 Å along its PBE force and held every other atom fixed. The PBE energy decreased by 0.00131901 hartree. Integrating the two endpoint forces with the trapezoid rule gave −0.00132715 hartree. The norm of the Zn force change divided by the displacement was 0.17893 hartree/bohr² in PBE and 0.08955 in GFN2 on exactly the same coordinate pair. The GFN2 infinitesimal Hessian predicts 0.09213 along this direction when measured by the same vector norm. This compares one direction of response. [Displaced quantum forces and coordinates](metal-cluster/environment/dry-zinc-displacement.json) · [Frozen refits, target vectors and energy check](metal-cluster/environment/pbe-refits.json)

| Asp127 donors, refitted distances | Dry PBE Zn training error | Displaced PBE Zn training error | Relative error against full dry GFN2 metal Hessian |
| --- | ---: | ---: | ---: |
| Both oxygens | 0.000326 | 0.000987 | 0.466 |
| OD1 | 0.000095 | 0.002721 | 0.411 |
| OD2 | 0.000948 | 0.003867 | 0.366 |

All three refits meet the 0.005 force limit at both training configurations for both metals. Each fails the 0.20 curvature limit. The donor-frame energy corrections reproduce both PBE calibration forces to numerical precision by construction. Their relative GFN2 curvature errors range from 0.483 to 0.551, including corrections applied to the frozen angular fits and to GFN2 itself. Fitting the force at one site therefore repairs a training error while leaving a measurable disagreement with the curvature reference.

## Held-out hydrated sites and full-gate decision

Both quantum methods evaluated exactly the same 105 atoms, Cartesian coordinates, net charge and singlet assignment within each comparison. The hydrated control uses the first shell extracted from the relaxed N180A/R186A second-shell model. The surrounding residues and protein field were excluded from both force evaluations. The table gives the separation between the two force vectors and the minimum possible worst error for any common prediction. These bounds follow from the triangle inequality and are independent of the force-field form.

| Geometry | Cu target separation | Zn target separation | Lower bound on worst Zn error | Allowed error per metal |
| --- | ---: | ---: | ---: | ---: |
| Hydrated reference | 0.003036 | 0.022607 | 0.011303 | 0.005 |
| Hydrated control | 0.005526 | 0.012086 | 0.006043 | 0.005 |

The Zn lower bound exceeds the original force limit in each geometry. These comparisons establish a conflict between the two specified force targets. They leave the physically appropriate description of the enzyme unresolved. [Hydrated reference forces](metal-cluster/environment/wet-reference.json) · [Hydrated control forces](metal-cluster/environment/wet-control.json)

The three frozen GFN2 angular models all pass the hydrated control against GFN2, with maximum errors of 0.00237, 0.00273 and 0.00258 for both oxygens, OD1 and OD2 respectively. Against PBE at the same control geometry they give 0.01258, 0.01181 and 0.01249. [Scores for all six GFN2 fits](metal-cluster/environment/sampled-transfer.json)

We applied the prespecified local PBE response correction to each angular model using only the two dry PBE observations. The table gives the larger of the Cu and Zn force errors on each withheld hydrated geometry. Every corrected model fails the 0.20 curvature requirement.

| Corrected angular model | Hydrated reference PBE | Hydrated control PBE | Relative GFN2 curvature error |
| --- | ---: | ---: | ---: |
| Both oxygens | 0.004809 | 0.005093 | 0.4903 |
| OD1 | 0.004417 | 0.004918 | 0.4907 |
| OD2 | 0.004710 | 0.005027 | 0.4906 |

The corrected OD1 model is the only one of the ten PBE-calibrated candidates that passes both hydrated PBE force comparisons. At the hydrated GFN2 reference its Zn error is 0.026475, and at the hydrated GFN2 control it is 0.008453. Its Zn errors at the four exported chain A geometries are 0.0163–0.0164. The complete record includes both metal vectors for each test, all three distance-only refits, the local response alternatives and the corrected electronic baseline. [Frozen PBE-candidate transfer results](metal-cluster/environment/pbe-transfer.json)

**Decision.** Retain the full study gate and all thresholds, as requested on 21 November. The reduced-state investigation produced useful method-specific fits and a quantitative rejection under the combined criteria. Promotion requires reconciling the Zn forces against independent evidence for the intended oxidation state, coordination and environment, and demonstrating transfer across the tetramer. The study inputs still depend on that chemistry decision. Requalify any subsequently selected parameters in each solvated topology. The present calculations cover nominally reduced sites and the four existing static comparator packages. The intended oxidized state, terminal/disulfide populations, sample-specific glycosylation and independent scientific validation remain open.

## Numerical checks

The memory-bounded PBE gradient evaluates derivatives of the selected nuclei’s quadrature weights with a central 0.0001 bohr step. The remaining gradient contributions use PySCF’s analytic derivatives. In a Cu/Zn test system, halving this step reduced the largest relative weight-derivative difference from 8.65 × 10⁻⁹ to 2.16 × 10⁻⁹ against the analytic weights. On the full 102-atom dry SOD3 calibration, the metal forces agreed with the archived all-analytic PBE calculation to 0.000000871 hartree/bohr for Cu and 0.000001731 for Zn. Both pass the prospective 0.00001 numerical replay limit. These discrepancies are much smaller than the excess over the joint force tolerance on the hydrated sites. All 60 Phase 3 regression tests passed. [Grid-weight comparison](metal-cluster/environment/grid-check.json) · [Full-size dry replay](metal-cluster/environment/dry-reference.json) · [Original analytic PBE gradient](metal-cluster/results/full-dft-reduced.json)

## Reproduction

Run from the repository root. Use a fresh scratch directory and set `amber14_xml` to OpenMM's `app/data/amber14` directory. The force fits used Python 3.12.14, PySCF 2.15.1, tblite 0.8.0, SciPy 1.18.1 and NumPy 2.5.5. The OpenMM check can run in a separate Python environment with the same Amber XML files. The quantum records contain the coordinates, geometry input hashes, metal ordering, electronic state, converged energy and both force vectors. Running the displaced and hydrated probes and the dry-grid calibration requires a converged dry full-basis checkpoint. The two seed commands below can regenerate it from the pinned source.

```sh
phase=research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3
scratch=$(mktemp -d)
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
python "$phase/audit_spring_feasibility.py" "$amber14_xml" > "$scratch/feasibility.json"
python "$phase/sample_metal_forces.py" > "$scratch/samples.json"
python "$phase/fit_sampled_site.py" fit "$amber14_xml" "$scratch/samples.json" > "$scratch/sampled-fits.json"
python "$phase/verify_sampled_openmm.py" "$amber14_xml" "$scratch/sampled-fits.json" > "$scratch/openmm.json"
python "$phase/check_metal_dft.py" "$phase/metal-cluster/results/reduced-dry-crystal.json" --prepare-seed "$scratch/initial.chk"
python "$phase/site_electrostatic_potential.py" "$scratch/esp.npz" --seed "$scratch/initial.chk" --checkpoint "$scratch/dry.chk"
python "$phase/check_metal_grid.py" > "$scratch/grid-check.json"
python "$phase/probe_pbe_transfer.py" dry-reference "$scratch/dry.chk" --restart "$scratch/dry.chk" > "$scratch/dry-reference.json"
for probe in dry-zinc-displacement wet-reference wet-control; do
    python "$phase/probe_pbe_transfer.py" "$probe" "$scratch/dry.chk" > "$scratch/$probe.json"
done
python "$phase/refit_metal_springs.py" fit "$amber14_xml" "$scratch/dry-zinc-displacement.json" --sampled "$scratch/sampled-fits.json" > "$scratch/pbe-refits.json"
python "$phase/refit_metal_springs.py" score "$amber14_xml" "$scratch/pbe-refits.json" "$scratch" > "$scratch/pbe-transfer.json"
python "$phase/fit_sampled_site.py" score "$amber14_xml" "$scratch/samples.json" "$scratch/sampled-fits.json" --probes "$scratch" > "$scratch/sampled-transfer.json"
python -B -m unittest discover -s "$phase"
```

The fit and score commands can also use the recorded probes, samples and frozen parameters under `metal-cluster/environment/` to replay the force comparisons without rerunning electronic structure.

For the additional 16-site test using the published angular coefficients, run `python "$phase/check_tetramer_metals.py" dev_archive/generated/phase-03-sod3/20261120-reduced "$amber14_xml"`. The independent Amber sequence and selection readback takes the same package root and is implemented in `audit_amber_endpoints.py`.
