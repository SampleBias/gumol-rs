# Follow-up: explicit pairs, water constraints, and candidate scaffolds

Status: **diagnostics only; membrane and protein production gates remain open**.
These results supersede the earlier claim that the unmodified OpenMM GROMACS
reader independently represented every source nonbonded term.

## Missing explicit pair terms

The checksum-verified source topology has a `[ pairs_nb ]` section with 45,568
unique explicit charge and Lennard-Jones pairs. Local inspection of OpenMM
8.6.1 and ParmEd 4.3.1 found that their GROMACS readers do not process that
section. The earlier converted topology and OpenMM source representation set
all these pairs to zero. Consequently their close agreement tested a shared
omission, not preservation of the source force field.

The [GROMACS manual](https://manual.gromacs.org/2024.2/reference-manual/topologies/molecule-definition.html#intramolecular-pair-interactions)
describes `[ pairs_nb ]` as explicit plain-Coulomb and Lennard-Jones
interactions. On the original configuration, `source-pairs-nb.json` reports
an analytical minimum-image sum of approximately -67,274.82 kJ/mol and an
added force-component RMS of 65.55 kJ/mol/nm. All 45,568 pairs are in the
OpenMM exclusion list. This calculation is a diagnostic estimate, not a
GROMACS execution. A separate OpenMM `CustomBondForce` evaluation agreed with
the analytical sum to 6.3e-10 kJ/mol and 1.7e-14 kJ/mol/nm force-component
RMS; this checks the calculation, not the native GROMACS interpretation.

`convert_popc_pairs.py` reconstructs the explicit pairs in a separate Amber
topology. Every converted pair was checked against its source charge product,
sigma and epsilon; maximum absolute differences were 1.19e-9 e², 5.01e-7 nm,
and 1.27e-9 kJ/mol, respectively (`restored-conversion.json`). Tolerances were
set to 1e-6 e², 1e-6 nm, and 1e-5 kJ/mol to account for source rounding and
Amber representability. This conversion remains diagnostic until an actual
GROMACS rerun and subsequent membrane validation. The older
`convert_popc.py` now rejects inputs containing `[ pairs_nb ]` before creating
an output directory.

The independent GROMACS static reruns below have now been performed, but do
not validate the membrane ensemble. ParmEd embeds a timestamp in the Amber
header: a second conversion had different whole-file hashes, while all lines
after the version header matched and the pair-parameter checks repeated.

## Static force comparisons after restoring pairs

The source representation below is OpenMM's GROMACS reader with all 45,568
source pairs explicitly installed in its exception list; it is **not** a
GROMACS program result. The Amber representation uses the restored conversion.
Gumol uses PME with a 0.25 Å target mesh and Ewald accuracy 1e-9. OpenMM uses
PME tolerance 1e-7; both use a 10 Å cutoff and no dispersion correction during
unconstrained static force evaluation. The frames after the original are 0.2
and 0.4 ps from one short OpenMM run and are correlated, not independent
equilibrated samples (`restored-checkpoints.json`).

| Frame | OpenMM Amber minus corrected source energy, kJ/mol | OpenMM Amber vs corrected source force RMS, kJ/mol/nm | Gumol minus OpenMM Amber energy, kJ/mol | Gumol vs OpenMM Amber force RMS, kJ/mol/nm |
| --- | ---: | ---: | ---: | ---: |
| Original | -0.16342 | 0.000630 | +0.09111 | 0.003113 |
| 0.2 ps | -0.16334 | 0.000623 | +0.08796 | 0.003071 |
| 0.4 ps | -0.16319 | 0.000621 | +0.09247 | 0.003102 |

The RMS values are per force component. See `restored-frame-{0,100,200}.json`
for maximum atom differences and component energies. No prospective acceptance
thresholds were declared for these frame comparisons, and these data do not
establish sampling, pressure behavior, or convergence across independent
configurations. The similarly named `frame-100.json` and `frame-200.json` are
the earlier **incomplete-pair** calculations and are retained only as history.

## Independent GROMACS reruns

The original source topology was rerun with CPU-only GROMACS 2024.5 in double
precision. The final `gromacs-rerun.mdp` uses a 10 Å cutoff, no dispersion
correction or potential shifts, PME order 5, `ewald-rtol = 1e-14`, and a
0.025 nm target Fourier spacing. These are static reruns, not dynamics. The
two additional frames were exported from Amber restarts to nine-decimal GRO;
their largest round-trip coordinate discrepancy was 1.8e-15 nm
(`gro-frame-{100,200}.json`).

The source uses SETTLE water and contains no water harmonic bond/angle force
terms. For comparison only, the Amber water harmonic contribution was
evaluated separately and subtracted from OpenMM and Gumol energies and forces.
On the rounded original GRO frame it contributed 481.31 kJ/mol and 94.98
kJ/mol/nm force-component RMS; on the constrained follow-up frames its
energy was approximately 6.7e-8 kJ/mol. This subtraction is not a change to
any production force field.

| Frame | Gumol minus GROMACS energy after water-term subtraction, kJ/mol | Gumol vs GROMACS force-component RMS after subtraction, kJ/mol/nm | Maximum atom force difference, kJ/mol/nm |
| --- | ---: | ---: | ---: |
| Original | -0.23075 | 0.002433 | 0.03649 |
| 0.2 ps | -0.22567 | 0.002431 | 0.02773 |
| 0.4 ps | -0.22397 | 0.002433 | 0.03154 |

`gromacs-1e-14-frame-{0,100,200}.json` also records OpenMM comparisons and
GROMACS energy components. `gromacs-frame-{0,100,200}.json` preserves the
earlier 1e-12, 0.035 nm results. At the original coordinates, changing the
GROMACS settings from 1e-10 and 0.05 nm to 1e-12 and 0.035 nm changed its
energy by -0.6362 kJ/mol and forces by 0.00622 kJ/mol/nm RMS per component.
Tightening further to 1e-14 and 0.025 nm changed its energy by -0.11967 kJ/mol
and forces by 0.00214 kJ/mol/nm RMS per component. Thus the reference still
has numerical uncertainty, and these correlated frames do not establish
general accuracy or a prospective pass threshold.

## Water constraints

`topology-audit.json` compares the incomplete Amber conversion and original
GROMACS topology as represented by OpenMM. With `HBonds` and `rigidWater=True`,
OpenMM created 25,856 source constraints but only 20,736 from the converted
Amber file. The 5,120 missing pairs are the two hydrogens of each water.
Amber water bond and angle equilibrium values imply the original H–H targets
within 2.5e-10 nm. A separate Gumol diagnostic reports 5,120 three-atom
molecules and 25,856 frozen degrees of freedom with hydrogen-bond constraints.
This count is consistent with rigid water, but count agreement alone does not
validate all constraint targets or time integration.

`generate_popc_checkpoints.py` restores the missing H–H constraints from the
source topology into its OpenMM reference system after verifying common target
distances. It then creates the two short frames using the **restored-pair**
Amber topology. It does not claim OpenMM's default Amber conversion preserves
rigid water, and its output is not a production trajectory.

Gumol also completed a separate 10-step CPU smoke run with the restored-pair
topology, 2 fs steps, 303 K CSVR, hydrogen-bond constraints, a 0.25 Å target
mesh and Ewald accuracy 1e-9. For all 5,120 waters in the ten written XYZ
frames, the largest observed O–H and H–H distance errors were approximately
1.41e-4 Å and 1.28e-4 Å, respectively. XYZ coordinate precision limits these
measurements. The trajectory is retained in the local cache and is not
committed; the summary is `restored-water-trajectory-audit.json`. Twenty fs is
far too short to establish stable dynamics, sampling or membrane properties.

## SOD3 preparation

Two sequence-checked, truncated monomer scaffolds were built alongside the
reference: `sod3-C195S-scaffold.pdb` and
`sod3-N180A-R186A-control-scaffold.pdb` under `source/derived/`.
`sod3-scaffolds.json` records checksums and substitutions;
`sod3-scaffold-geometry.json` records Cu/Zn ligand and disulfide distances.
The measured reference atoms remain at the same coordinates because they were
copied from the starting structure; this does not demonstrate stability.
These scaffolds are unparameterized, contain no hydrogens or solvent, omit
the full assembly and tail, and must not be used as production systems.

The cited Mera-Adasme metal parameters were optimized for reduced SOD1, not
SOD3 ([original paper](https://pubs.acs.org/doi/abs/10.1021/jp5078906)). Their
transfer to SOD3, as well as the missing charges and impropers in the current
record, requires a defensible model and independent validation. The tail
variants cannot be represented by the existing truncated protein scaffolds.

## Remaining gates

Extend independent GROMACS energy/force comparisons to representative,
independently sampled configurations, investigate remaining numerical and
parameter-rounding differences, and define tolerances before a prospective
validation. Validate
water constraints and membrane observables over suitably equilibrated
trajectories, including area per lipid and thickness; repeat across independent
seeds. Prepare the complete protein constructs and validated force fields,
including the SOD3 metal site and CXCR4 membrane and missing regions. No
candidate ranking or protein production run has been performed.

## Reproduction

With the source files fetched using `fetch_inputs.py` and the recorded Python
environment activated, run from the repository root. `OUTPUT_DIR` must name a
new diagnostic directory; the converter refuses to overwrite existing output.

```bash
python research-results/20261030-sod3-cxcr4/convert_popc_pairs.py research-results/20261030-sod3-cxcr4/source/zenodo-popc.top research-results/20261030-sod3-cxcr4/source/zenodo-popc.gro OUTPUT_DIR
python research-results/20261030-sod3-cxcr4/audit_pairs_nb.py research-results/20261030-sod3-cxcr4/source/zenodo-popc.top OUTPUT_DIR/popc-pairs-normalized.prmtop OUTPUT_DIR/popc-pairs.inpcrd --verify-openmm
cargo build --release --features pme --example amber_snapshot
RAYON_NUM_THREADS=4 target/release/examples/amber_snapshot OUTPUT_DIR/popc-pairs-normalized.prmtop OUTPUT_DIR/popc-pairs.inpcrd pme 1e-9 0.25 > OUTPUT_DIR/gumol-0.txt
python research-results/20261030-sod3-cxcr4/compare_popc_conversion.py research-results/20261030-sod3-cxcr4/source/zenodo-popc.top research-results/20261030-sod3-cxcr4/source/zenodo-popc.gro OUTPUT_DIR/popc-pairs-normalized.prmtop OUTPUT_DIR/popc-pairs.inpcrd --gumol-snapshot OUTPUT_DIR/gumol-0.txt --restore-source-pairs-nb --compare-at-amber-coordinates --no-dispersion-correction --ewald-error-tolerance 1e-7
```

`generate_popc_checkpoints.py` takes the corrected Amber topology and restart,
the source GROMACS topology and coordinates, and a new output directory. Run
the same snapshot and comparison commands using its frame restarts for the two
additional static comparisons. These scripts do not perform production MD.

For a native GROMACS rerun, build a TPR with `gromacs-rerun.mdp` and the
original `zenodo-popc.top` and `.gro`; run `gmx_d mdrun -rerun` on the
configuration. Export all eight listed energy components with `gmx_d energy`
and full-precision system forces with `gmx_d traj -of -fp`. The
`compare_gromacs_rerun.py` script then computes and subtracts the water
harmonic contribution from the Amber snapshots before comparison. Use
`restart_to_gro.py` for the high-precision follow-up frames. The scripts' help
messages describe their arguments.
