# Structural responses of SOD3 C195S and CXCR4 E343K to thermal perturbation in Gumol

## Abstract

Extracellular superoxide dismutase (SOD3) and the chemokine receptor CXCR4 are of interest in research on mesenchymal stromal cells (MSCs). We propose a comparative molecular dynamics study of two structural questions. Does SOD3 C195S change the response of the tetramer core to heat relative to reference SOD3? Does CXCR4 E343K change the response of the transmembrane core relative to reference CXCR4? For each construct we plan five independently seeded 20 ns production trajectories at 310.15 K and five at 330 K. The primary endpoint is the per-replica mean aligned core-backbone root-mean-square deviation (RMSD). For each protein we will estimate the difference between the candidate and reference temperature responses, with a confidence interval and an adjustment for the two primary comparisons. Secondary measurements will describe local flexibility, compactness, exposure, hydrogen bonds and selected interatomic distances. The study is at the model-qualification stage. The comparisons will address structural changes over the sampled timescale. Their relevance to enzyme activity, receptor function or MSC radiation protection will require experimental investigation.

## 2.1 Study design

We will compare a sequence-defined reference with one prespecified variant in each family. C195S uses mature SOD3 numbering. E343K is a full-length receptor-tail substitution. Both variants preserve the length of their respective reference sequences. The SOD3 system is a solvated tetramer with copper and zinc sites. The CXCR4 system contains the receptor, CXCL12 and the Gi complex in a hydrated POPC membrane. The two models have distinct structures and biological functions. Each comparison uses the reference from its own family.

The design has eight construct–temperature groups. The baseline is 310.15 K and the perturbation is 330 K. For each group we plan two separately seeded 1 ns feasibility pilots and, after model and pilot qualification, five separately seeded 20 ns production replicas. Equilibration and pilot data will be reported separately. The primary analysis uses post-equilibration production alone.

## 2.2 Protein selection and structural inputs

The SOD3 preparations use the experimental 2JLP core and a common sequence background across four matched subunits. C195S already has a prepared study model. The CXCR4 preparations use the 8K3Z receptor–partner complex. E343K changes a single tail residue while retaining the receptor length used for the reference. We will record deposited and modeled regions, author-to-topology residue mappings, alternative starting conformations and the exact Amber topology and coordinates for each released start.

## 2.3 Structure preparation

The two CXCR4 starting preparations (41001 and 41002) each contained 213 POPC lipids per leaflet and 173 sodium ions. The reference system contained 63,648 water molecules and 174 chloride ions (266,965 atoms). E343K contained 63,646 water molecules and 176 chloride ions (266,968 atoms). The two additional chloride ions balanced the change in solute charge from +1 to +3 elementary charges. In both preparations, the only difference in solute residue identity was Glu to Lys at receptor position 343. All four atom maps selected the same ordered 592 backbone atoms across 148 transmembrane residues for the primary analysis. Position 343 lies outside that selection. [Prepared systems and Amber topology checks](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/membranes/panel-readback.json) · [Transmembrane residue and atom identities](../../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/scaffold/tm-backbone.tsv)

Within each family we will document the solvent, salt and force-field conventions and any differences in preparation. For SOD3 we will record the glycoform, metal occupancy, protonation, coordinating residues and disulfides on all four chains. For CXCR4 we will identify modeled terminal residues, ligand and G-protein chains. For each system released for sampling we will report its parameters, periodic cell, equilibrated starting coordinates and the evidence supporting that release.

## 2.4 Simulation strategy

We evaluated native Gumol forces on two frozen reference CXCR4 configurations against double-precision OpenMM Reference. Section 3 reports this engineering comparison. For each CXCR4 construct and starting preparation we will assess membrane stability at both temperatures over two consecutive 4 ns equilibration windows. SOD3 qualification requires a justified metal state and parameter set, held-out copper and zinc force checks, and intact tetramer and disulfide geometry. Model-dependent checks apply to both members of each comparison. We will record the starting coordinates and topology of every released system.

The planned production configuration is fixed-volume Gumol MD with velocity Verlet, hydrogen-bond constraints, a CSVR thermostat and a 2 fs step, subject to qualification on each released system. We will save one frame every 10 ps beginning at 10 ps, yielding 2,000 frames per completed production replica. Initialization and thermostat streams have separate prespecified seeds. The thermal perturbation probes the structural response to heating. The design contains no irradiation condition.

## 2.5 Compute environment and performance

For each reported run we will identify the Gumol revision and binary, hardware, precision, electrostatics settings, libraries, actual CPU and GPU execution, and any fallback or failed attempts. Resource reporting will include elapsed time, sustained ns/day, peak memory, trajectory and backup sizes, and checkpoint and restore overhead. Run records will bind each trajectory to its starting state and analysis inputs. Timing measurements from a different engine or numerical configuration will carry their own labels.

## 2.6 Trajectory analysis

Using the first saved production frame of each replica as its reference, we will fit its common structured core by equal-weight rotation and translation. The currently mapped cores comprise 2,624 backbone atoms across the four SOD3 subunits and 592 backbone atoms across the seven CXCR4 transmembrane helices. We will verify atom identity, periodic imaging and assembly reconstruction on the released topologies. The primary summary is the arithmetic mean fitted RMSD in ångströms across the 2,000 scheduled frames. We will retain each trace, five consecutive 4 ns block means, the terminal 4 ns mean, the temporal slope and within-replica variance. Autocorrelation, effective sample size, block drift and variability across replicas will inform the sampling assessment.

Secondary outputs include fitted atomic root-mean-square fluctuations summarized by prespecified regions, mass-weighted core radius of gyration, named hydrogen-bond occupancy, selected-site solvent-accessible surface area and minimum-image distances. SOD3 measurements include tetramer interchain geometry and Cu/Zn donor distances. CXCR4 measurements include distances to CXCL12 and Gi. We will identify selections, units and periodic conventions with the figures and verify the numerical readouts against separate calculations.

## 2.7 Statistical analysis

Let Δ be the candidate's mean at 330 K minus its mean at 310.15 K, less the corresponding difference for the reference. Each group mean is taken over the five production-replica summaries. For the four groups, the variance of the contrast is the sum of the four sample variances divided by their respective sample sizes. We will use the Welch–Satterthwaite degrees of freedom for the two-sided test and pointwise 95% confidence interval. We will show the individual replica values, Δ in Å, its standard error, interval, raw p-value and Holm-adjusted p-value across the two prespecified protein comparisons at family-wise α = 0.05.

Blocks describe correlated observations within a replica. Each production replica contributes one value to its group. We will record failed and missing attempts. Incomplete groups, degenerate variances, failed model checks or inadequate sampling make a comparison unassessable for inference. If either comparison is unassessable, we will report any available estimates descriptively and withhold the joint multiplicity decision. The other structural endpoints are descriptive. As a sensitivity analysis we will resample the five replica means within each group 10,000 times with the prespecified candidate-specific random seeds.

## 2.8 Interpretation of the comparisons

A negative Δ indicates a smaller increase in mean core RMSD under heating for the candidate relative to its reference. A directional prioritization statement requires qualified data, an adjusted p-value at most 0.05, a pointwise 95% interval entirely below zero, and an interval half-width at most 0.5 Å. This precision target is a planning criterion. A positive effect, an imprecise estimate and an unassessable comparison will each be identified. Secondary measurements provide structural context and carry zero decision weight. A core endpoint can miss local changes at a variant site.

## 2.9 Relevance to MSC research

The simulations concern the prepared proteins. Their structural measurements can motivate subsequent assays of SOD3 activity or CXCR4 function in the relevant biological context. Demonstrating MSC protection during irradiation requires a matched experimental study.

## Table 4. Prespecified analysis of the thermal response

| Component | Prespecified method | Reported outcome |
| --- | --- | --- |
| Unit of inference | Five distinct production replicas per construct and temperature | All replica values, failed attempts and sampling diagnostics |
| Primary endpoint | Mean aligned common-core RMSD over 20 ns after equilibration | One value per replica in Å |
| Temperature response | Candidate temperature change minus same-family reference change | Four-group Welch contrast, standard error and pointwise 95% interval |
| Multiplicity | Holm across the SOD3 and CXCR4 primary p-values | Both raw and adjusted values for a complete pair of comparisons |
| Precision and direction | Entire pointwise interval below zero, half-width ≤ 0.5 Å, adjusted p ≤ 0.05, qualified data | Support, insufficient evidence, or unassessable, reported separately for each candidate |
| Sampling and sensitivity | Five 4 ns blocks, terminal mean, slope, variance, autocorrelation and within-group replica bootstrap | Time dependence, between-replica variation and sensitivity of Δ |
| Secondary structure measurements | RMSF, radius of gyration, named hydrogen bonds, accessible surface area and selected distances | Descriptive summaries and snapshots with prespecified atom selections |

## 3. Results

### Numerical agreement on two reference CXCR4 configurations

We froze reference preparation 41001 after 32 one-femtosecond steps in each of two pressure-coupled runs. The 310.15 K and 330 K labels identify the thermostat settings of these short runs. For each configuration, we compared all 800,895 Cartesian force components from native Gumol on the RTX PRO 6000 with the finer of two double-precision OpenMM Reference calculations. At each configuration, the force differences between the two reference meshes met the prespecified convergence criterion. Each native component met its tolerance of 0.01 kJ mol⁻¹ nm⁻¹ plus 0.0001 times the magnitude of the reference component. A second evaluation of each frozen state reproduced its native force array byte for byte. [Prespecified comparison](cxcr4-qualification-proposal-v1.md) · [Numerical results and reproducible comparison](../../research-results/20261030-sod3-cxcr4/gates/20261128/native-cxcr4/README.md)

| Source thermostat setting | Force components outside tolerance per evaluation | RMS component error (kJ mol⁻¹ nm⁻¹) | Maximum absolute component error (kJ mol⁻¹ nm⁻¹) |
| --- | ---: | ---: | ---: |
| 310.15 K | 0 of 800,895 | 0.00036523 | 0.0038954 |
| 330 K | 0 of 800,895 | 0.00036524 | 0.0040031 |

All six potential-energy changes between the same two configurations also met their prespecified tolerances. The largest discrepancy was in the electrostatic term, 0.01044 kJ mol⁻¹ against a tolerance of 0.09137 kJ mol⁻¹. These measurements establish numerical agreement for this reference system at two configurations. Membrane equilibration and the comparative thermal responses of the variants remain to be measured. [Energy differences and tolerances](../../research-results/20261030-sod3-cxcr4/gates/20261128/native-cxcr4/result.json)

## Conclusion at the protocol stage

The study defines two comparisons of protein structural response to heating in Gumol. Qualified production trajectories and replicate-level uncertainty estimates will be needed to determine the magnitude and direction of either response. These measurements can inform the design of subsequent functional experiments. The current evidence supports reporting the workflow and its qualification status.
