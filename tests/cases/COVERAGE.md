# Case coverage map

A listed case demonstrates the stated behavior on its fixtures. This is not a
claim that all inputs or every public Rust function have been tested. Linked
Cargo suites include additional tests beyond the examples listed here.

| Feature | Case | Scope and remaining gap |
|---|---|---|
| CLI JSON, error codes, input validation, output cadence | `cli_outputs`, `invalid_input`, `library_regressions` | Small deterministic inputs; other error paths also covered by existing agent CLI tests. |
| Pair and bonded potentials, forces, virial | `reference_forces`, `library_regressions` | NIST Lennard-Jones reference plus analytic unit tests; not a validation of every force field. |
| PDB, XYZ and Chemfiles frame changes | `structure_tools`, `composed_workflow` | Native reader and output regression; not all external file formats. |
| Integrators, constraints, thermostats, MD | `water_dynamics`, `library_regressions` | Convergence and library checks; the ignored long TIP3P test is not included. |
| Monte Carlo, minimization, energy cache | `mc_minimization`, `library_regressions` | Energy comparisons and unit tests; not a broad equilibrium study. |
| Wolf, Ewald, PME; energy, force, virial | `electrostatics`, `water_dynamics` | NIST SPCE and solver/derivative comparisons. |
| Periodic geometry, neighbor lists, defect analysis | `geometry_damage` | Includes tilted and thin boxes and exact search comparisons. |
| CMAP and molecular analysis | `cmap_analysis` | Force derivatives and small analytic selection tests, not a parameterized protein study. |
| Reference-checked dose | `dose_reference` | Pinned proton-in-water table and comparison fixture, not certification. |
| Ionization | `direct_ionization`, `composed_workflow` | Exploratory bookkeeping and software integration; no cross-section validation. |
| Cascade, force capping, adaptive timestep | `cascade` | Bounded synthetic smoke and invariants; material-specific validation remains open. |
| Tracks, environments, radiolysis, radicals | `radiation` | Seeded sampling, energy budget and analytic transmission checks; models remain exploratory. |
| CUDA pair and Coulomb execution | `gpu_agreement` | Requires actual NVIDIA hardware; pair and supported real-space Coulomb compared with CPU. Triclinic Coulomb and reciprocal space remain on CPU. |
| Large tilted-cell analysis and output-heavy jobs | `scaling_output`, `output_cadence` | Synthetic measurements; no default speed threshold or production performance claim. |
| End-to-end structures, ionization, simulation | `composed_workflow` | Synthetic PDB → view → short MD → output checks; analysis functions are tested separately. |
| Input parsing and broad core/simulation APIs | `library_regressions` | Existing CPU library suites and input fixtures; not a method-by-method coverage guarantee. |

Known coverage gaps include scientifically parameterized biomolecule workflows,
independent cascade/radiolysis calibration, long-run ensemble qualification,
all supported trajectory formats, Amber inputs, GPU performance across devices,
and full public API/branch coverage. A future measured coverage audit should
identify untested public functions and behavior before calling the project
fully covered.
