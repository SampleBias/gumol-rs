# Final Push gate ledger

Approved model-selection direction and outstanding review decisions are recorded
in [STUDY_DECISION_RECORD.md](STUDY_DECISION_RECORD.md). This does not close the
protocol or scientific gates.

**Phase 2 development:** complete under the user-approved
[narrow closeout](study-readiness/phase-02-development-closeout-decision-20261119.md);
independent review, further scientific validation and further automated VERS
runs are deferred. The scientific and production gates in this ledger remain
open and are not converted to passes by that development status.

Baseline revision: `a8a272f9daee81d449f717d5c9f637a634fc0ddd`. The [Final Push Plan](../dev_archive/docs/FINAL_PUSH_PLAN.md) was approved for execution. This ledger distinguishes completed checks from scientific gates; all scientific gates are open until their prospective criteria and supporting evidence are reviewed. Dates describe the execution environment, not independent certification.

| Gate | Status | Evidence and next action |
| --- | --- | --- |
| Study protocol | Open | The 13-page `~/Downloads/Scimed_Gumol.pdf` (SHA-256 `81305b331d7134f6f62e9b77c8e7243d4ba075875148b6377a847f18f8b04cdb`) specifies the study purpose, minimum of three replicates, required metrics and statistical methods; it does not prescribe the expanded eight-construct panel, specific temperatures or trajectory lengths. The approved panel and two temperature conditions are the working scope; the manuscript permits a thermal proxy but it is not explicit oxidative or radiation chemistry. Refine the intended tissue and model choices, primary endpoints, tolerances, selection rule and resource budget before freezing a protocol or examining candidate results. The old two-reference manifest does not implement this panel. Inspection of `gumol-input/src/study.rs` confirms that the reader expands cells but does not run trajectories; no non-test caller of `read_study` was found in Rust sources. A production execution and tracking workflow is still needed. |
| Reproducible inputs | Partial | `fetch_inputs.py` restored and SHA-256 verified all seven pinned files (2JLP, 3ODU, 8K3Z, two UniProt sequences and POPC topology/coordinates). Files are ignored local inputs; script and expected hashes are tracked. `audit_candidate_sites.py` also confirmed the documented SOD3 source identities and absent mature residue 213; it does not validate a prepared model. A temporary Python 3.12.15 environment was recreated with OpenMM 8.6.1, ParmEd 4.3.1 and NumPy 2.5.4; a pinned GROMACS 2024.5 double-precision environment is restored in `/tmp/gumol-final-push-gromacs`; [package hashes and reproduction evidence](../research-results/20261030-sod3-cxcr4/gates/20261105/final-push/README.md) are recorded. A separate [preparation environment](../research-results/20261030-sod3-cxcr4/gates/20261105/final-push/preparation-environment.json) now includes PDBFixer 1.12, OpenMM 8.6.1 and ParmEd 4.3.1; these environments are temporary. |
| CPU and CLI baseline | In progress | On Rust/Cargo 1.99.1, `cargo check -p gumol --bin gumol --features pme` passed with deprecation warnings; `cargo test -p gumol --test agent-cli --features pme` passed 29 tests. `cargo fmt --check` exited 0 while warning about unknown or unstable rustfmt options. `cargo test -p gumol-input -p gumol-sim -p gumol-core --lib --features pme` passed; the simulation suite reported 181 passed and one ignored. `cargo clippy --workspace --exclude gumol-gpu --lib --bins` passed with warnings; `cargo test -p gumol --tests --release --features pme` passed before and after the seed change. After the file preflight, experimental scaling and Chemfiles velocity correction, 35 agent CLI tests, 37 input unit tests, 22 input integration tests, 260 core unit tests and 187 simulation unit tests passed; one simulation test was ignored. Formatting and CPU clippy passed with existing warnings. The PME release integration suite also passed after the velocity fix. |
| GPU and host | Open | Sandboxed `nvidia-smi` could not reach the driver; an unsandboxed host check found an NVIDIA GeForce GTX 1650 with 4 GiB and driver 615.78.08, with CUDA toolkit 13.4 (`nvcc` 13.4.92). `GUMOL_REQUIRE_GPU=1 cargo test -p gumol --features gpu,pme --test gpu-lj-agreement --test gpu-coulomb-agreement --release` passed on the unsandboxed host before the subsequent custom-output edit: seven pair and seven Coulomb fixtures, none ignored. Some fixtures intentionally exercise CPU fallback; passing fixtures do not validate the full protein/membrane system or establish throughput or memory capacity. Default Python found NumPy but not OpenMM, ParmEd or PDBFixer; isolated environments described above restore these tools; earlier recorded temporary environments were absent at their documented locations; GROMACS was subsequently restored separately. Root filesystem reported 652 GiB available. Check the eventual production host independently. |
| Force-field import and reference comparison | Open | Reproduced the diagnostic conversion with 45,568 restored pairs; normalized topology SHA-256 `7e0af4f46e9f91299556d7126b315ff4ab5f89d4c17e0c3a1b1337393db4c599` and restart SHA-256 `26e96c7216e69f8850091403346761df0976f0a02014da300c47c1f23a839524` are in `/tmp/gumol-final-push-popc` (temporary). The [pair audit](../research-results/20261030-sod3-cxcr4/gates/20261105/final-push/pairs-audit.json) independently calculates the pair contribution and compares it with OpenMM; it is not a GROMACS evaluation. A [repeat static comparison](../research-results/20261030-sod3-cxcr4/gates/20261105/final-push/README.md) reproduces the earlier Gumol/OpenMM diagnostic on one configuration. Run prospective comparisons on representative independent configurations with reviewed tolerances. [Record](../research-results/20261030-sod3-cxcr4/gates/20261104/multiconfig/README.md). |
| Constrained pressure and membrane | Open | Constraint virial is not integrated and the pressure time convention is unresolved. A restored double-precision GROMACS build reproduced the synthetic SETTLE reference diagnostic within its previously declared investigation limits; this does not validate the pressure correction. A [force-free scaling audit](BERENDSEN_SCALING_AUDIT.md) found legacy semi-isotropic first-scale discrepancies against GROMACS at 1 fs and 2 fs. An opt-in reference-linear mode matches those same first scales in a post hoc regression. A separate predeclared one-atom unequal-stress check met its investigation limits, but the experimental formula was selected using the earlier result. Gumol applies the first scale one step later; synchronized pressure timing, constraints and realistic systems remain unvalidated. POPC ensemble and WALP23 gates remain open. [Pressure record](../research-results/20261030-sod3-cxcr4/gates/20261105/dispersion/PRESSURE_PROGRESS.md). |
| SOD3 models | Open | Previously documented reference, C195S and control inspection scaffolds were regenerated with sequence checks; they are truncated and unparameterized. No validated SOD3 metal parameters or complete production topology. Review state, coordination and QM method before parameterization. [Metal record](../research-results/20261030-sod3-cxcr4/gates/20261105/sod3-metal/README.md). |
| CXCR4 models | Open | The 3ODU reference and active-state 8K3Z inspection scaffolds were regenerated; they omit the variant sites; state, termini, tail and membrane models require decisions and validation. [Design](../research-results/20261030-sod3-cxcr4/CANDIDATE_STUDY.md). |
| Chemfiles velocity units | Partial | Corrected the Chemfiles Å/ps to Gumol Å/fs boundary in reads, fresh writes and cached writes; direct frame, GRO and CLI regression checks cover the conversion. Previous runs or files using Chemfiles velocities must be audited for the earlier factor-of-1,000 error. Explicitly initialized velocities and the separate Amber restart reader have distinct paths. This does not establish restart equivalence. |
| Replica and recovery workflow | Open | The original CSVR constructor uses a fixed random stream; an optional CSVR seed is now exposed and focused tests check repeatability, distinct seeds and invalid values; post-change release integration, targeted clippy and format checks passed (with warnings). Omitting the seed preserves the historical stream. The study manifest currently names only velocity seeds. A source search found Amber restart reading but no checkpoint output or resume workflow in the simulation/CLI sources; verify full state, including thermostat RNG, integrator and output position before claiming restart equivalence. |
| Output integrity | Partial | Built-in buffered text outputs now fail on write or final flush errors, and the PDB adapter fails on write errors. Linux `/dev/full` tests exercise the JSON exit-4 contract for energy, cell, forces, properties, stress and PDB, plus simple XYZ and RMSF-only analysis flushes. After the change, all 32 agent CLI tests and 21 output unit tests passed for the earlier output changes, as did workspace CPU clippy and formatting; `cargo test -p gumol --tests --release --features pme` also passed after the duplicate-output protection. Existing warnings remain. Duplicate simulation output destinations are rejected before output files are opened; regression coverage includes normalized paths, symlinks, dangling symlinks and Unix hard links. A read-only preflight now checks known simulation inputs against log, simulation and ionization output paths before opening log files; it also rejects collisions among those destinations. Integration tests cover direct paths, symlinks, hard links and relative paths, and input tests cover the additional configured reference inputs. Standalone subcommands and viewer screenshot paths are outside this preflight; filesystem changes between validation and opening, and Chemfiles close/finalization behavior still need an explicit audit; custom expression errors and out-of-range atom references now fail the simulation rather than silently skipping a value or returning zero; interruption recovery remains open. |
| Manuscript analysis and ranking | Open | Scalar metrics and block means are implemented for selected atoms. Explicit donor–hydrogen–acceptor triplets now support sampled geometric occupancy, with basic topology validation; chemically suitable assignments, prepared-system mappings and independent reference comparisons remain necessary. An initial trajectory summary computes means, terminal means, slopes and variance for explicitly specified windows; independent validation, run-provenance integration, residue/domain aggregation, periodic reconstruction, inferential statistics, multiple-testing adjustment and composite ranking remain open. The [plan](../dev_archive/docs/FINAL_PUSH_PLAN.md#manuscript-requirements-and-current-coverage) maps each manuscript deliverable to remaining work. |
| Pilot, production and analysis | Not started | Requires preceding gates, frozen analysis, actual host throughput, resources and a reviewed run protocol. No candidate ranking or efficacy claim exists. |

**Phase 2 bonded-force development check:** a predeclared five-atom neutral
chain was evaluated at four static configurations by Gumol and pinned
double-precision GROMACS. All 60 per-component forces and nine component
energy changes met the approved engineering limits. The maximum absolute
force discrepancy was `5.23e-12` kJ/mol/nm, and the maximum energy-change
discrepancy was `5.40e-13` kJ/mol. The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BONDED_FORCE_PROTOCOL.md)
records the initial run and later energy-label check; the [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/bonded-force-reference.json)
records inputs, executables and values. This tests only bonded energy/forces
for a synthetic chain and does not close force-field import, nonbonded,
membrane, constraints, GPU, production or scientific-validation gates.

**Phase 2 Amber Lennard-Jones development check:** four synthetic six-atom
configurations with two SCNB values passed 144 force-component and six
energy-change comparisons against pinned double-precision GROMACS. The
force RMS error was `2.86e-7` kJ/mol/nm, the largest force error `1.53e-6`
kJ/mol/nm, and the largest energy-change error `1.38e-10` kJ/mol. A wrong
1–4 scaling factor and a missing 1–5 exclusion were both detected. The
[protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_LJ_PROTOCOL.md)
and [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-lj-reference.json)
pin the synthetic inputs, settings and source files. This neutral, static,
single-LJ-type test does not validate charged systems, real force fields,
constraints, pressure, membrane physics or GPU execution.

**Phase 2 Amber direct-Ewald development check:** four static two-particle
charged configurations passed 24 force-component and three energy-change
comparisons with pinned double-precision GROMACS. Force-component RMS error
was `6.71e-4` kJ/mol/nm, maximum force error `1.49e-3` kJ/mol/nm and maximum
energy-change error `2.29e-5` kJ/mol; deliberately halved charges were detected.
The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_PROTOCOL.md),
[setup failure](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_SETUP.md)
and [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-ewald-reference.json)
preserve the scope and details. This does not validate electrostatic exclusions,
1–4 scaling by itself, PME, charged force-field models, constraints or pressure.

**Phase 2 Amber direct-Ewald pair development check:** a predeclared neutral
six-atom system was evaluated at four configurations with SCEE 1.2 and 2.0.
All 144 force components and six energy changes passed against pinned
double-precision GROMACS. The force-component RMS error was `2.15e-3`
kJ/mol/nm, the maximum force error `6.14e-3` kJ/mol/nm and the maximum energy
change error `1.41e-4` kJ/mol. Wrong scaling and a missing 1–5 exclusion were
both detected. The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_PAIRS_PROTOCOL.md)
and [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-ewald-pairs-reference.json)
record all values and settings. This is one synthetic neutral charge pattern;
it does not validate PME, study force fields, water, constraints or pressure.

**Phase 2 out-of-cutoff electrostatic exception failure — repaired in targeted
synthetic checks:** a
predeclared stretched charged fixture was rejected by GROMACS before force
comparison because an excluded pair lay beyond the real-space cutoff. Gumol
returned forces; a post-hoc analytic pair-difference diagnostic found no change
when that exclusion was removed, although the expected local interaction was
nonzero. The shared real-space implementation is also used by PME. See the
[failure record](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_OUTSIDE_FAILURE.md)
for the original evidence. The later [repair result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/EWALD_EXCEPTION_REPAIR_RESULT.md)
records analytic, finite-difference, neighbor-list, Ewald and PME checks and
two actual GTX 1650 device tests. GROMACS rejected the out-of-cutoff fixture;
the original failure is not a cross-engine numerical pass. Study-scale PME,
GPU use, force fields, constraints and pressure remain open.

**Phase 2 constraint-distance guard:** every supported constrained integrator
now checks its SHAKE bond and three-site water distances after position
projection against the approved `1e-4` relative bound, rejecting non-finite
distances and invalid targets. The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_MONITOR_PROTOCOL.md)
and [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_MONITOR_RESULT.md)
record synthetic checks and the lack of a durable per-step history. This does
not add constraint virial or validate pressure. The [time-level audit](study-readiness/phase-02-pressure-time-level-audit.md)
traces the existing barostat order and the remaining reference work.

**Phase 2 variable-cell constraint and pressure development:** periodic-image
constraint directions now use the saved old cell under scaling; targeted x,
y and z tests and an independent three-site projection pass. An opt-in trace
records feedback timing and separate impulse terms without changing feedback.
A matched-time constrained dimer comparison and a held-out water feedback
candidate both failed their prospective criteria; the candidate was withdrawn.
See the [image result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CELL_SCALE_IMAGE_RESULT.md),
[timing result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_TIME_SYNC_RESULT.md),
and [feedback result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_FEEDBACK_RESULT.md).
Constraint-pressure coupling and membrane validation remain open.

**Phase 2 reference coordinate phase:** the pinned reference's modular
velocity-Verlet sequence and a moving-water pressure-on/off control show the
first saved coordinates in this setup include cell scaling after position
projection. Projecting the earlier failed water frames aligns derived
coordinates with the withdrawn candidate, but is post-hoc and does not prove
the force or pressure stages match. The [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_OUTPUT_PHASE_RESULT.md)
preserves the original failure and required next checks.

**Phase 2 rotating-water pressure:** on a reused force-free fixed-cell fixture,
an independent rigid-body pressure calculation agrees with pinned GROMACS;
Gumol's opt-in step-average impulse diagnostic agrees with both within the
predeclared development bounds. Omitting constraint virial is detected. The
[result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/ROTATING_WATER_PRESSURE_RESULT.md)
does not validate the still-unresolved variable-cell pressure feedback.

**Phase 2 moving variable-cell pressure:** the existing Gumol diagnostic trace
matches an independent force-driven three-step calculation. A scaling-impulse
pressure-difference hypothesis passes paired GROMACS checks, including a
different prospective three-step fixture, but that held-out comparison does
not exercise Gumol feedback or absolute pressure. The [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SCALED_FORCE_PRESSURE_RESULT.md)
records the limits and leaves the original Gumol/reference failure open.

**Phase 2 synchronized experimental barostat:** a separate Rust-only
prototype passes the prospective force-driven three-step comparison of
coordinates, velocities, forces, cell and absolute pressure against pinned
GROMACS. The [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SYNC_BAROSTAT_PROTOTYPE_RESULT.md)
describes its candidate time convention, state guards and limited scope.
It is not wired into the CLI or production; thermostat, membrane, study-scale
validation and the original existing-barostat mismatch remain open.

**Phase 2 longer trajectories and thermostat:** force-driven water and dimer
checks pass at 100 steps. The first uncapped thermostat comparison failed;
an explicitly bounded experimental path passes a post-hoc repeat and a second
geometry. The [result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SYNC_LONG_THERMOSTAT_RESULT.md)
records both outcomes and the reference warnings. This does not validate a
production thermostat or membrane. A separate [POPC numeric-screen scaffold](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/POPC_AREA_SCREEN_RESULT.md)
passes synthetic tests only; no membrane benchmark has been run.

**Phase 2 interacting crossings and verified cell export:** two interacting
constrained dimers cross different periodic boundaries and agree with the
pinned reference at every step for two short timesteps. The experimental
sequence remains separate from production. A fixed-cell export and adapter
connect verified diagnostic trajectory cells to the POPC numeric screen;
five real short captures are correctly rejected for insufficient duration.
The [comparison](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SYNC_MULTI_CROSSING_RESULT.md)
and [export result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/VERIFIED_CELL_EXPORT_RESULT.md)
do not validate a variable-cell membrane, production thermostat or study.

**Phase 2 variable-cell research capture and constrained CSVR:** a separate
experimental research workflow records and verifies all 100 variable-cell
frames for the two-dimer fixture. A prospective analytical comparison of
constrained CSVR conditional kinetic-energy moments also passes. The
[capture](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/VARIABLE_CELL_RESEARCH_RESULT.md)
and [CSVR result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CSVR_CONSTRAINED_RESULT.md)
do not connect variable-cell data to isolated offline analysis or validate a
pressure-coupled thermostat, membrane, WALP23, or study production.

**Phase 2 constrained CSVR and isolated variable-cell research analysis:**
five-seed, fixed-cell constrained kinetic-energy comparisons pass the
predeclared limits against pinned GROMACS and analytical moments. A separate
versioned isolated research analysis verifies snapshots of the synthetic
variable-cell capture and its per-frame box areas. The [CSVR result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CSVR_MULTISEED_GROMACS_RESULT.md)
and [offline result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/VARIABLE_CELL_OFFLINE_V1_RESULT.md)
do not establish pressure-coupled sampling or an integrated Amber/POPC path.

**Phase 2 experimental Amber variable-cell path:** an opt-in bounded Amber
session now records per-frame cell provenance and connects its versioned
trajectory to stored-coordinate offline analysis. Constrained CSVR also passes
a five-seed interacting-dimer kinetic-energy comparison with pinned GROMACS.
The [Amber result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_VARIABLE_CELL_RESULT.md)
and [CSVR result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CSVR_INTERACTING_GROMACS_RESULT.md)
do not validate pressure-coupled CSVR, the existing barostat mismatch, the
POPC or WALP23 gates, or the study systems.

**Phase 2 CSVR/variable-cell reference and export:** an initial stochastic
comparison passed the declared 1 fs checks but failed three 2 fs velocity
checks; a larger new-seed follow-up passed the same limits. Both outcomes are
retained in the [comparison](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CSVR_VARIABLE_CELL_RESULT.md),
which does not establish equivalence or production sampling. A separate v2
[cell export](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/VARIABLE_CELL_EXPORT_V2_RESULT.md)
feeds the provisional POPC numeric adapter, but real 50 ns membrane replicas,
WALP23 and study models remain unavailable and unvalidated.

**Phase 2 conditional CSVR timing:** a one-step moving constrained-water and
LJ-probe comparison passes at 1 and 2 fs when one thermostat scale is fitted
from the same GROMACS step and the remaining state components are checked.
The [result](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CSVR_WATER_PHASE_RESULT.md)
is a conditional timing diagnostic; it does not erase the earlier 2 fs
ensemble failure or validate legacy barostats, membranes or the study systems.

**Phase 2 legacy barostat offset audit:** a retrospective index shift of the
previously failed dimer outputs still exceeds the original cell, position and
pressure limits. The [audit](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/LEGACY_BAROSTAT_ALIGNMENT_RESULT.md)
compares different physical times and does not test an integrator repair; the
legacy mismatch remains open.

**Phase 2 legacy timing candidate:** a temporary start-of-step scaling patch
reduced the observed discrepancies in a force-driven constrained-water test,
but still failed position, cell and force limits at 1 and 2 fs. The
[record](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/LEGACY_START_SCALE_RESULT.md)
documents the velocity observation-phase clarification and does not establish
a repaired legacy barostat.

**Phase 2 feedback/order experiment:** a four-arm controlled synthetic
comparison found that omitting candidate constraint feedback or moving scaling
before projected drift each exceeded reference limits, while the existing
experimental feedback-on/late-scale arm passed. The
[result](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/BAROSTAT_FACTORIAL_RESULT.md)
does not establish a unique cause of the legacy mismatch or close membrane gates.

**Phase 2 interacting periodic cells:** the factorial positive control met
its GROMACS limits at 1 and 2 fs in two cells with interacting constrained
dimers and x/y crossings; all three perturbation arms exceeded some limits.
The [record](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/BAROSTAT_FACTORIAL_MULTICELL_RESULT.md)
also checks the initial candidate pressure contribution across volumes. It
does not close the legacy barostat, thermostat, membrane or study-system gates.

**Phase 2 independent dimer impulse reconstruction:** an independent scalar
projection and analytic force calculation from sampled GROMACS states met
the declared pressure and impulse limits for two interacting periodic-dimer
geometries over 1,000 steps at 1 and 2 fs. The
[result](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/DIMER_PRESSURE_LONG_RESULT.md)
is a short deterministic diagnostic, not a standalone reference trajectory or
production, membrane or legacy-barostat validation.

**Phase 2 targeted CSVR replication:** a 512-seed-per-engine 2 fs comparison
failed several original point-estimate checks; a post-result 2,048-seed
replication passed the three selected velocity intervals and all original
point bounds. The [result](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CSVR_MULTISEED_TARGETED_RESULT.md)
retains both outcomes and their assumptions. Their differing estimates are
not a resolution of general stochastic or production validation.

**Phase 2 thermostat seed batches:** force-free kinetic-energy moments and
CDF checks passed the analytical investigation limits for four new and two
historical seed batches per engine. The [result](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CSVR_SEED_BATCH_ANALYTICAL_RESULT.md)
also records a post-hoc same-seed association with the earlier interacting
runs. The differing ensemble estimates, production thermostat and membrane
gates remain open.

**Phase 2 constraint impulse development:** an opt-in fixed-cell
velocity-Verlet diagnostic now records actual position and velocity projection
impulses. Synthetic comparisons with separate dense references passed, and a
candidate step-average pressure comparison met prespecified investigation
limits against GROMACS for a reused SETTLE/LJ case at three timesteps. See the
[impulse result](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_IMPULSE_RESULT.md)
and [pressure investigation](../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_PRESSURE_SYNC_RESULT.md).
The diagnostic is not connected to pressure coupling; thermostat, variable-cell
timing, membrane and full application validation remain open.

**2026-11-07 GROMACS RMSF precision and expanded assembly checks:** the
[RMSF protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/RMSF_DIAGNOSTIC_PROTOCOL.md)
recreated the rigid star probe for 1, 2, 3, 5, 10, 20 and 100 frames. The
[diagnostic record](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/rmsf-precision-diagnostic.json)
contains 35 conditions: original GRO, higher-precision G96 and GROMACS-written
double-precision TRR, plus matched-coordinate G96 and TRR controls specified
after the first result. The TRR position-header sizes confirmed eight-byte
reals, and G96 round trips agreed with intended coordinates within `3.56e-15`
Å. All GROMACS commands returned zero. Fitted RMSF was non-finite in 25 of 35
conditions: every representation at frame counts 2, 3, 5, 10 and 100. Counts
1 and 20 were finite in every representation and agreed with the NumPy fitted
reference within the prospective `0.002` Å limit; every no-fit control was
finite. At matched coordinates, all three formats produced the same non-finite
atom indexes for each count. This is a nonmonotonic observation on repeated
rigid frames, not proof of the internal numerical cause; the diagnostic remains
`partial` and exits 1. Initial setup used `gmx dump` on GRO, which printed an
unsupported-type message despite exit 0; the final harness uses `gmx check`
and explicit coordinate round trips instead. No thresholds were changed.

The separate [expanded fixture protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/REPRESENTATIVE_PROTOCOL.md)
and [cross-engine record](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/representative-gromacs-reference.json)
cover five static frames each of synthetic 12-atom trimer and 16-atom tetramer
assemblies, with four bonded atoms per component. Both passed the prospective
`0.021` Å vector and `0.02` Å observable limits. Across both, maximum
differences were `7.11e-15` Å for root-relative coordinates, `4.91e-6` Å for
Rg, `3.68e-7` Å for fitted RMSD and `4.73e-4` Å for fitted RMSF. The GRO
and GROMACS RMSF text precisions were 0.01 Å and 0.001 Å respectively.

The Rust example check, Clippy and formatting passed with existing warnings;
42 Python diagnostic, reference, schema and summary tests passed. Generated
artifacts are temporarily retained at `/tmp/gumol-rmsf-precision-matched` and
`/tmp/gumol-expanded-assembly-final` and may disappear. The source tree was
dirty. These are small synthetic coordinate-processing checks, not independent
GROMACS dynamics, protein-model or force-field validation. Study readiness and
the RMSF root cause remain open.

**2026-11-07 direct GROMACS multicomponent comparison — partial:** the
[protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/GROMACS_ASSEMBLY_PROTOCOL.md)
and [evidence](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/gromacs-assembly-reference.json)
compare Gumol's explicit graph with pinned double-precision GROMACS 2024.5
`trjconv -pbc whole` then `-pbc cluster` on matched static frames. In the
prospective compact case, root-relative and bond differences were at most
`2.89e-15` Å, link-vector difference was zero, Rg differed by `4.81e-6` Å,
fitted RMSD by `4.28e-7` Å and fitted RMSF by `4.64e-4` Å, within the
prospective `0.021` Å coordinate/vector and `0.02` Å observable limits. GRO
coordinates use 0.001 nm precision; the RMSF text has four decimals in nm.

In the prospective three-component star probe, GROMACS chose an image one
20 Å box vector away from Gumol's image: the 9 Å link measured 12.02 Å in
the GROMACS cluster and 8.03 Å under Gumol's explicit graph. The two-frame
GROMACS fitted RMSF output also contained five non-finite values despite exit
code 0, so the overall comparison is marked `partial` and the harness exits 1.
The frames' selected coordinates were nondegenerate under the recorded SVD
check. An exploratory `-nofit` GROMACS run produced finite values but includes
global translation; a non-rigid follow-up specified after the observation
also produced finite fitted RMSF and retained the image difference. Neither
establishes the cause of the original non-finite values. The follow-up is not
a prospectively fixed validation. The source tree was dirty; retained inputs,
outputs and logs are temporary at `/tmp/gumol-gmx-assembly-reference-audit`.

The independent Rust example check, Clippy and formatting passed with existing
warnings; 34 Python reference, schema and summary tests passed. These are
synthetic static GRO comparisons, not GROMACS dynamics, recorded-TRR
revalidation, study-model or force-field validation, or proof that a particular
image corresponds to a physical complex. At that point the multicomponent
reference remained partial; the later precision diagnostic and expanded
synthetic comparisons are documented above.

**2026-11-07 independent version 3 TRR observable comparison:** the
[prospective protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/TRR_REFERENCE_PROTOCOL.md)
specifies a synthetic four-atom, two-component Amber system, 20 recorded
frames, seeded velocities and thermostat, and `2e-4` Å limits for each RMSD,
Rg and RMSF comparison. A separate NumPy implementation enumerated images,
performed unweighted SVD fits and calculated mass-weighted Rg using masses and
bonds parsed from the recorded topology. Pinned GROMACS 2024.5 decoded the
actual TRR snapshot; its diagnostic text carried six significant digits in nm.
The record, source, trajectory, policy, selection and report identities were
checked and rechecked. The pins were computed by the same local harness, so
they exercise integrity checks but do not independently authenticate execution.
A separate verifier invocation against the retained artifacts matched all four
recorded digests.

All 20 frames and four RMSF values met the limits. Maximum absolute
differences were `1.98e-5` Å for RMSD, `2.64e-5` Å for Rg and `8.67e-6` Å for
RMSF; frame times differed by at most `1.01e-10` ps against the predeclared
`1e-8` ps limit. The [evidence record](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/trr-numpy-reference.json)
contains per-frame comparisons, nondegenerate fit singular values, commands,
hashes and versions. The source tree was dirty. An initial preparation run
stopped at an intentionally unfinished dump parser; after it was implemented,
the first complete comparison passed with inherited thread settings. The
recorded rerun fixed Rayon and OpenMP to one thread and produced the same
maxima; the fixture and tolerances were not changed after seeing results. Its
generated run, report and diagnostic dump are temporarily retained at
`/tmp/gumol-v3-trr-reference-audit` and may disappear; the tracked script can
recreate them in a fresh directory.

The release binary build, formatting check and 28 Python reference, schema and
summary tests passed, with existing Rust warnings. This is a short synthetic
observable comparison, not a GROMACS simulation or independent GROMACS
multicomponent imaging, force-field validation, study-model validation or
production sampling. No trajectories or binaries from it are stored here.

**2026-11-07 version 3 recorded assembly analysis:** on
`0f3d6fc236ecd442e1776153163a83b40af89c84` plus working-tree changes,
`offline-analysis --assembly-policy` snapshots the exact bounded policy bytes,
records its root, members, topology-derived atoms and bonds, and normalized
links, and applies the policy to every checked frame of an isolated TRR
segment. Optional policy digest pinning is available at creation and
verification. The verifier reconstructs and compares metadata against the
snapshot and verified Amber topology, replays frame-level checks, and checks
the policy annotation and report integrity; it does not recompute observables.
Versions 1 and 2 remain supported. See the [CLI contract](AGENT_CLI.md) and
[provenance design](ASSEMBLY_OFFLINE_PROVENANCE_DESIGN.md).

The synthetic two-molecule recorded-TRR fixture checks the first-frame Rg
against decoded coordinates, subset selections, exact policy snapshot and pin,
malformed inputs, incompatible modes, source and metadata tampering, and a
changed report annotation with a recomputed report hash. A separate test uses
a bound chosen between the observed first- and second-frame distances to
exercise a later-frame failure; it is a software regression condition, not a
prospective scientific threshold. It also confirms that verification rejects
that violation after policy, record and report hashes are rewritten
consistently. Another test shows a self-consistent valid rewrite can pass
without an independent pin, and that the original pin rejects it.

`cargo test -p gumol --tests --release` passed, including 51 CLI and nine
run-record tests. Core, input and simulation library checks passed (262 core,
50 input unit, 22 input integration, two input doctests and 234 simulation;
one simulation test ignored). CPU workspace Clippy, formatting and 22 Python
reference/summary tests passed with existing warnings. The separately written
[NumPy assembly reference rerun](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/numpy-assembly-reference.json)
still passed; that earlier check tested static synthetic fixtures, not the
recorded-TRR pipeline or an independent MD engine. The later recorded-TRR
comparison is documented above. Link chemistry,
multicomponent MD-engine comparison, study models, restart and production
readiness remain open; no GPU execution is established by these checks.

**2026-11-07 independent assembly comparison and provenance design:** a
separately written NumPy reference enumerated bounded Cartesian images and
complete assembly placements under the
[prospective protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/REFERENCE_PROTOCOL.md).
It agreed with the Rust algorithm for all nine synthetic cases: four unique
placements and five rejections, including a disconnected graph with 27 valid
placements within the search domain. Maximum absolute differences were zero
for coordinates and link vectors and `2.23e-16` Å for assembly Rg, within the
declared `1e-9`, `1e-9` and `1e-8` Å limits. The [reference evidence](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/numpy-enumeration-reference.json)
records the cases, software and source hashes; the source tree was dirty.
This is bounded static synthetic enumeration, not an independent MD engine,
study-assembly validation or evidence that the links reflect real interfaces.

The [proposed versioned provenance contract](ASSEMBLY_OFFLINE_PROVENANCE_DESIGN.md)
and [structural policy schema](schemas/assembly-policy-v1.schema.json)
specify snapshot identities, exact bounds, root, member topology, link graph,
verification and trust limits. At that point these were design artifacts; the
later version 3 implementation is documented separately. Structural JSON
Schema validation does not replace semantic graph or geometry checks. An
independent multicomponent MD-engine comparison and real-model review remain open. The
assembly-reference, schema, earlier reference and summary Python suites passed
22 tests with `jsonschema` installed; Rust example check and Clippy and
`cargo fmt --check` passed with existing warnings.

**2026-11-07 assembly imaging building block:** on
`0f3d6fc236ecd442e1776153163a83b40af89c84` plus working-tree changes,
[`AnchoredAssembly`](../gumol-sim/src/analysis/assembly.rs) reconstructs
explicitly listed bonded components, then images them using a caller-specified
root and connected graph of bounded atom-pair links in an orthorhombic cell.
It rejects ambiguous, degenerate, over-bound, disconnected and inconsistent
cases without mutating the source. The [contract and prospective fixture
tolerances](ASSEMBLY_IMAGING_DIAGNOSTIC_2026-11-07.md) and seven synthetic tests
cover 2–4 components, all axes, a 27-image Cartesian oracle, a spectator,
lattice shifts, root changes, Rg invariance, bad links and winding cycles.
These link bounds and topology are assumptions, not evidence of a physical
assembly. At that stage the library API was not yet wired into offline records
or the CLI; the later version 3 work is documented above.

`cargo test -p gumol-sim --lib` passed 234 tests with one ignored; the release
agent CLI and run-record suites passed 49 and six tests. CPU workspace Clippy
and formatting passed with warnings. Before a final equivalent Clippy-suggested
expression cleanup, the full release test suite and PME-enabled library suites
passed (273 core, 51 input and 234 simulation tests, one simulation test
ignored). The prior single-molecule
[NumPy](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/single-molecule-numpy.json)
and [GROMACS](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/single-molecule-gromacs.json)
comparisons were rerun and passed; neither compares the new assembly algorithm.
An independent multicomponent MD-engine reference, review of real topology and
link choices, provenance integration and study-scale performance remain open. No
SOD3 tetramer, receptor assembly, periodic SASA or production result is
validated by these fixtures.

**2026-11-07 independent GROMACS analysis reference:** the previously recorded
conda-forge packages were downloaded and checked against all 18 recorded
SHA-256 hashes before installation into `/tmp/gumol-07-gromacs-reference`.
GROMACS 2024.5 reported double precision; its selected AVX2 executable hash
matched the previous environment record. The temporary prefix can disappear;
[`restore_gromacs_reference.py`](../research-results/20261030-sod3-cxcr4/restore_gromacs_reference.py)
recreates it in a new `/tmp` directory using a separately supplied micromamba.
The micromamba binary used here had SHA-256
`701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd`, matching
the earlier environment record. The installer reported its normal warning that
local explicit package records have no registry checksums; the restoration
script independently verified each archive against the pinned SHA-256 first.

Under the [predeclared protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/whole-molecule/GROMACS_PROTOCOL.md),
GROMACS `trjconv -pbc whole`, `gyrate` and unweighted fitted `rms` were
compared to Gumol on the same two-frame synthetic ring. Maximum differences
were `1.78e-15` Å for bond-vector components, `4.08e-6` Å for mass-weighted
Rg and `3.82e-7` Å for RMSD, within the prospective `0.011`, `0.02` and
`0.02` Å limits respectively. GRO coordinates use 0.001 nm precision; the
observed XVG output has six decimal places in nm for Rg and seven for RMSD.
The [result record](../research-results/20261030-sod3-cxcr4/gates/20261107/whole-molecule/gromacs-reference.json)
includes commands, raw XVG rows, hashes, versions and limitations. These are
static synthetic coordinate and observable checks through GRO, not a GROMACS
dynamics simulation or a cross-engine TRR comparison. Fitted RMSF still has
the separate NumPy comparison only. Thirteen Python reference and summary
tests passed, including rejection of altered package hashes, malformed frames,
non-finite data and wrong frame times; existing Rust compilation warnings
remain. This does not close the study-system or production scientific gates.

**2026-11-07 whole-molecule offline analysis:** on
`0f3d6fc236ecd442e1776153163a83b40af89c84` plus working-tree changes, the
[approved plan](../dev_archive/docs/BUILD_PLAN_2026-11-07.md) adds opt-in, frame-by-frame
reconstruction of one bonded component in a fixed orthorhombic cell, using a
caller-reviewed bond bound. RMSD, RMSF and Rg can use it; mixed observable
requests, unsupported cells, ambiguous bonds and inconsistent cycles fail.
Version 2 records and reports identify the coordinate policy; verification
checks that annotation, the recorded topology and each trajectory frame, but
does not recompute the reported observables. Existing version 1 records remain
supported. The [geometry diagnostic](PERIODIC_GEOMETRY_DIAGNOSTIC_2026-11-07.md)
documents a skewed-cell counterexample and a bounded test-only candidate; the
shared minimum-image operation and forces were not changed.

The [independent NumPy comparison](../research-results/20261030-sod3-cxcr4/gates/20261107/whole-molecule/numpy-reference.json)
passed on two synthetic frames with prospective tolerances of `1e-9` Å for
coordinates and bond vectors, `1e-8` Å for RMSD, RMSF and Rg, and `1e-4` Å
for the TRR coordinate round trip. The largest differences were approximately
`2.1e-16` Å for RMSD, `1.9e-16` Å for RMSF and `1.9e-7` Å for the TRR;
the other comparisons were zero at the recorded precision. The evidence records
source hashes and a dirty working tree. One initial CLI fixture compared an
after-step frame to the initial bond length and failed; it was corrected to
compare the actual decoded frame without widening its `1e-4` Å tolerance.
Previously recorded GROMACS locations and the executable names on PATH were
absent during the initial check; the later restoration and initial synthetic
comparison are documented above.
These small fixtures do not validate study models, triclinic or multi-molecule
imaging, periodic SASA, force fields or production analysis.

The CPU `gumol-sim` library suite passed 227 tests with one ignored. Earlier
in this build, core and input suites passed, as did PME-enabled library checks
(273 core, 51 input, 227 simulation, one simulation ignored) and nine Python
summary tests. CPU workspace Clippy and `cargo fmt --check` passed with
existing warnings. The release integration suite passed, including 49 CLI and
six run-record tests. No GPU execution is established by these checks.

**Trajectory timing: partial.** The former zero-timestamp bug is fixed for
GRO, XTC and TRR in the tested fixed-step toy: GROMACS reads six successive
times and the expected spacing. The engine accumulates actual step durations;
unit tests cover changing timesteps, multiple in-memory runs, an unknown start
time and format round-trips. A new CLI run starts a new zero from its input
structure: restoring an earlier run's clock, step and integrator state through
a checkpoint is not implemented. Other formats, real study systems and long
adaptive/restart scenarios remain unvalidated. Earlier files are not repaired.
The [study record](../research-results/20261030-sod3-cxcr4/README.md#per-trajectory-scalar-summaries)
links the probe and its limited geometry result.

Update this ledger with dated commands, exact revisions, artifacts, criteria and failures as work proceeds. Historical observations and small fixture passes do not close prospective scientific gates.

**2026-11-06 baseline on the current checkout:** revision
`2151c1422148479b6bef97ca0acc030cebae90aa`, initially clean, on Linux
7.2.8-9-omarchy x86_64, Intel i7-10750H (12 logical CPUs), 15 GiB RAM and
651 GiB available on the workspace filesystem at inspection. Rust and Cargo
were 1.99.1; Python was 3.14.8. `python3 fetch_inputs.py` in the study
directory verified all seven existing pinned inputs against the SHA-256 values
in that script. `cargo fmt --check`,
`cargo check -p gumol --bin gumol --features pme`,
`cargo test -p gumol-input -p gumol-sim -p gumol-core --lib --features pme`,
and `cargo clippy --workspace --exclude gumol-gpu --lib --bins` passed. The
library test run included one ignored simulation test; formatting, compilation
and Clippy emitted warnings, including unsupported rustfmt options and existing
deprecation and unused-result warnings. `cargo test -p gumol --tests --release
--features pme` passed, including 38 agent CLI tests; both GPU fixture binaries
ran zero tests in this CPU build. This is CPU evidence only, and the host
and capacity differ from the earlier host observations. The proposed
[run and recovery design](RUN_RECOVERY_DESIGN.md) is a draft, not an implemented
runner or checkpoint. Scientific, restart and production gates remain open.

**2026-11-06 isolated smoke runner**, based on
`2151c1422148479b6bef97ca0acc030cebae90aa` plus working-tree changes: the
`isolated-run` command creates an exclusive attempt directory, snapshots a
restricted set of MD inputs, requires explicit distinct velocity and CSVR
seeds, runs validation and a CPU simulation, and records state and hashes in
version 1 JSON. The CLI contract describes the supported subset and filesystem
limits. The attempt labels are caller supplied; cross-attempt seed uniqueness,
study-cell metadata, production gates, GPU, interruption reconciliation,
checkpoint/resume, and scientific validation remain open. The record reports
per-invocation duration, not a restored clock. The focused CLI tests exercised
completion, hashes, directory reuse, output path traversal, equal seeds and
validation failure. `cargo test -p gumol --test agent-cli` passed 40 tests and
workspace CPU Clippy and `cargo fmt --check` passed with warnings. The PME
release integration suite (`cargo test -p gumol --tests --release --features
pme`) also passed; GPU fixtures ran zero tests. These checks do not establish
recovery fidelity or readiness for the study matrix.

**2026-11-06 analysis provenance continuation**, on the same revision plus
working-tree changes: the isolated smoke runner snapshots analysis selections,
records their hashes and output types, and requires a unique terminal analysis
marker before marking the run complete. `summarize_record.py` accepts completed
version 1 smoke records, checks requested versus completed steps and verifies
snapshot, generated-input and selected-report hashes before computing the
existing per-trajectory scalar summaries. It records the run-record digest and
identity; hashes do not authenticate a record or prove scientific validity.
`cargo test -p gumol --test agent-cli isolated_run` passed four tests, including
analysis output and missing selection cases. `python3 -m unittest
test_summarize_trajectory.py test_summarize_record.py` passed seven tests,
including changed files and incomplete or ambiguous records. A four-step,
two-atom seeded MD smoke run produced an analysis report and verified summary
with four samples and two terminal samples. The full agent CLI suite passed 42
tests; `cargo fmt --check` and workspace CPU Clippy passed with warnings. This
synthetic end-to-end check is not a protein result. Molecule reconstruction,
independent observable validation, the complete study runner and checkpoint
recovery remain open.

**2026-11-06 phase-space component storage**, on
`2151c1422148479b6bef97ca0acc030cebae90aa` plus working-tree changes:
`FixedCellPhaseSpace` now supports a versioned, checksummed JSON envelope,
same-directory temporary write, file sync, rename and parent-directory sync.
Reading verifies the component, version, digest and underlying values before
returning state. Tests on this Unix host cover round-trip and replacement,
invalid-save preservation, failed rename cleanup, corruption, truncation,
unknown fields and versions, and a small interacting split run using the stored
component and separately serialized thermostat RNG. `cargo test -p gumol-sim
--lib` passed 213 tests with one ignored; `cargo test -p gumol-input -p
gumol-sim -p gumol-core --lib --features pme` passed with the same ignored test.
`cargo clippy -p gumol-sim --lib` and `cargo fmt --check` passed; these commands
emitted warnings. Directory sync
and rename semantics vary by filesystem; a sync error after rename can leave
the replacement in place. The checksum is not authentication. This is not a
complete checkpoint: topology identity, integrator and constraint state,
thermostat and output state, interruption handling and representative restart
equivalence remain open. The constrained-water diagnostic remains exploratory.

**2026-11-06 velocity-Verlet state component**, on revision
`2151c1422148479b6bef97ca0acc030cebae90aa` plus working-tree changes:
an unconstrained concrete `VelocityVerlet` can serialize and restore its
cached accelerations with a version, integrator identity, timestep and digest
of the separately captured phase-space component. The API rejects constraints,
uninitialized caches, incompatible timesteps, mismatched phase values and
malformed state. A deterministic two-atom Lennard-Jones diagnostic restored
phase space, accelerations and a separately serialized CSVR stream; positions,
velocities, step and clock matched at each of 20 following steps. These are
component tests using manual integrator stepping, not a complete restart:
the caller-supplied input hash and particle signature do not verify topology or
force settings, the caller must ensure the captured cache is current, and
`Simulation::run` would call setup and replace restored accelerations. Controls,
constraints, force-provider state, outputs, interruption and representative
systems remain unvalidated. `cargo test -p gumol-input -p gumol-sim -p
gumol-core --lib --features pme` passed; the simulation suite had 215 passed
and one ignored. `cargo clippy -p gumol-sim --lib` and `cargo fmt --check`
passed; the checks emitted warnings. This does not close the study recovery gate.

**2026-11-06 structural guard for the velocity-Verlet component**, based on
`ad3e49a` plus working-tree changes: version 2 binds the saved acceleration
state to a deterministic SHA-256 fingerprint of ordered particle names, kind
IDs, masses and charges, chemical labels, molecule boundaries and sorted bonds,
in addition to its existing phase-space and timestep checks. Version 1 remains
readable but its restoration is refused because it lacks this fingerprint.
Tests check bond changes with otherwise identical phase space, bond insertion
order, grouping, labels, particle type and charge, invalid mass or charge,
legacy rejection and failure before integrator mutation. Kind assignment order
may cause conservative mismatches. This is not a full topology or force-field
identity: parameters, indexed interactions, exclusions, force providers and
input provenance still need independent verification. A saved component is not
a complete checkpoint or a simulation resume workflow. `cargo test -p
gumol-input -p gumol-sim -p gumol-core --lib --features pme` passed; the
simulation suite reported 217 passed and one ignored. `cargo clippy -p
gumol-sim --lib` and `cargo fmt --check` passed with warnings. No production
recovery or scientific gate was closed by these checks.

**2026-11-06 smoke-run input identity checks**, on `ad3e49a` plus working-tree
changes: the isolated smoke runner checks the size and SHA-256 of its input
snapshots, generated simulation configuration and executable before and after
validation and execution, and once before completion. A failed check fails
the attempt; the record identifies which checks completed. The summary tool
requires all phases when the verification section is present, carries the
verification results into its provenance, and continues to accept older
version 1 records without that section. The Rust CLI and file-identity suites
passed 42 and three tests, respectively; eight Python summary tests passed.
An end-to-end four-step, two-atom smoke run produced a summary carrying all
five verified phases. CPU workspace Clippy and formatting passed with warnings.
These are point-in-time file checks, not full in-memory force-field identity or
proof against changes reverted between checks. Runtime libraries, custom force
providers, complete checkpoints and study production remain unvalidated.

**2026-11-06 canonical smoke input bundle**, on `ad3e49a` plus working-tree
changes: the smoke record now includes a version 1 SHA-256 bundle over the
executable and all snapshotted files, including original and generated input.
The canonical encoding uses sorted logical roles, sizes and content digests;
absolute attempt directories are not included. The summary tool independently
reconstructs and verifies the bundle when present and carries it into its
provenance. Older version 1 records without a bundle remain readable. Rust
tests cover ordering, same-size content changes and duplicate roles; Python
tests check a fixed digest, altered metadata, duplicate roles and unknown
versions. An end-to-end two-atom, four-step smoke run produced a record whose
bundle was verified by the Python summary. `cargo test -p gumol --test
run-record --test agent-cli` passed four and 42 tests, respectively;
`python3 -m unittest test_summarize_trajectory.py test_summarize_record.py`
passed nine tests. CPU workspace Clippy and `cargo fmt --check` passed with
warnings. The digest identifies recorded bytes, not the in-memory force field,
runtime libraries, a complete checkpoint or scientific validity. Repeated
hashing cost has not been benchmarked for production-size inputs.

**2026-11-06 unconstrained diagnostic recovery bundle**, based on `ad3e49a`
plus working-tree changes: `UnconstrainedMdBundle` binds a caller-supplied
input-bundle digest, fixed-cell phase space, version 2 unconstrained
velocity-Verlet state and built-in CSVR stream. It validates phase/integrator
agreement and an internal component digest, supports a checksummed atomic file
envelope, and checks selected target properties without mutation. Tests exercise
mixed steps, substituted RNG and input digests, invalid or truncated files,
wrong topology/timestep/thermostat, constrained integrators, external RNGs and
preservation of target state. A separate test explicitly confirms that the
component check does not detect a changed Lennard-Jones parameter. The PME
library suite passed with 220 simulation tests passed and one ignored; after
adding that explicit force-field limitation check, all 12 focused recovery
tests passed. `cargo clippy -p gumol-sim --lib` and `cargo fmt --check` passed
with warnings. The two digests are caller supplied; the bundle does not prove
the components came from one step or that the live force field matches files.
Hashes are not authentication. The bundle does not restore a simulation,
handle output continuity or support constraints, and it is not a production
checkpoint. Filesystem rename and sync limitations remain as documented above.

**2026-11-06 Amber reconstruction boundary**, on `ad3e49a` plus working-tree
changes: `AmberSystemRecipe` records SHA-256 identities for exact topology and
coordinate bytes and exact import options, and `VerifiedAmberSystem`
reconstructs from matching in-memory bytes behind a read-only interface. The
restricted path rejects non-finite Amber numeric input and can check selected
diagnostic bundle components against the target recipe digest. Tests cover
changed source bytes and options, malformed recipes, non-finite data, bundle
compatibility and a small charged PME reconstruction. `cargo test -p
gumol-input` and `cargo test -p gumol-input -p gumol-sim -p gumol-core --lib
--features pme` passed; the latter had one ignored simulation test. `cargo
clippy -p gumol-input --lib` and `cargo fmt --check` passed with warnings.
The fixtures are synthetic and do not validate Amber import or study force
fields against an independent engine. This boundary does not prove a previous
simulation used the recipe: a test demonstrates that a caller can label a
modified source with its digest and still pass target component checks. No
simulation restore or production authorization is implemented; source-owned
execution and capture, run-record linkage, force-field and restart validation
remain open.

**2026-11-06 controlled Amber diagnostic session**, on `ad3e49a` plus
working-tree changes: the input crate can reverify the Amber source bytes,
reconstruct a fresh system and own it together with an unconstrained
velocity-Verlet integrator and CSVR thermostat through capture. The bounded
CPU session exposes no mutable force-field access and produces an in-memory
capture type that safe public callers cannot construct from an arbitrary
bundle. Tests check that modified Amber force parameters produce a different
recipe and are rejected by the target capture check, that an exposed or changed
earlier system is not reused, and that failures invalidate the session. A
two-atom synthetic run matches the existing MD path, which is not an independent
scientific validation. `cargo test -p gumol-input` passed, including two
compile-fail API checks; the PME-enabled core, input and simulation library
suites passed, with one simulation test ignored. CPU workspace Clippy,
`cargo fmt --check`, and `cargo test -p gumol --tests --release` passed with
warnings. The release run does not establish GPU execution. The session
excludes PME, constraints, outputs and resume, and is limited to 128 atoms and
10,000 steps. Its capture
provenance exists only in memory; serialized raw bundles can still be
mislabelled, and the input-bundle digest remains caller supplied and unchecked
against a run record. No production restart or scientific readiness is claimed.

**2026-11-06 record-linked diagnostic capture**, on `ad3e49a` plus
working-tree changes: `diagnostic-capture` requires a completed isolated smoke
record, recomputes its bundle from the actual snapshot bytes and current
executable, and derives a fresh bounded Amber diagnostic session from the
generated input. It writes a checksummed version 1 capture record in a new
directory. `verify-diagnostic` rechecks the source files, envelope, step and
clock metadata and component compatibility. The end-to-end synthetic two-atom
test checks altered snapshots, executable and bundle identities, incomplete
verification stages, corrupt or inconsistent capture data and preservation of
an existing capture. The diagnostic uses the Amber input velocities, not the
earlier smoke run's initialized velocities. `cargo test -p gumol --tests
--release` passed, including 43 agent CLI tests and four run-record tests;
CPU workspace Clippy and `cargo fmt --check` passed with warnings. The CPU
release run does not establish GPU execution. The record and hashes are not
authenticated; verification does not prove a stored capture came from the
claimed in-memory session. Runtime libraries, filesystem race resistance,
resume and production scientific validation remain outside this check.

**2026-11-06 capture during isolated execution**, on `ad3e49a` plus
working-tree changes: the opt-in `isolated-run --capture-final` executes a
bounded Amber simulation in the owned diagnostic session using the configured
seeded Boltzmann velocity initializer, then publishes `capture.json` and records
its hash before completing the attempt. A synthetic two-atom test compares
final positions, velocities, clock and CSVR state with the normal input reader
and MD propagator, including a fractional timestep. Tests cover unsupported
outputs and constraints, capture corruption, record and external digest
mismatches, and refusal to replace an existing capture. The release integration
suite passed, including 44 CLI tests and five run-record tests; `cargo test -p
gumol-input` and the PME-enabled core, input and simulation library suites
passed, with one simulation test ignored. CPU workspace Clippy and formatting
passed with warnings. An independently trusted final-record digest can bind the
integrated capture, but local checksums alone do not authenticate execution or
the runtime. The synthetic match is not independent scientific validation;
the capture does not implement resume, output continuity, PME or constraints.
The CPU checks do not establish GPU execution or filesystem behavior under
concurrent mutation and failure.

**2026-11-06 controlled trajectory segment**, on `ad3e49a` plus working-tree
changes: the controlled Amber capture can write one isolated TRR trajectory.
The frequency must divide the requested steps, so its final frame is the
captured step. Version 1 segment metadata and the trajectory hash are bound to
the version 3 capture and completed run record. Before completion and again
during diagnostic verification, the file is read back for frame count, steps,
times, finite positions and velocities, fixed cell and final-frame agreement
within documented format tolerances. Tests cover fractional timing, orthorhombic
and triclinic cells, a failed write, altered data with recomputed checksums,
an outside output path and a frequency that omits the final step. The release
integration suite passed, including 46 CLI and five run-record tests; the input
suite, PME-enabled library suites, nine Python summary tests, CPU workspace
Clippy and formatting passed, with warnings and one ignored simulation test.
These are synthetic format and consistency checks, not independent scientific
validation. TRR does not contain the complete Amber topology. Segments are
initial only; continuation, resume, full output continuity, concurrent-writer
behavior and GPU execution are not established.

**2026-11-06 verified offline diagnostic analysis**, on `ad3e49a` plus
working-tree changes: `offline-analysis` verifies a completed controlled TRR
segment, reconstructs its recorded Amber topology, and analyzes checked
frames with an explicit selections file in a separate directory. It snapshots
and hashes inputs, records resolved indexes and policies, checks report rows
and time precision, and rechecks the source before publishing. The companion
`verify-offline-analysis` checks the saved identities and report structure;
it does not recompute values. Synthetic tests compare distances and Rg to the
decoded frames, resolve atom/residue labels, exercise a topology-dependent
hydrogen bond and RMSF, and pass the report to the existing scalar summary.
They also reject mismatched digests, selections, trajectories and report rows;
a test explicitly demonstrates that unpinned, self-consistent changed values
cannot be authenticated by checksums alone. The release integration suite
passed, followed by 48 CLI and six run-record tests after the final changes;
the input suite, PME-enabled library suites, nine Python summary tests, CPU
workspace Clippy and formatting passed, with warnings and one ignored simulation
test. These are synthetic diagnostics, not independent validation of study
observables. The path does not unwrap molecules or use periodic SASA
occlusion; affected observables require an explicit acknowledgement. Study
models, force fields, selections and scientific readiness remain open.

**2026-11-06 pre-push checks**, on
`2151c1422148479b6bef97ca0acc030cebae90aa` plus the working-tree study
workflow and recovery changes: `cargo fmt --check`, `cargo clippy --workspace
--exclude gumol-gpu --lib --bins`, and `cargo test -p gumol --tests --release
--features pme` passed with warnings. The release agent CLI suite ran 42 tests;
the CPU build's GPU fixtures ran zero tests. `python3 -m unittest
test_summarize_trajectory.py test_summarize_record.py` in the study directory
passed seven tests. These checks do not establish GPU execution, full recovery
or scientific readiness.

**2026-11-06 timing review**, based on `3b28f43757f78312f49b1bec9e099074148f5860` plus the working-tree changes: direct `Output::write` calls previously bypassed the known-clock requirement for GRO/XTC/TRR, and analysis inferred time from the nominal timestep when the system clock was unknown. Both now use the same known-clock checks as timed simulation writes. `cargo test -p gumol-sim --lib output::` passed 24 tests and `cargo test -p gumol --test agent-cli --features pme` passed 38 tests; the latter emitted an existing unused-result warning. This does not validate clock restoration or other trajectory formats.

**2026-11-06 analysis finalization**, based on `3b28f43757f78312f49b1bec9e099074148f5860` plus working-tree changes: analysis outputs now end with `# gumol analysis end`; the summary reader requires exactly one such marker at the end of the file. This detects reports truncated before output finalization, including immediately after `# blocks`. Older reports lack the marker and require separate review. `cargo test -p gumol-sim --lib output::analysis` passed four tests; `python3 -m unittest test_summarize_trajectory.py` in the study directory passed three tests; the PME CLI occupancy test and `cargo fmt --check` passed. The marker does not prove the requested simulation completed, successful durable storage, or scientific validity; a run completion and recovery contract remains open.

**2026-11-06 summary arithmetic**, on the same revision plus working-tree changes: `python3 validate_scalar_summary.py` in the study directory compared the summary CLI against NumPy 2.5.4 for four synthetic series and between-sample window boundaries. All means, terminal means, slopes and sample variances passed the declared `1e-10 * max(1, abs(reference))` tolerance, with a maximum absolute difference of approximately `1.14e-13`. The deterministic report hash and reproduction details are in the [study record](../research-results/20261030-sod3-cxcr4/README.md#per-trajectory-scalar-summaries). Real-system observables, uncertainty and the analysis protocol remain unvalidated.

**2026-11-06 approved-plan continuation**, based on `e50c6b6f0dbbe34007baabffcff77e9018887a36` and working-tree changes: [the decision record](STUDY_DECISION_RECORD.md) captures the approved model direction and unresolved scientific decisions. The source-site audit of `source/2jlp.pdb` reproduced the recorded SHA-256 and mature residue mapping. `prepare_cxcr4_active_scaffold.py` reproduced the 8K3Z chain-A audit in `/tmp/gumol-approved-active-20261106`: 296 observed residues, 2,390 atoms and no reference-sequence mismatches; the resulting truncated, partner-free scaffold is not a production model and the `/tmp` output is temporary. The local preparation environment reported OpenMM 8.6.1 and ParmEd 4.3.1; previously recorded temporary AmberTools and GROMACS paths were absent.

On Rust/Cargo 1.97.0 before the following analysis change, `cargo check -p gumol --bin gumol --features pme` and `cargo test -p gumol-input -p gumol-sim -p gumol-core --lib --features pme` passed: 272 core, 38 input and 196 simulation tests, with one simulation test ignored and warnings. After the change, `cargo test -p gumol-sim --lib` passed 198 tests with one ignored, the PME agent CLI suite passed 38 tests, and `cargo clippy -p gumol-sim --lib` and `cargo fmt --check` passed with warnings. An attempted standalone `cargo test -p gumol-sim --lib --features pme` failed because `gumol-sim` has no `pme` feature; the multi-package PME command above is the valid feature check.

**Analysis memory remains a partial gate.** The analysis output now uses online fitted-coordinate RMSF accumulation and one scalar aggregate per visited block instead of retaining every frame. Synthetic tests compare online RMSF with the existing batch calculation and streamed block means with the existing batch implementation. This reduces memory use with increasing samples within blocks, but memory still grows with the number of blocks and selected atoms; no representative production-length performance run or independent validation of molecular observables has been completed. Floating-point summation order for RMSF changed and can produce small numerical differences.

**2026-11-06 tetramer source audit:** `python3 audit_sod3_assembly_sequences.py source/2jlp.pdb source/P08294.fasta` in the study directory independently checks all four deposited chains against the pinned source files and precursor-to-mature mapping. Chains A/B/C/D contain 168/166/167/169 observed residues; all four contain the T40/A58 sequence conflict and lack mature position 213. The missing terminal ranges are not identical. `python3 -m unittest test_audit_sod3_assembly_sequences.py` passed two synthetic tests for chain coverage, numbering, conflicting identities and checksum enforcement. This does not reconstruct missing regions, validate side-chain completeness or establish a production topology.

**2026-11-06 broad CPU checks**, on `e50c6b6f0dbbe34007baabffcff77e9018887a36` plus working-tree analysis changes: `cargo clippy --workspace --exclude gumol-gpu --lib --bins` and `cargo test -p gumol --tests --release --features pme` exited successfully. Clippy and compilation reported warnings. These checks do not validate study models or demonstrate GPU execution.

**2026-11-06 current host check:** the workspace host reports an Intel i7-6700 with eight logical CPUs, 15 GiB RAM and 53 GiB available on the workspace filesystem at the time of inspection. Outside the sandbox, `nvidia-smi` reports a GeForce GTX 1050 Ti, 4,096 MiB, driver 580.178.04 and compute capability 6.1; this differs from the earlier recorded host. The installed CUDA 13.4 `nvcc --list-gpu-arch` and NVRTC's `nvrtcGetSupportedArchs` both list 7.5 and newer, not 6.1. On this host, `GUMOL_REQUIRE_GPU=1 cargo test -p gumol --features gpu,pme --test gpu-lj-agreement --release` failed: six tests failed because NVRTC rejected `compute_61`, and one unsupported-system fallback test passed. This is an actual GPU-path failure, not a skipped test or evidence of GPU agreement. A compatible runtime compiler or different GPU must be validated before relying on GPU execution. Neither this capacity snapshot nor historical fixture results establish that this is the eventual production host or that it has enough memory or storage for the study.

**2026-11-06 forced-SETTLE reference rerun:** an available double-precision GROMACS 2024.5 binary was found at `/home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/bin/gmx_d`, despite the previously recreated `/tmp` environment being absent. `python3 validate_settle_lj_reference.py --gmx /home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/bin/gmx_d --output-dir /tmp/gumol-approved-settle-reference-20261106` passed the previously recorded synthetic investigation limits. Maximum force difference was `1.11e-13` kJ/mol/nm and pressure-component difference was `6.24e-6` bar; [the reference summary](../research-results/20261030-sod3-cxcr4/gates/20261106/approved-plan/settle-reference.json) contains the input and executable hashes. This is a four-atom initial-frame diagnostic, not a validation of constrained pressure coupling or a production water model. The separate Gumol fixture is included in the passing release integration suite.

**2026-11-06 CUDA 12 diagnostic:** a temporary NVIDIA CUDA 12.9 NVRTC wheel supports `compute_61`. Rebuilding against it and running the GPU-required pair and Coulomb fixtures on the GTX 1050 Ti passed seven tests in each suite, none ignored; some fixtures deliberately verify CPU fallback. The [diagnostic record](../research-results/20261030-sod3-cxcr4/gates/20261106/approved-plan/README.md) records hashes, setup and the command. This supersedes the CUDA 13.4 failure only for the temporary CUDA 12 configuration. It is not a production environment, a representative system validation, or a throughput or memory-capacity result.

**2026-11-06 matrix reconciliation:** the input reader can record an explicit construct family and role together, while legacy manifests without them remain readable. The [draft panel](../examples/study_panel_draft.toml) expands to 80 cells with the approved eight constructs and distinguishes the reference, candidate, control and comparator. The draft points to absent model files and placeholder analysis selections; its manuscript role describes the intended matrix and does not confer readiness. The reader does not execute runs, assign independent thermostat seeds, check readiness gates or implement the undecided lead-extension rule. `cargo test -p gumol-input --lib study::tests` passed ten tests, including role validation and panel expansion.

**2026-11-06 CSVR random-state component:** the built-in CSVR XorShift stream now exposes a versioned JSON state through the thermostat, MD propagator and simulation object. It rejects invalid or all-zero generator states and mismatched thermostat target kinetic energy or coupling settings; externally supplied generators explicitly reject snapshot and restore. Focused tests check the historical random stream, invalid inputs, subsequent draws, identical thermostat velocity scaling and a split force-free simulation. This is not a checkpoint or a restart workflow: system state, integrator, clock, output state and atomic durable file handling remain to be captured and checked together. The JSON format pins `rand_xorshift` 0.3.0; compatibility across future algorithm or version changes requires explicit migration.

**2026-11-06 fixed-cell phase-space component:** `FixedCellPhaseSpace` separately serializes exact floating-point positions, velocities, step, known physical time and fixed-cell identity, with a caller-supplied input hash. It rejects malformed values and mismatched input hash, atom count or cell before applying state; the caller must independently verify that the hash identifies the reconstructed system. A focused test reconstructs a small two-particle Lennard-Jones system, restores this component and the CSVR stream, and matches an uninterrupted 30-step run exactly. This does not restore or verify topology, integrator/constraint internals, output state or files, and it is not a durable checkpoint or production restart. Tests with constraints, PME, model systems, interruptions and actual file recovery remain open.

An exploratory 100-step constrained-water split-run check did **not** reproduce positions bit for bit: on this host the largest differences after the split were `3.93e-13` Å in position and `3.16e-15` Å/fs in velocity. In a separate check on the restored state, integrator setup changed velocities by up to `3.06e-13` Å/fs while leaving positions unchanged; it projects constraints again, which is a plausible contributor to the later difference. The test uses a `1e-9` exploratory regression bound selected after the observation, not a prospective production equivalence criterion. These small short-run differences do not establish long-term equivalence or justify using the components as a complete restart. The phase-space component also records a particle-name/mass/charge signature, which detects some mismatches but does not verify the topology or distinguish exchanges of identical particles.

**2026-11-06 analysis input integrity:** on `e50c6b6f0dbbe34007baabffcff77e9018887a36` plus working-tree changes, scalar and fitted-coordinate analysis reject non-finite system coordinates; computed non-finite scalar or fitted-coordinate results also fail. A synthetic output test verifies that a failed frame leaves no finalization marker when the output is dropped. This is not a substitute for run-completion and recovery checks, validation of finite but physically invalid geometries, or independent molecular-observable validation. `cargo test -p gumol-sim --lib` passed 201 tests with one ignored; `cargo test -p gumol --test agent-cli --features pme` passed 38 tests; `cargo fmt --check` passed with configuration warnings. The study audit and summary Python unit suites passed five tests.
