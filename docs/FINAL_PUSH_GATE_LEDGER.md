# Final Push gate ledger

Approved model-selection direction and outstanding review decisions are recorded
in [STUDY_DECISION_RECORD.md](STUDY_DECISION_RECORD.md). This does not close the
protocol or scientific gates.

Baseline revision: `a8a272f9daee81d449f717d5c9f637a634fc0ddd`. The [Final Push Plan](FINAL_PUSH_PLAN.md) was approved for execution. This ledger distinguishes completed checks from scientific gates; all scientific gates are open until their prospective criteria and supporting evidence are reviewed. Dates describe the execution environment, not independent certification.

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
| Manuscript analysis and ranking | Open | Scalar metrics and block means are implemented for selected atoms. Explicit donor–hydrogen–acceptor triplets now support sampled geometric occupancy, with basic topology validation; chemically suitable assignments, prepared-system mappings and independent reference comparisons remain necessary. An initial trajectory summary computes means, terminal means, slopes and variance for explicitly specified windows; independent validation, run-provenance integration, residue/domain aggregation, periodic reconstruction, inferential statistics, multiple-testing adjustment and composite ranking remain open. The [plan](FINAL_PUSH_PLAN.md#manuscript-requirements-and-current-coverage) maps each manuscript deliverable to remaining work. |
| Pilot, production and analysis | Not started | Requires preceding gates, frozen analysis, actual host throughput, resources and a reviewed run protocol. No candidate ranking or efficacy claim exists. |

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
