# Gumol

Gumol is a classical molecular simulation engine written in Rust. Give it an
atomic structure, a force field, and a TOML input file to calculate energies
and forces, run molecular dynamics or Monte Carlo simulations, or minimize a
structure. You can run Gumol from the command line, automate it through JSON
output, or use its crates in a Rust program. Gumol also has exploratory tools
for particle tracks, collision damage, and radiation chemistry.

Two human proteins drive the current roadmap. SOD3 is an extracellular
antioxidant enzyme whose four subunits contain copper and zinc. CXCR4 is a
receptor that the study will model with its binding partners in a lipid
membrane. The project is building the tools to compare how variants of each
protein respond to heat, and to trace each measurement back to the model,
force field, executable, random seeds, and trajectory that produced it.
[Study roadmap](docs/study-readiness/README.md)

## Study roadmap and current status

The proposed manuscript screen compares SOD3 C195S with reference SOD3 and
CXCR4 E343K with reference CXCR4 at **310.15 K and 330 K**. Five separately
seeded 20 ns runs per construct and temperature give **40 planned production
trajectories**. For each run, the proposed primary measure is the mean backbone
root-mean-square deviation (RMSD) of the aligned core from its first saved frame.
Other measures include SOD3 metal-site
geometry and CXCR4 contacts with its partners. The longer-term experimental
context is radiation-countermeasure research in human adipose-derived
mesenchymal stromal cells. This screen uses heat as its stress proxy. Radiation
exposure, cell function, and therapeutic effects are separate research
questions. [Four-construct manuscript amendment](docs/study-readiness/manuscript-amendment-v1.md) · [Run assignments](docs/study-readiness/manuscript-matrix-v1.csv)

| Phase | Status as of 29 November 2026 |
| --- | --- |
| 1 · Study design | The original 80-trajectory plan is archived. The four-construct manuscript amendment specifies one variant comparison per protein and awaits scientific review. [Phase 1 decision](docs/study-readiness/phase-01-approval-v0.3.md) · [Manuscript amendment](docs/study-readiness/manuscript-amendment-v1.md) |
| 2 · Engine and reference checks | Development closed for the tested configuration. A 1,000-step pressure-coupled GPU pilot on a POPC lipid bilayer passed its CPU/GPU force checks and short restart replay. Equilibration and long-run sampling remain open. [Pilot evidence](docs/study-readiness/phase-02-gpu-pilot-20261119-completed.md) |
| 3 · SOD3 models | Development closed with four glycosylated, solvated, reduced-state Amber tetramers. All four passed static Gumol/OpenMM energy and force comparisons. Two quantum methods disagree on hydrated zinc forces beyond the study tolerance, so selecting a study force field remains open. [Phase 3 closeout](docs/study-readiness/phase-03-sod3-models.md) |
| 4 · CXCR4 models | Native Gumol met the force and relative-energy tolerances on two frozen reference CXCR4 checkpoints. Both E343K preparations passed input checks. E343K force agreement and membrane equilibration remain open. [Reference force comparison](research-results/20261030-sod3-cxcr4/gates/20261128/native-cxcr4/README.md) · [E343K input checks](research-results/20261030-sod3-cxcr4/gates/20261128/prepared-endpoints/README.md) |
| 5–6 · Execution and analysis | A native CPU rehearsal restarted reference CXCR4 in a fresh process. After backup restore, a clean checkout reproduced the four-frame RMSD JSON and CSV byte for byte using the separately retained trajectory archive. The replay scripts, custody receipt and expected outputs are versioned together. [Replay instructions and evidence](research-results/20261030-sod3-cxcr4/gates/20261129/reference-cxcr4-handoff/README.md) |
| 7–8 · Pilots and production decision | A 20 ps reference CXCR4 benchmark at 310.15 K measured **0.04453 ns/day** on one RTX PRO 6000 at fixed volume, including restart, backup, restore and readback. Sustained timing for membrane equilibration and approval of the pilot budget remain open. [Benchmark and budget basis](research-results/20261030-sod3-cxcr4/gates/20261128/reference-throughput/README.md) |

**Study production is on hold.** Zero of the 16 planned scientific pilots
qualify. Production requires qualified models, equilibrated starts,
independent validation and a final release decision. [Manuscript planning manifest](examples/study_panel_manuscript_v1.toml) · [Production readiness](docs/study-readiness/phase-08-production-readiness.md)

## Build and run a first simulation

Building Gumol 0.1.0 from source requires stable Rust, Cargo, CMake, and a
C/C++ toolchain. The default build runs on CPU.

```bash
git clone https://github.com/SampleBias/gumol-rs.git
cd gumol-rs
cargo build --release --locked --bin gumol
./target/release/gumol --validate --output-format json tests/data/md-helium/nve-verlet.toml
./target/release/gumol --steps 1 --output-format json tests/data/md-helium/nve-verlet.toml
```

The example contains 125 helium atoms in a periodic box. Validation loads the
structure and potential without opening configured outputs. The final command
runs one integration step. Look for `"status":"ok"`, `"atoms":125`, and
`"completed_steps":1` in the run result. This is a smoke test for the executable
and input files. To run all steps configured in a TOML file, use
`./target/release/gumol INPUT.toml`. In JSON mode the CLI writes one versioned
object to stdout and sends logs and diagnostics to stderr. [Helium input](tests/data/md-helium/nve-verlet.toml) · [CLI options and exit codes](docs/AGENT_CLI.md)

For particle-mesh Ewald (PME) electrostatics, add `--features pme` to the build.
For CUDA, use `--features gpu` or `--features gpu,pme` with a compatible NVIDIA
driver and CUDA toolkit. At run time, `--gpu` requests acceleration and permits
CPU fallback. Use `--require-gpu` to require a device pair-force calculation or
`--require-gpu-coulomb` to require a real-space Coulomb kernel. Bonded forces
and reciprocal-space electrostatics run on the CPU. [GPU implementation and benchmarks](docs/BENCHMARKS.md)

### CPU release smoke

From a full Linux checkout with stable Rust, a C/C++ toolchain, CMake 3.x
for the bundled Chemfiles build, and Python 3.10 or newer, run:

```sh
sh scripts/ci/cpu-release-smoke.sh
```

The script builds the CLI and study examples with locked dependencies and
CPU-only PME. It runs the Rust test for exact buffered checkpoint bytes,
including escaped payloads and the final newline. It also uses the tracked
water fixture (`tests/data/phase5-recovery/water.tar.xz`) to check exact
fresh-process restart and local restore, and to verify that the native RMSD
reader distinguishes frame cadence from timestep. Missing or skipped tests
fail the smoke. Use `PYTHON` to select a Python interpreter or
`CARGO_TARGET_DIR` to choose a build directory; no Python packages or CUDA
are required.

The [Villin benchmark](examples/villin-cpu/README.md) remains separate: its
prepared Amber topology and coordinates are regenerated from pinned OpenMM
inputs and require additional Python packages. This smoke does not benchmark
performance, validate GPU execution, or publish a release.

## What you can use today

- **Molecular simulation.** Read PDB, XYZ, and other Chemfiles-supported structures with interaction parameters supplied in TOML, or import supported Amber topology and coordinate files (`.prmtop` and `.inpcrd`). Configure pair and bonded interactions, periodic boundaries, thermostats, constraints, and outputs. Available electrostatics include Wolf, Ewald, and optional PME. The villin example runs a small protein in water on one CPU thread and measures throughput and backbone motion. [Villin benchmark](examples/villin-cpu/README.md) · [Input and workflow guide](docs/GUIDE.md)
- **Recorded runs and offline analysis.** For supported seeded CPU MD inputs, `isolated-run` copies the inputs and records hashes of the executable, inputs, and completed outputs. With a supported Amber capture and TRR trajectory, `verify-diagnostic` checks the recorded data and `offline-analysis` measures quantities such as fitted RMSD, per-atom fluctuations, radius of gyration, and selected distances. The analysis uses the topology and atom order from the recorded attempt. [Recorded-run and analysis commands](docs/AGENT_CLI.md)
- **Manuscript RMSD reporting.** Use `scripts/phase6_report.py` with `--design manuscript-v1` and `--output-dir DIRECTORY` to write `report.json` and `replicas.csv`. For each replica with 2,000 valid frames, both files include the signed least-squares slope of RMSD against recorded time (Å/ps) and the within-replica sample variance (Å²). Both diagnostics matched independent calculations on all 40 synthetic control traces. [Synthetic report example and field definitions](docs/study-readiness/phase-06-input-and-reporting.md#four-construct-manuscript)
- **Radiation and materials.** Run collision cascades from a primary knock-on atom, inspect lattice damage, sample particle tracks and space-radiation environments, or estimate water-radiolysis yields. The `dose` tool calculates absorbed dose from a spectrum and stopping-power table. The `ionize` tool reports direct ionization assignments and indirect radiolysis yields separately. Quantitative interpretation requires validation for the material and conditions. [Argon cascade example](examples/cascade_argon.toml) · [Radiation model limits](doc/VALIDATION.md)
- **Structure tools and Rust APIs.** The CLI includes PDB inspection and validation, CMAP parameter checks, and optional trajectory viewing through `gumol-viz`. Rust callers can construct systems, supply custom potentials, and configure simulations directly. [CLI reference](docs/AGENT_CLI.md) · [Custom potential example](examples/custom-potential.rs)

**Diagnostic capture limits.** The default Amber `isolated-run --capture-final`
profile supports up to 128 atoms and 10,000 steps. The opt-in
`--experimental-variable-cell-large-smoke` profile permits up to 40,000 atoms,
four steps, and 80,000 atom-steps,
with all three limits enforced together. These limits apply to the capture
profiles. The full-box Phase 3 comparisons used a separate static energy and
force calculation. Recovery of a production trajectory is a Phase 5 deliverable.
[Capture profiles](docs/AGENT_CLI.md#isolated-seeded-md-smoke-attempt) · [SOD3 static comparison procedure](research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/SOLVATED_PANEL.md)

## Architecture

| Component | Responsibility |
| --- | --- |
| `gumol-core` | Systems, topology, units, potentials, and energy and force evaluation |
| `gumol-sim` | Integrators, Monte Carlo moves, minimization, outputs, analysis, and radiation workflows |
| `gumol-input` | TOML configuration, Amber import, and construction of runnable systems |
| `gumol-gpu` | Optional CUDA force provider for supported nonbonded interactions |
| `gumol` | Command-line interface, run records, verification commands, and JSON output |

<details>
<summary>How the membrane benchmark calculates real-space Coulomb forces</summary>

The orthorhombic membrane benchmark uses a GPU kernel for the real-space part
of Ewald/PME. For positions $\mathbf r_i$, charges $q_i$, and box lengths
$\mathbf L$, the kernel takes the nearest periodic image.

$$
\mathbf x_{ij}=\mathbf r_i-\mathbf r_j
  -\mathbf L\operatorname{round}\left((\mathbf r_i-\mathbf r_j)/\mathbf L\right),
\qquad r_{ij}=\lVert\mathbf x_{ij}\rVert .
$$

The division, multiplication, and rounding are componentwise. Let $A_i$ contain
atoms $j\ne i$ with $q_iq_j\ne0$ and
$10^{-24}\le r_{ij}^{2}\le r_c^2$, using the kernel's internal units. Here
$r_c$ is the cutoff, $\alpha$ is the Ewald screening parameter, and
$C=1/(4\pi\epsilon_0)$ is the electrostatic conversion factor. The kernel
computes

$$
U_{\mathrm{real}}=\frac{C}{2}\sum_{i=1}^{N}\sum_{j\in A_i}
q_iq_j\frac{\operatorname{erfc}(\alpha r_{ij})}{r_{ij}},
$$

$$
\mathbf F_{i,\mathrm{real}}=C\sum_{j\in A_i}q_iq_j
\left[
\frac{\operatorname{erfc}(\alpha r_{ij})}{r_{ij}^{3}}
+\frac{2\alpha}{\sqrt{\pi}}
\frac{e^{-\alpha^{2}r_{ij}^{2}}}{r_{ij}^{2}}
\right]\mathbf x_{ij}.
$$

The energy sum visits each pair twice, which accounts for the factor of one
half. The CPU supplies reciprocal-space electrostatics and corrections for
exclusions and special pair scaling. For an unconstrained velocity-Verlet step,
the total force updates velocities and positions according to

$$
\mathbf v_i^{n+1/2}=\mathbf v_i^n+\frac{\Delta t}{2m_i}\mathbf F_i^n,\quad
\mathbf r_i^{n+1}=\mathbf r_i^n+\Delta t\,\mathbf v_i^{n+1/2},\quad
\mathbf v_i^{n+1}=\mathbf v_i^{n+1/2}
+\frac{\Delta t}{2m_i}\mathbf F_i^{n+1}.
$$

The membrane pilot also applies constraints and a thermostat. Its real-space GPU
kernel assigns one thread per atom and loops over all $N$ atoms in each thread.
For the 32,512-atom benchmark, that gives 1,057,030,144 loop iterations per
kernel invocation. Self, charge, and distance checks reduce the number of full
force evaluations. Timings for an entire MD step also include the other force
terms and integration. [GPU kernel](gumol-gpu/src/kernels.rs) · [GPU host code](gumol-gpu/src/coulomb.rs) · [MD integrators](gumol-sim/src/md/integrators.rs)

</details>

## Documentation and contributing

For runnable examples, start with the water, argon cascade, and radiation-report
workflows. For development, the case catalog includes CPU regression suites
and a dedicated GPU suite. A strict GPU check on a CUDA host is
`GUMOL_REQUIRE_GPU=1 cargo test -p gumol --features gpu --test gpu-lj-agreement --release`.
[Workflow guide](docs/GUIDE.md#end-to-end-workflows) · [Test cases](tests/cases/README.md) · [Contribution guide](Contributing.md) · [Documentation index](docs/README.md)

When reporting a problem, include the Gumol version, the command, a minimal
input, and the observed output. [Issue tracker](https://github.com/SampleBias/gumol-rs/issues)

## License and attribution

Gumol is an independent fork of Lumol and retains the original
`Copyright (c) 2015-2017, Lumol's contributors` notice. The BSD 3-Clause
license governs redistribution. Binary release archives include the executable,
`LICENSE`, `AUTHORS`, and this README. [Lumol](https://github.com/lumol-org/lumol) · [License](LICENSE) · [Authors](AUTHORS) · [Release packaging script](scripts/package-release.sh)
