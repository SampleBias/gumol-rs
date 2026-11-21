```
                        _   .-')                           
                       ( '.( OO )_                         
  ,----.    ,--. ,--.   ,--.   ,--.).-'),-----.  ,--.      
 '  .-./-') |  | |  |   |   `.'   |( OO'  .-.  ' |  |.-')  
 |  |_( O- )|  | | .-') |         |/   |  | |  | |  | OO ) 
 |  | .--, \|  |_|( OO )|  |'.'|  |\_) |  |\|  | |  |`-' | 
(|  | '. (_/|  | | `-' /|  |   |  |  \ |  | |  |(|  '---.' 
 |  '--'  |('  '-'(_.-' |  |   |  |   `'  '-'  ' |      |  
  `------'   `-----'    `--'   `--'     `-----'  `------'  
```

# Gumol — Radiation-environment molecular dynamics engine

**Gumol** is a **molecular dynamics (MD) simulation engine** with a **radiation-environment layer**: ion tracks, space-radiation spectra, collision cascades, water radiolysis, and radical kinetics. You bring **standard structural inputs** (PDB, XYZ, and other formats via [Chemfiles](http://chemfiles.org/)) and your own force-field setup—the engine stays **general**; proteins, biomolecules, or materials are **your systems**, not a single hard-coded target.

Gumol is an **independent, GPU-accelerated fork** of the
[Lumol](https://github.com/lumol-org/lumol) molecular simulation engine, with
additional radiation-environment features. Gumol is not affiliated with or
endorsed by the original Lumol project or its contributors. Lumol is used under
the BSD-3-Clause license.

---

## Project status

Gumol is a research and development project, currently at version **0.1.0**.
The simulation engine and analysis tools are usable for configured test and
exploratory workflows. The planned SOD3/CXCR4 study is **not ready for
production simulations or candidate ranking**.

- **Foundation:** CPU molecular dynamics, optional GPU acceleration,
  radiation models, and a non-interactive CLI for simulations and automation.
- **Engine validation (Phase 2):** Full POPC and exploratory WALP23/POPC
  systems have passed static CPU and GPU force comparisons with reference
  engines. Short water trajectories and pressure checks also provide useful
  evidence. Longer pressure-coupled trajectories, membrane behavior and
  production settings still need validation.
- **SOD3 models (Phase 3).** Development closed with four glycosylated, solvated
  Amber tetramers for reduced-state static comparisons. The study gate remains
  no-go on zinc forces. [Closeout and deferred validation](docs/study-readiness/phase-03-sod3-models.md)
- **Analysis and study runs:** Small controlled Amber runs can record and check
  trajectories and analyze selected atoms. That diagnostic capture is limited
  to 128 atoms and is not a production study runner. No production study
  results or candidate rankings are available.

Radiation models are exploratory and need application-specific validation.
See the [study readiness plan](docs/study-readiness/README.md),
[Phase 2 remaining work](docs/study-readiness/phase-02-remaining-work.md),
[validation guide](doc/VALIDATION.md), [study decisions](docs/STUDY_DECISION_RECORD.md)
and [open research gates](docs/FINAL_PUSH_GATE_LEDGER.md) for details.

---

## Purpose & scope

| **Core engine** | Classical MD (NVE/NVT/NPT, MC, minimization), GPU-accelerated non-bonded forces, neighbor lists, robust numerics. |
| **Radiation layer** | PKA/cascade workflows, Bethe–Bloch-style tracks, space environments (GCR, SPE, etc.), radiolysis and radical pools, optional coupling to MD. |
| **Inputs** | Load systems from **PDB / XYZ / Trajectory** files; configure interactions via TOML or the Rust API. |
| **Use cases** | Radiation effects in **materials**; **in silico** stress tests for **engineered biomolecules** (synthetic biology, radiobiology hypotheses) when you parameterize and validate against experiment. |

Gumol does **not** replace wet-lab validation. It helps you **explore mechanisms and prioritize designs** under a **radiation-aware** simulation stack.

---

## Overview

Gumol extends Lumol with:

- **Structural flexibility** — Same workflow as Lumol: build or load a `System` from files, set potentials, run MD or specialized radiation drivers.
- **Radiation physics** — Tracks, environments, cascades, and simplified radiochemistry for coupling to molecular systems.
- **Performance** — Hybrid CPU/GPU paths, cell-linked neighbor lists, force capping for stiff collision regimes.

---

## Key features

### Molecular dynamics & I/O

- **Standard structures** — PDB, XYZ, and other Chemfiles-supported formats (`System::from_file`, input TOML).
- **Full Lumol-style physics** — Pair potentials (LJ, Buckingham, Mie, Morse, ZBL, splines), bonded terms, Ewald/Wolf electrostatics (CPU), periodic boundaries.
- **Hybrid CPU/GPU** — Optional CUDA kernels for supported pair forces and real-space Wolf/Ewald/PME Coulomb; bonded terms and reciprocal-space electrostatics remain on the CPU.
- **Cell-linked neighbor lists** — Available for supported force, energy, and virial paths.
- **Force capping** — Stability during violent collision / cascade dynamics (TOML `[force_capping]` or Rust API).

### Radiation environment

- **Collision cascades** — PKA injection, electronic stopping, adaptive timestep, Wigner–Seitz–style damage analysis in crystalline-like systems.
- **Particle tracks** — Bethe–Bloch-style deposition, multiple particle types, track generation through a simulation box.
- **Space environments** — GCR / SPE / trapped-belt / Mars-surface style presets; sampling and dose-rate estimates.
- **Water radiolysis & radicals** — G-value–based yields, spatial radical inventory, bulk scavenging kinetics (e.g. superoxide removal).
- **Agent tools** — `gumol dose` computes dose from a spectrum and stopping-power table; `gumol ionize` reports direct ionization assignments separately from indirect radiolysis yields.

---

## Hardware requirements

- **GPU (optional)**: NVIDIA GPU with CUDA (Pascal 6.1+) and a compatible driver and CUDA toolkit 11.0+.
- **CPU / RAM**: Multi-core recommended; 8 GB+ for large systems.

---

## Architecture

- **GPU path**: Supported pair forces and real-space Coulomb calculations.
- **CPU path**: Integrators, bonded terms, reciprocal-space electrostatics, and unsupported GPU cases.

### Workspace crates

| Crate | Role |
|-------|------|
| `gumol-core` | Types, energy, forces, neighbor lists, units, `System` |
| `gumol-sim` | MD, MC, minimization, **radiation** submodule (cascade, tracks, environment, radicals) |
| `gumol-input` | TOML-driven simulations |
| `gumol-gpu` | CUDA acceleration, profiles, memory |

---

## How the membrane force calculation works

In a molecular dynamics simulation, the program repeatedly calculates forces on
atoms and uses those forces to move them forward by a small time step. One part
of that work is the electric interaction between charged atoms. The following
equations describe the GPU **real-space Ewald/PME Coulomb kernel** used for the
orthorhombic membrane benchmark, rather than every force in the simulation.

For atom positions $\mathbf r_i$, charges $q_i$, and box lengths $\mathbf L$,
the kernel uses the nearest periodic image:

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

The factor of one half in the energy accounts for visiting each pair in both
directions. Away from the cutoff and excluded zero-distance region, differentiating
the energy with respect to $\mathbf r_i$ and reversing the sign gives the force
above. This describes the uncorrected GPU real-space contribution: the CPU adds
reciprocal-space electrostatics and corrections for exclusions and special pair
scaling, along with other applicable forces.

For an unconstrained velocity-Verlet step, the resulting total force moves each
atom according to

$$
\mathbf v_i^{n+1/2}=\mathbf v_i^n+\frac{\Delta t}{2m_i}\mathbf F_i^n,\quad
\mathbf r_i^{n+1}=\mathbf r_i^n+\Delta t\,\mathbf v_i^{n+1/2},\quad
\mathbf v_i^{n+1}=\mathbf v_i^{n+1/2}
+\frac{\Delta t}{2m_i}\mathbf F_i^{n+1}.
$$

The membrane configuration also applies bond constraints and a thermostat, so
these three equations alone do not describe its complete step.

### Why this kernel does substantial work

The [kernel](gumol-gpu/src/kernels.rs) assigns one thread to each atom and loops
over all $N$ atoms in each thread. Therefore the source-level loop has exactly
$N^2$ iterations, including $N$ self checks; $N(N-1)$ directed candidates remain
after those self checks. Charge and distance checks skip many candidates before
the full force calculation. This establishes $\Theta(N^2)$ loop work for this
kernel; doubling $N$ quadruples its loop count, though GPU parallelism and other
parts of the simulation affect elapsed time.

For the prepared membrane's $N=32{,}512$ atoms, that is 1,057,030,144 loop
iterations and 1,056,997,632 directed candidates per kernel invocation, not
that many full force evaluations. The [GPU host code](gumol-gpu/src/coulomb.rs)
and [integrator](gumol-sim/src/md/integrators.rs) show how this contribution
fits into the simulation. The equations and work count establish what this
implementation computes and how this loop scales; they do not by themselves
prove physical accuracy, identify the measured runtime bottleneck, or establish
the cost of a long membrane simulation. Those require validation and benchmarks.

---

## Installation

Clone the repository and build from its **root** (the folder may be named `gumol-rs`, `gumol`, or whatever you chose when cloning):

```bash
git clone https://github.com/SampleBias/gumol-rs.git
cd gumol-rs
cargo build --release
```

The CLI binary is **`./target/release/gumol`** (relative to that root).

**Optional — CUDA / GPU:** you need an NVIDIA GPU, a working driver, and a compatible CUDA toolkit (see [Hardware requirements](#hardware-requirements)). Then:

```bash
cargo build --release --features gpu
```

If you use **[mise](https://mise.jdx.dev/)** and see `mise.toml` “not trusted” errors when entering this directory, run once: `mise trust` (see [`mise trust`](https://mise.jdx.dev/cli/trust.html)).

Chemfiles (used for PDB/XYZ I/O) may require **CMake** on your system when building dependencies.

---

## How to run

### 1. Run a simulation (CLI)

Pass a **TOML input file** to run a simulation. From the repository root, after `cargo build --release`:

| Goal | Command |
|------|--------|
| **CPU only** (default) | `./target/release/gumol your_simulation.toml` |
| **Request GPU** for non-bonded pair forces | `./target/release/gumol --gpu your_simulation.toml` |

Notes:

- **`--gpu`** only has an effect if you built with `--features gpu`. Otherwise the binary warns and runs on CPU.
- If CUDA or a compatible GPU path is unavailable, Gumol can fall back to CPU. Use `--require-gpu` or `--require-gpu-coulomb` when actual device execution is required.

### Agent and automation CLI

Gumol has a backward-compatible, non-interactive interface for coding agents,
workflow runners, and shell automation:

```bash
# Validate configuration and referenced inputs without running or creating outputs
gumol --validate --output-format json simulation.toml

# Run a cheap smoke test without editing the TOML
gumol --steps 1 --no-radiation --output-format json simulation.toml

# Check the bundled dose reference and validate a PDB
gumol dose compare --output-format json
gumol pdb validate --output-format json structure.pdb
```

With `--output-format json`, stdout contains exactly one versioned JSON status
object; diagnostics and logs go to stderr. Automation should use the process
exit code for control flow and parse stdout for details. See
[Agent CLI contract](docs/AGENT_CLI.md) for fields, exit codes, GPU counters,
and `pdb`, `cmap`, `dose`, and `ionize` examples.

To run without `./target/release/`, install the binary on your PATH, for example:

```bash
cargo install --path . --locked
gumol your_simulation.toml
```

### 2. Run the test suite (developers / CI)

From the same repository root:

```bash
cargo test -p gumol-core --lib
cargo test -p gumol-sim --lib
cargo test -p gumol-input
cargo test -p gumol --test agent-cli
cargo test -p gumol --tests --release
```

Optional — **GPU vs CPU force regression** (requires a CUDA toolkit to build;
without a device, execution may skip unless strict mode is set). Once CUDA
initializes, kernel/compilation errors always fail:

```bash
GUMOL_REQUIRE_GPU=1 cargo test -p gumol --features gpu --test gpu-lj-agreement --release
```

Formatting and Clippy (see [Contributing.md](Contributing.md) for nightly `rustfmt`):

```bash
cargo clippy --workspace --exclude gumol-gpu --lib --bins
cargo fmt --check    # often requires: cargo +nightly fmt --check
```

### GPU profile (Rust API)

```rust
use gumol_gpu::{GpuAccelerator, GpuForceProvider};

let accelerator = GpuAccelerator::new()?; // detect the actual device architecture
system.set_force_provider(std::sync::Arc::new(GpuForceProvider::new(accelerator)));
```

Use `--require-gpu` to require GPU pair-force execution and
`--require-gpu-coulomb` to require a real-space Coulomb kernel. Simulation JSON
schema 3 reports actual GPU calls and fallbacks; see the [CLI contract](docs/AGENT_CLI.md).
See [performance validation and the RunPod pilot](docs/BENCHMARKS.md) for the
benchmark matrix, current limitations, and cloud budget safeguards.

---

## Quick start (library)

### Library — load a structure, run MD

```rust
use gumol_core::*;
use gumol_sim::*;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // PDB, XYZ, etc. (Chemfiles) — use a parameterized system
    let mut system = System::from_file("structure.pdb")?;

    let mut simulation = MolecularDynamics::new(
        VelocityVerlet::new(1.0),
        BerendsenThermostat::new(300.0, 100.0),
    );
    simulation.run(&mut system, 10000)?;
    Ok(())
}
```

Radiation workflows (cascades, tracks, radicals) live under `gumol_sim::radiation` and compose with your `System` as you set potentials and geometry.

### PDB trajectory output (radiation workflows)

The `PDBOutput` writer in [`gumol-sim/src/output/pdb.rs`](gumol-sim/src/output/pdb.rs) exports trajectories with radiation-oriented metadata:

- **REMARK records** — simulation type, beam energy (MeV), beam type (proton, alpha, etc.)
- **Damage tracking** — mark affected atom indices; written into REMARKS
- **Optional columns** — force magnitude (occupancy), per-atom energy (B-factor)

```rust
use gumol_sim::output::PDBOutput;

let mut pdb = PDBOutput::new("cascade.pdb")?;
pdb.set_simulation_type("radiation_damage");
pdb.set_beam_energy(10.0);
pdb.set_beam_type("proton");
pdb.set_damaged_atoms(&[42, 43]);

// Each MD/cascade step:
pdb.write(&system)?;
```

PDB output is available through the **Rust API** and via TOML `outputs = [{type = "PDB", ...}]` on cascade and MD runs — see [docs/GUIDE.md](docs/GUIDE.md#end-to-end-workflows).

### Force capping

Force capping limits maximum force magnitude during violent events (cascades, PKA impacts). Enable it in TOML:

```toml
[force_capping]
enabled = true
max_force = "500 kJ/mol/nm"
```

See [`examples/water_md_force_cap.toml`](examples/water_md_force_cap.toml) and [docs/GUIDE.md](docs/GUIDE.md#tier-1--small-molecule-md-with-force-capping) (Tier 1). The Rust API remains available via `System::set_force_capping` — [`examples/force_capping.rs`](examples/force_capping.rs).

### Examples

Three documented end-to-end workflows (TOML in, metrics/trajectories out) live in **[docs/GUIDE.md](docs/GUIDE.md#end-to-end-workflows)**:

| Tier | Workflow | Command |
|------|----------|---------|
| 1 | Small molecule MD + force capping | `./target/release/gumol examples/water_md_force_cap.toml` |
| 2 | Material cascade (PKA + damage) | `./target/release/gumol examples/cascade_argon.toml` |
| 3 | PDB + radiation environment report | `./target/release/gumol examples/protein_radiation_report.toml` |

Rust API examples: `cargo run --example force_capping --release`, `cargo run --example pdb_output --release`. Tutorials: `cargo run --manifest-path tutorials/potential/Cargo.toml --release`, `cargo run --manifest-path tutorials/radiation/Cargo.toml --release`.


### Validation and limitations

Radiation presets, radiolysis, direct ionization, and cascades are exploratory
and require appropriate material-specific validation. The dose tool's
`reference-checked` label refers to its pinned table and comparison fixture,
not external certification. Wigner–Seitz damage distances are measured to the
nearest reference site, not an atom's original position. See
[doc/VALIDATION.md](doc/VALIDATION.md) for validation and limitations.

Run the damage-analysis scaling benchmark with `cargo bench --bench radiation`.

---

## Contributing

Contributions welcome. Start with [docs/GUIDE.md](docs/GUIDE.md#contributor-guide) (crate map, build/test, branch naming). High-value directions:

- **Validation** — Cascades vs literature; GPU vs CPU agreement; track/LET sanity checks.
- **Radiation + biomolecule examples** — Well-parameterized PDB workflows, documented limitations.
- **GPU / performance** — Kernels, scaling, benchmarks.
- **Radiation physics** — Clearer coupling between tracks, radicals, and MD timesteps.

Open an issue before large architectural changes.

---

## Documentation

- Site: https://samplebias.github.io/gumol-rs  
- User manual, input reference, API docs
- [docs/README.md](docs/README.md) — documentation index
- [docs/GUIDE.md](docs/GUIDE.md) — workflows, contributor guide, benchmarks
- [docs/AGENT_CLI.md](docs/AGENT_CLI.md) — command-line and automation contract
- [tests/cases/README.md](tests/cases/README.md) — runnable study cases and coverage map
- [dev_archive](dev_archive/README.md) — historical plans, handoffs and requirements

---

## License

Gumol is distributed under the [BSD 3-Clause License](LICENSE). The repository
retains the original `Copyright (c) 2015-2017, Lumol's contributors` notice and
the license's redistribution conditions and disclaimer. See [AUTHORS](AUTHORS)
for the contributor list.

Official binary releases are distributed as archives containing the `gumol`
executable together with `LICENSE`, `AUTHORS`, and this README. Maintainers can
create the same compliant archive locally with:

```bash
scripts/package-release.sh
```

Pushing a version tag such as `v0.1.0` runs the release workflow and attaches
the resulting archive to the corresponding GitHub release. Do not distribute
the bare executable without its accompanying license materials.

## Acknowledgments

Thanks to the Lumol contributors for the original implementation and
foundation. References to Lumol describe Gumol's technical origins and do not
imply affiliation with or endorsement by Lumol or its contributors.

## Contact

- **Issues**: https://github.com/SampleBias/gumol-rs/issues  
- **Discussions**: https://github.com/SampleBias/gumol-rs/discussions
