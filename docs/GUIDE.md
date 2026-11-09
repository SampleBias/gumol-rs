# Gumol guide

Workflows, contributor onboarding, and performance baselines for Gumol-rs.

**Validation split:** see [doc/VALIDATION.md](../doc/VALIDATION.md) for regression-tested vs exploratory behavior.

---

## End-to-end workflows

Three **TOML-driven** workflows from structure file to metrics. Start with Tier 1 and move up when your force field and validation goals are clear.

| Tier | System | Input | Primary output |
|------|--------|-------|----------------|
| 1 | Small molecule (water) | `examples/water_md_force_cap.toml` | Stable NVE/NVT MD with force capping |
| 2 | Crystalline / material (argon cluster) | `examples/cascade_argon.toml` | PKA cascade, damage tally, optional PDB trajectory |
| 3 | Biomolecule-like PDB + radiation report | `examples/protein_radiation_report.toml` | Environment/track report + short MD |

### Prerequisites

```bash
cargo build --release
# optional GPU:
cargo build --release --features gpu
```

Commands below use `./target/release/gumol` unless the binary is on your `PATH`.

### Chemfiles velocity units

Chemfiles represents velocities in Å/ps; Gumol uses Å/fs. The trajectory
interface converts between them when reading and writing velocity-bearing
formats such as GRO. Earlier Gumol versions omitted this conversion: imported
Chemfiles velocities were 1,000 times too large, and exported velocities were
1,000 times too small in Chemfiles units. Review previous results and any
velocity files produced by those versions before reuse; no automatic migration
can identify their origin. This correction does not change the separate Amber
restart reader or files that contain no velocities. Explicit velocity
initialization still replaces velocities read from a structure file.

See the [Chemfiles 0.10.4 unit documentation](https://chemfiles.org/chemfiles/0.10.4/overview.html#units).

### Amber PME mesh spacing

Amber topologies can set the PME grid target spacing explicitly. Build with
`cargo build --release --features pme` and add these fields to a `[[systems]]`
table containing `amber_prmtop` and `amber_inpcrd`. This example illustrates
the configuration syntax; it is not a validated scientific profile:

```toml
amber_cutoff = "10 A"
amber_coulomb = "pme"
amber_ewald_accuracy = 1e-7
amber_pme_spacing = "0.5 A"
amber_pme_order = 6
```

The default spacing is 1 Å and the interpolation order is 4. An explicit
`amber_pme_order` accepts even integers from 2 through 8 and requires the PME
solver. The requested
spacing is a target: grid dimensions are rounded to FFT-friendly sizes. The
accuracy value controls the Ewald splitting estimate; it is not a guarantee of
the PME mesh error. Check convergence of both settings for the system being
studied. In the Rust API the corresponding `AmberOptions` field is
`pme_spacing`, in Å; struct literals must include it or use `..Default::default()`.
Use `read_amber_with_pme_order` for an explicit Rust API override. The
version-1 verified Amber recovery recipe continues to use order 4 and does not
record this override; controlled diagnostics reject the new TOML field. The
order-6 comparison in the study-readiness work used an experimental solver
and does not establish that an order or spacing is production-ready.
In a later [repository PME comparison](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/PME_CONFIGURED_ROOT_RESULT.md),
order 6 and 0.5 Å spacing failed the force and energy limits at requested
accuracy `1e-5` on three related POPC snapshots. Tighter requested values
passed those specific checks, which do not validate production use.

### Optional Amber dispersion correction

Amber systems can explicitly enable Gumol's existing homogeneous
Lennard-Jones energy and virial tail approximation:

```toml
amber_dispersion_correction = true
```

The default is `false`; this option requires a periodic cell. The approximation
uses all ordered atom-type counts, including self and excluded pairs, and
assumes uniform density outside the cutoff. Other engines may use different
pair-counting and pressure conventions. In particular, the virial correction
is not simply the volume derivative of Gumol's reported tail energy. Treat
this as an explicit modeling choice and validate pressure, constraints and
membrane observables for the target system before any pressure-coupled
production run. A constrained-dimer diagnostic also exposes a missing
constraint-virial contribution to pressure; this option does not fix it. Do not
use constrained pressure-coupled dynamics for the SOD3/CXCR4 study until that
gate is resolved. The diagnostics are in
`research-results/20261030-sod3-cxcr4/gates/20261105/dispersion/README.md`.

Inputs that combine a Berendsen barostat with `constraints = "hydrogen-bonds"`
are rejected because their pressure omits the constraint virial. To reproduce
the known defect in a diagnostic only, set
`allow_uncorrected_constraint_pressure = true` in the integrator table. This
explicit override does not correct the pressure and must not be used for
production equilibration. The Rust barostat API logs a warning when this
constraint policy is selected. Reported pressure and stress also omit the
constraint contribution in constrained fixed-volume runs, even though those
runs do not use pressure for cell scaling.

For reference experiments, `AnisoBerendsenBarostat` accepts
`coupling = "semi-isotropic", scaling = "reference-linear"`. Its barostat
`timestep` is a coupling time measured in MD steps. This opt-in linear scale
matches the first scale in a small force-free GROMACS comparison; it does not
fix the pressure time level or constraint virial and is not validated for
production. Omitting `scaling` retains the historical behavior. See
[the scaling audit](BERENDSEN_SCALING_AUDIT.md).

### Tier 1 — Small molecule MD with force capping

**Goal:** Short MD on flexible water with Wolf electrostatics and TOML force capping.

**Validation:** Water Wolf + NVE drift are regression-tested (`tests/md-water.rs`). Force capping TOML is covered by `cargo test -p gumol-input`; this example is an exploratory smoke run (≤100 steps).

**Files:** `examples/water_md_force_cap.toml`, `examples/data/water_small.pdb`, `examples/data/water_wolf.toml`

```bash
./target/release/gumol examples/water_md_force_cap.toml
```

```toml
[force_capping]
enabled = true
max_force = "500 kJ/mol/nm"
```

### Tier 2 — Collision cascade on a material system

**Goal:** PKA injection into an argon cluster via the `Cascade` propagator.

**Validation:** Regression-tested (`tests/cascade-smoke.rs`, `cargo test -p gumol-input`). Damage counts are exploratory unless validated for your material.

**Files:** `examples/cascade_argon.toml`, `examples/data/argon_crystal.xyz`, `cascade.toml` (CO₂ variant)

```bash
./target/release/gumol examples/cascade_argon.toml
./target/release/gumol --gpu examples/cascade_argon.toml   # optional
```

```toml
[simulations.propagator]
type = "Cascade"

[cascade]
pka_atom_index = 0
pka_energy = "200 eV"
pka_direction = [1.0, 0.0, 0.0]
max_cascade_steps = 50
damage_threshold = 0.5

[force_capping]
enabled = true
max_force = "500 kJ/mol/nm"
```

### Tier 3 — PDB + radiation environment report

**Goal:** Load a PDB box, print a Mars-surface-style radiation report, run short MD.

**Limitations:** Bundled structure is water (not a folded protein). Radiation presets are exploratory schematics, not mission dosimetry. `[radiation]` is a pre-MD report, not full cascade coupling.

**Validation:** `[radiation]` parsing and report are regression-tested (`tests/radiation-smoke.rs`).

**Files:** `examples/protein_radiation_report.toml`, `tests/data/md-water/small.pdb`, `tests/data/md-water/wolf.toml`

```bash
./target/release/gumol examples/protein_radiation_report.toml
```

```toml
[radiation]
enabled = true
environment = "mars_surface"
sample_events = 4
seed = 42
cell_length = 28.0
```

Other presets: `deep_space_gcr`, `leo_trapped`, `solar_maximum`.

### Rust API examples

| Example | Command |
|---------|---------|
| Force capping | `cargo run --example force_capping --release` |
| PDB output + radiation metadata | `cargo run --example pdb_output --release` |
| Custom potential | `cargo run --manifest-path tutorials/potential/Cargo.toml --release` |
| Radiation pointer | `cargo run --manifest-path tutorials/radiation/Cargo.toml --release` |

### Workflow checklist

1. Exit code `0`
2. Log shows simulation start/end
3. Configured output files exist
4. For cascades, damage tally is printed

CI-parity locally:

```bash
cargo test -p gumol-input
cargo test -p gumol --tests cascade-smoke radiation-smoke --release
```

---

## Contributor guide

### Workspace crates

| Crate | Path | Role |
|-------|------|------|
| `gumol-core` | `gumol-core/` | Types, `System`, energies, forces, neighbor lists, Ewald/Wolf |
| `gumol-sim` | `gumol-sim/` | MD/MC/min, thermostats, output, **radiation** |
| `gumol-input` | `gumol-input/` | TOML parsing and simulation dispatch |
| `gumol-gpu` | `gumol-gpu/` | CUDA pair-force kernels (`gpu` feature) |
| `gumol` | `src/` | CLI (`gumol simulation.toml`, `--gpu`) |

Key integration points:

- **Electrostatics:** `gumol-core/src/energy/global/{ewald,wolf}.rs`
- **Neighbor lists:** `gumol-core/src/sys/neighbor.rs`
- **Force capping:** `gumol-core/src/force_cap/` and `[force_capping]` TOML
- **PDB output:** `gumol-sim/src/output/pdb.rs`
- **Radiation / cascade TOML:** `gumol-sim/src/radiation/`, `gumol-sim/src/radiation/TOML_FIELDS.md`

### Build and test

```bash
cargo build --release
cargo test -p gumol-core --lib
cargo test -p gumol-gpu --lib
cargo test -p gumol-sim --lib
cargo test -p gumol-input
cargo test -p gumol --tests --release
cargo clippy --workspace --lib --bins
cargo +nightly fmt --check
```

Optional GPU agreement (skips without CUDA):

```bash
cargo test -p gumol --features gpu --test gpu-lj-agreement --release
```

Full PR checklist: [Contributing.md](../Contributing.md).

### Branch naming

```text
dev/NN-short-description
```

Examples: `dev/03-ewald-neighbor-list`, `dev/07-cascade-toml`. See [tasks/PRD.md](../dev_archive/tasks/PRD.md) for v0.2.0 history.

### Thermostat status

The `BerendsenThermostat` rustdoc still says CSVR is unimplemented — **stale**.

| Thermostat | Status | TOML `type` |
|------------|--------|-------------|
| Berendsen | Implemented | `"Berendsen"` |
| Rescale | Implemented | `"Rescale"` |
| CSVR | Implemented | `"CSVR"` |
| Nosé–Hoover | Not implemented | — |

CSVR accepts an optional non-negative integer seed, for example
`thermostat = {type = "CSVR", temperature = "310.15 K", timestep = 500, seed = 101}`.
Record a distinct thermostat seed for each replica in addition to its velocity
seed. Omitting the thermostat seed retains the historical fixed random stream.
This seed initializes a run; it does not provide checkpoint or restart state.

### Further reading

| Document | Purpose |
|----------|---------|
| [Archived roadmap](../dev_archive/docs/ROADMAP.md) | Historical electrostatics / GPU / radiation backlog |
| [Archived PRD](../dev_archive/tasks/PRD.md) | v0.2.0 goals and acceptance |
| [doc/VALIDATION.md](../doc/VALIDATION.md) | CI regression scope |
| [gumol-gpu/README.md](../gumol-gpu/README.md) | GPU scope and profiles |

---

## Performance benchmarks

Criterion benches live under `benches/`. Run in **release** on a quiet machine.

### Hardware baseline (2026-07-02)

| Component | Value |
|-----------|-------|
| CPU | Intel Core i7-6700 @ 3.40 GHz (4 cores / 8 threads) |
| RAM | 16 GiB |
| GPU | NVIDIA GeForce GTX 1050 Ti (4 GiB) — optional |
| OS | Linux 7.0.9-arch2-1 |
| Rust | 1.93.1 (stable) |

Re-run on the same hardware should agree within **±10%**.

### Commands

```bash
cargo bench
cargo bench --bench argon
cargo bench --bench water
cargo bench --bench nacl
cargo bench --bench propane
cargo bench --bench scaling
cargo bench --features gpu --bench gpu_lj
```

Filter one case: `cargo bench --bench scaling -- scaling::lj::force/neighbor_list/5000`

HTML reports: `target/criterion/`.

### Baseline medians

**Argon (300 atoms, LJ):** energy 368 µs, force 427 µs, atomic virial 510 µs.

**Water (100 mol, Ewald α=8 Å):** ewald force 711 µs; wolf force 159 µs.

**NaCl (216 atoms):** ewald force 649 µs; wolf force 119 µs.

**Propane (bonded + LJ):** force 402 µs.

### Scaling (`benches/scaling.rs`, N = 500–10000)

**LJ forces — naive vs neighbor list:**

| N | naive | NL | speedup |
|---|-------|-----|---------|
| 500 | 897 µs | 239 µs | 3.8× |
| 2000 | 12.4 ms | 1.52 ms | 8.1× |
| 5000 | 73.2 ms | 3.04 ms | 24× |
| 10000 | 294 ms | 6.30 ms | 47× |

**Ewald real-space — direct vs NL (rc=8 Å):**

| N | direct | NL | speedup |
|---|--------|-----|---------|
| 500 | 964 µs | 1.90 ms | direct wins |
| 2000 | 15.0 ms | 6.82 ms | 2.2× |
| 5000 | 69.1 ms | 12.5 ms | 5.5× |
| 10000 | 268 ms | 28.0 ms | 9.6× |

**Wolf forces — direct vs cell list (rc=9 Å):** crossover near N=2000; 7.4× at 10000.

### CI and releases

Benchmarks are **not** in CI. Before a performance release:

1. Run `cargo bench` on dedicated hardware; note CPU/Rust version if numbers shift.
2. Investigate regressions >10% on same hardware.
3. Re-run `cargo bench --bench scaling` after NL/Ewald/Wolf changes and update tables above.
4. Confirm `cargo test --workspace` passes.

Criterion settings: argon/water/nacl/propane — 100 samples / 5 s; scaling — 20 / 3 s; gpu_lj — 15 samples.
