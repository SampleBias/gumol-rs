# End-to-end workflows

This guide walks through three **TOML-driven** workflows from structure file to metrics. Each tier adds complexity; start with Tier 1 and move up when your force field and validation goals are clear.

For what is **regression-tested in CI** versus **exploratory**, see [doc/VALIDATION.md](../doc/VALIDATION.md).

| Tier | System | Input | Primary output |
|------|--------|-------|----------------|
| 1 | Small molecule (water) | `examples/water_md_force_cap.toml` | Stable NVE/NVT MD with force capping |
| 2 | Crystalline / material (argon cluster) | `examples/cascade_argon.toml` | PKA cascade, damage tally, optional PDB trajectory |
| 3 | Biomolecule-like PDB + radiation report | `examples/protein_radiation_report.toml` | Environment/track report + short MD |

---

## Prerequisites

From the repository root:

```bash
cargo build --release
```

Optional GPU (CUDA required):

```bash
cargo build --release --features gpu
```

All commands below assume `./target/release/gumol` unless you installed the binary on your `PATH`.

---

## Tier 1 — Small molecule MD with force capping

**Goal:** Run a short MD trajectory on a flexible water molecule with Wolf electrostatics and **TOML-configured force capping** to limit force spikes during stiff interactions.

**Validation status:** Water Wolf electrostatics and NVE drift are **regression-tested** (`tests/md-water.rs`). Force capping from TOML is covered by `cargo test -p gumol-input` fixtures; this example is an **exploratory smoke run** (≤100 steps).

### Files

- Input: [`examples/water_md_force_cap.toml`](../examples/water_md_force_cap.toml)
- Structure: [`examples/data/water_small.pdb`](../examples/data/water_small.pdb)
- Potentials: [`examples/data/water_wolf.toml`](../examples/data/water_wolf.toml)

### Run

```bash
./target/release/gumol examples/water_md_force_cap.toml
```

### Key TOML sections

```toml
[force_capping]
enabled = true
max_force = "500 kJ/mol/nm"
```

Force capping applies before the MD propagator runs. Tune `max_force` if you see instability (lower) or over-damping (raise).

### Expected output

- Log lines showing MD progress for 100 steps
- No crash; energy remains finite
- Output files (if configured) are written relative to your **current working directory** (repo root when using the commands above)

---

## Tier 2 — Collision cascade on a material system

**Goal:** Inject a primary knock-on atom (PKA) into a small argon cluster, run the **Cascade** propagator, and inspect damage metrics and optional PDB frames.

**Validation status:** Cascade end-to-end via TOML is **regression-tested** (`tests/cascade-smoke.rs`, `cargo test -p gumol-input`). Damage counts depend on force field and thresholds — treat absolute numbers as **exploratory** unless you validate against literature for your material.

### Files

- Input: [`examples/cascade_argon.toml`](../examples/cascade_argon.toml)
- Structure: [`examples/data/argon_crystal.xyz`](../examples/data/argon_crystal.xyz)
- Reference (repo root): [`cascade.toml`](../cascade.toml) (CO₂ molecule variant from Dev 07)

### Run

```bash
./target/release/gumol examples/cascade_argon.toml
```

With GPU pair forces (optional):

```bash
./target/release/gumol --gpu examples/cascade_argon.toml
```

### Expected output

- Log lines for cascade phases (PKA injection, ballistic propagation, relaxation)
- **`cascade_argon_out.pdb`** in the working directory — trajectory frames at `output_frequency`
- Console / log summary of damage analysis (displacement-based defect tally)

### Key TOML sections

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

Reduce `max_cascade_steps` for faster smoke tests; increase for production studies.

---

## Tier 3 — PDB structure + radiation environment report

**Goal:** Load a PDB box (27-molecule f-SPC water used as a **biomolecule-like** regression fixture), print a **Mars-surface-style radiation environment report** and sampled tracks, then run a short MD segment.

**Limitations (read before interpreting results):**

- The bundled structure is **water**, not a folded protein. Replace the PDB and potentials with a **validated biomolecular force field** for real protein studies.
- **Cascade on proteins** is not demonstrated here. PKA cascades need validated repulsive/stopping parameters for each element; default presets target crystalline / elemental systems.
- Space radiation presets and dose rates are **exploratory schematics**, not mission dosimetry — see [doc/VALIDATION.md](../doc/VALIDATION.md).
- `[radiation]` runs a **pre-MD report** (environment summary + deterministic track sampling). It does not replace full cascade or track-deposition coupling.

**Validation status:** `[radiation]` parsing and enabled report are **regression-tested** (`tests/radiation-smoke.rs`). The combined PDB + MD path is an **exploratory workflow example**.

### Files

- Input: [`examples/protein_radiation_report.toml`](../examples/protein_radiation_report.toml)
- Structure: [`tests/data/md-water/small.pdb`](../tests/data/md-water/small.pdb) (shared CI fixture)
- Potentials: [`tests/data/md-water/wolf.toml`](../tests/data/md-water/wolf.toml)

### Run

```bash
./target/release/gumol examples/protein_radiation_report.toml
```

### Expected output

- **Radiation report** on stdout / log: environment label, component summary, dose-rate estimate, sampled track events
- **`protein_radiation_out.pdb`** in the working directory — MD trajectory with standard PDB records (100 steps, output every 50)
- For radiation-oriented REMARK metadata (beam type, damaged atom indices), use the Rust `PDBOutput` API — see [README.md](../README.md) → PDB trajectory output

### Key TOML sections

```toml
[radiation]
enabled = true
environment = "mars_surface"
sample_events = 4
seed = 42
cell_length = 28.0
```

Other presets: `deep_space_gcr`, `leo_trapped`, `solar_maximum` (see `gumol_sim::radiation`).

---

## Rust API examples

TOML workflows above use the CLI. For programmatic control (custom potentials, GPU setup, PDB REMARK metadata):

| Example | Command |
|---------|---------|
| Force capping | `cargo run --example force_capping --release` |
| PDB output + radiation metadata | `cargo run --example pdb_output --release` |
| Custom potential tutorial | `cargo run --manifest-path tutorials/potential/Cargo.toml --release` |
| Radiation workflow pointer | `cargo run --manifest-path tutorials/radiation/Cargo.toml --release` |

---

## Quick validation checklist

After any workflow run:

1. Exit code `0`
2. Log shows simulation start/end timestamps
3. Output files exist when configured in `[[simulations]] outputs`
4. For cascades, `system.step` advances and damage tally is printed

For CI-parity checks locally:

```bash
cargo test -p gumol-input
cargo test -p gumol --tests cascade-smoke radiation-smoke --release
```

See [doc/VALIDATION.md](../doc/VALIDATION.md) for the full regression vs exploratory split.
