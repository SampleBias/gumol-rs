# Advanced radiation parameters

Phases 1 through 5 of the advanced radiation work are implemented. Their
original phase specifications are retained in the development archive. The
CLI contract and code describe current behavior; the archived plans do not
change runtime behavior.

The module stays inside this repository. The viewer stays the separate
[gumol-viz-engine](https://github.com/SampleBias/gumol-viz-engine) repository
(`gumol-viz`). The file contract between them is
[viz-contract.md](./viz-contract.md).

## What this module adds

The shipped radiation layer can load a structure through Chemfiles, run a
cascade or a short MD job, sample an exploratory track, and estimate a
schematic dose rate. Five capabilities sit outside that layer:

| Phase | Capability | After this phase, an agent can |
|-------|------------|--------------------------------|
| 1 | [Native PDB builder](../../dev_archive/docs/advanced-radiation-parameters/phase-01-native-pdb-builder.md) | Shipped as `gumol pdb`. Read and write residue-faithful PDB, and build an extended peptide |
| 2 | [CMAP](../../dev_archive/docs/advanced-radiation-parameters/phase-02-cmap.md) | Add a backbone (φ, ψ) correction and check its energy and forces |
| 3 | [GPU Coulomb](../../dev_archive/docs/advanced-radiation-parameters/phase-03-gpu-coulomb.md) | Shipped: Wolf and Ewald/PME real space on the GPU, reported in simulation JSON |
| 4 | [Certified dosimetry](../../dev_archive/docs/advanced-radiation-parameters/phase-04-certified-dosimetry.md) | Shipped as `gumol dose`. Reference-checked absorbed dose from a pinned table |
| 5 | [Direct ionization](../../dev_archive/docs/advanced-radiation-parameters/phase-05-direct-ionization.md) | Shipped as `gumol ionize`. Assign direct ionizations on a protein and write a view file plus a JSON report |

Intended order is 1 → 2 → 3 → 4 → 5. Phase 1 lands the CLI dispatcher the
later commands plug into. After that dispatcher exists, phase 3 (files under
`gumol-gpu`) and phase 4 (files under `radiation/advanced`) can proceed beside
phase 2. Phase 5 waits for the phase 1 topology.

## Where the code will live

`gumol_sim::radiation::advanced` is the submodule. It owns the workflows an
agent invokes: PDB topology, dosimetry reports, and direct-ionization
bookkeeping.

Numerics stay in the crate that already owns them:

| Concern | Home |
|---------|------|
| PDB topology, dosimetry, ionization | `gumol-sim/src/radiation/advanced/` |
| CMAP energy and forces | `gumol-core` energy and force loops |
| GPU Coulomb | `gumol-gpu` |
| Subcommands, JSON, exit codes | `src/main.rs`, `docs/AGENT_CLI.md`, `tests/agent-cli.rs` |
| TOML for a composed simulation | `gumol-input` |
| Pictures | `gumol-viz` in the viz repository, reading files this module writes |

The CPU build must not depend on CUDA. GPU Coulomb stays behind the existing
`gpu` feature.

## What already exists

Use these as the base. Do not reimplement them inside the new module.

| Already shipped | Location | Limit this module has to respect |
|-----------------|----------|----------------------------------|
| Chemfiles read of PDB, XYZ, and other formats | `gumol-core/src/sys/chfl.rs`, `gumol-input/src/simulations/system.rs` | Atom conversion keeps the element name, mass, position, and velocity. Residue name, chain, sequence number, occupancy, and B-factor are not stored. Each atom becomes its own molecule unless bonds are present. |
| Amber `prmtop` / `inpcrd` reader | `gumol-input/src/amber.rs` | Expanded topology, charges, bonds, angles, Fourier dihedrals. No CMAP grid. |
| Radiation PDB trajectory writer | `gumol-sim/src/output/pdb.rs` | Writes REMARK metadata. Residue columns are derived from the particle name. Occupancy carries a force magnitude and the B-factor carries a single energy. |
| One-dimensional dihedrals | `Torsion` and `TorsionSum` in `gumol-core/src/energy/functions.rs`; forces in `gumol-core/src/sys/compute.rs` | `V(φ)` only. No coupled (φ, ψ) term. |
| CPU Coulomb | Wolf, Ewald, and PME (`--features pme`) | Real-space Wolf and Ewald/PME can run on the GPU. Reciprocal space stays on the CPU. |
| Exploratory dose | `SpaceRadiationEnvironment::estimated_dose_rate_gy_per_day` | Twenty-point LET quadrature and a water conversion factor. Labeled exploratory in `doc/VALIDATION.md`. `gumol dose` does not replace it. |
| Indirect aqueous damage | `gumol-sim/src/radiation/radicals.rs` | G-value water radiolysis and SOD kinetics. The module text states the dominant pathway is indirect. |
| Tracks and cascades | `track.rs`, `cascade.rs`, `damage.rs` | Track segments carry deposited energy. Cascade damage is a Wigner–Seitz lattice tally, not a residue ionization. |
| Agent CLI for simulations | `docs/AGENT_CLI.md`, `schema_version` 3 | `gumol INPUT.toml` with `--validate` and `--output-format json`. |

`PDBOutput` and the Chemfiles reader stay as they are. The native builder is
an additional path, selected by subcommand or by `pdb_reader = "native"`.
Existing TOML inputs keep today's behavior.

## CLI rules for every phase

Agents drive this module through the `gumol` binary. Library types are there
so the binary and the tests can call them. A phase is unfinished if its
behavior is reachable only from Rust.

Keep the legacy invocation working:

```bash
gumol simulation.toml
gumol --validate --output-format json simulation.toml
```

New operations are subcommands. Root-level `--validate`, `--steps`, `--gpu`,
`--require-gpu`, and `--no-radiation` stay on the simulation path. Shared
flags on every subcommand:

| Flag | Behavior |
|------|----------|
| `--output-format json` | One JSON object on stdout. Logs on stderr. |
| `--quiet` | Suppress informational logs. Errors stay on stderr. |
| `--validate` | Used by commands that would write files. Parse and report. Create or truncate nothing. |

JSON objects from these subcommands use a separate family so they do not
collide with simulation schema 3:

```json
{"schema_version":1,"family":"advanced-radiation","status":"ok","operation":"pdb-validate","input":"structure.pdb"}
```

Error object:

```json
{"schema_version":1,"family":"advanced-radiation","status":"error","phase":"input","input":"missing.pdb","message":"...","exit_code":3}
```

Exit codes match `docs/AGENT_CLI.md`:

| Code | Meaning |
|------|---------|
| 0 | Success |
| 2 | Invalid arguments |
| 3 | Input, parse, or configuration failure |
| 4 | Execution failure after a valid configuration (GPU Coulomb required but unavailable, dosimetry table hash mismatch, ionization track failure) |

Each phase that adds or changes a public JSON field updates `docs/AGENT_CLI.md`
and `tests/agent-cli.rs` in the same change. Subcommand objects stay on
`family: "advanced-radiation"` and `schema_version` 1. Phase 3 bumped the
simulation result to schema 3 and added the Coulomb counters on `operation: "run"`.
Phase 4 adds its own fields under schema 3.

Commands are non-interactive. Stdin may be closed. Validation must not create
or truncate outputs.

## Visualization

`gumol-viz` already parses PDB columns this module needs: atom name, residue
name, chain, residue sequence, occupancy, and B-factor. It ignores `REMARK`
records. Cartoon, tube, and trace modes need a real Cα trace. B-factor
coloring is how a damage map becomes visible without a viz change.

Every phase that writes a structure writes a PDB `gumol-viz --validate` can
parse. Damage and dose details that do not fit in PDB columns go in a sidecar
JSON file for agents. Column conventions, the viz CLI, and follow-up work that
belongs in the viz repository are in [viz-contract.md](./viz-contract.md).

## Scientific defaults

Do not change the meaning of an existing preset, G-value, or dose estimate to
make the new path look like an upgrade of the old one. New behavior is opt-in:
a subcommand, or a TOML key whose absence preserves today's run. Exploratory
quantities stay labeled exploratory. Reference-checked quantities carry the
table hash they were computed from.

## Phase status

| Phase | Spec | Implementation |
|-------|------|----------------|
| 1 Native PDB builder | written | shipped as `gumol pdb` |
| 2 CMAP | written | shipped as `gumol cmap check` and `[[cmap]]` |
| 3 GPU Coulomb | written | shipped: Wolf and Ewald/PME real space on GPU; reciprocal space on CPU |
| 4 Certified dosimetry | written | shipped as `gumol dose compute` and `gumol dose compare` |
| 5 Direct ionization | written | shipped as `gumol ionize` |
