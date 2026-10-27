# Advanced radiation parameters

Phased plan for the next radiation module in gumol-rs. The documents in this
directory are the spec. Implementation starts at
[phase 1](./phase-01-native-pdb-builder.md) when that work is requested.
Nothing in this directory changes runtime behavior on its own.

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
| 1 | [Native PDB builder](./phase-01-native-pdb-builder.md) | Shipped as `gumol pdb`. Read and write residue-faithful PDB, and build an extended peptide |
| 2 | [CMAP](./phase-02-cmap.md) | Add a backbone (φ, ψ) correction and check its energy and forces |
| 3 | [GPU Coulomb](./phase-03-gpu-coulomb.md) | Run Wolf, and Ewald or PME real space, on the GPU and see that in the JSON result |
| 4 | [Certified dosimetry](./phase-04-certified-dosimetry.md) | Compute a reference-checked absorbed dose from pinned tables |
| 5 | [Direct ionization](./phase-05-direct-ionization.md) | Assign direct ionizations on a protein and write a view file plus a JSON report |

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
| CPU Coulomb | Wolf, Ewald, and PME (`--features pme`) | GPU pair forces explicitly skip Coulomb (`gumol-gpu/README.md`, `gumol-gpu/src/dispatcher.rs`). |
| Exploratory dose | `SpaceRadiationEnvironment::estimated_dose_rate_gy_per_day` | Twenty-point LET quadrature and a water conversion factor. Labeled exploratory in `doc/VALIDATION.md`. |
| Indirect aqueous damage | `gumol-sim/src/radiation/radicals.rs` | G-value water radiolysis and SOD kinetics. The module text states the dominant pathway is indirect. |
| Tracks and cascades | `track.rs`, `cascade.rs`, `damage.rs` | Track segments carry deposited energy. Cascade damage is a Wigner–Seitz lattice tally, not a residue ionization. |
| Agent CLI for simulations | `docs/AGENT_CLI.md`, `schema_version` 2 | `gumol INPUT.toml` with `--validate` and `--output-format json`. |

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
collide with simulation schema 2:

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
`family: "advanced-radiation"` and `schema_version` 1. The simulation result
stays on schema 2 until the first of phase 3 or phase 4 adds fields to that
object. That phase bumps the simulation schema to 3. The other phase only
adds its own fields under schema 3.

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
| 1 Native PDB builder | written | not started |
| 2 CMAP | written | not started |
| 3 GPU Coulomb | written | not started |
| 4 Certified dosimetry | written | not started |
| 5 Direct ionization | written | not started |
