# Phase 1 — Native PDB builder

**Status:** shipped as the standalone `gumol pdb` commands. JSON `family` is
`tools`, schema 1. The code lives in `gumol-sim/src/pdb/` and
`gumol-sim/data/pdb/`. This directory name is the historical spec, not the
command name.

**Depends on:** the current `gumol` CLI and `System` types. No other phase.

**Unblocks:** CMAP backbone terms, direct ionization, and cartoon rendering in
gumol-viz.

## Outcome

An agent can turn a PDB file, or a short amino-acid sequence, into a gumol
`System` plus a residue topology, and write a PDB that gumol-viz can draw as
a cartoon. Residue name, chain, sequence number, atom name, occupancy, and
B-factor survive a read/write round trip.

```bash
gumol pdb validate --output-format json structure.pdb
gumol pdb peptide --sequence ACDEF --conformation extended \
  --output peptide.pdb --output-format json
gumol pdb write --structure structure.pdb --output copy.pdb --output-format json
```

The simulation invocation `gumol simulation.toml` stays valid. A system that
omits `pdb_reader` still loads through Chemfiles.

## Why this is its own builder

`System::from` a Chemfiles frame (`gumol-core/src/sys/chfl.rs`) copies element
name, mass, position, and velocity. It does not copy residue name, chain,
sequence number, occupancy, or B-factor. Without `CONECT` or `guess_bonds`,
each atom is its own molecule, so the angle and dihedral builders in
`gumol-core/src/sys/config/bonding.rs` have nothing to connect.

`PDBOutput` (`gumol-sim/src/output/pdb.rs`) writes a legal-looking ATOM line
whose residue columns are slices of the particle name. Occupancy is a force
norm and the B-factor is one system-wide energy. gumol-viz ignores `REMARK`
and builds cartoons from residue name and sequence. Those files will not show
a protein.

The Amber reader (`gumol-input/src/amber.rs`) already builds a bonded,
charged system from `prmtop` and `inpcrd`. It remains the path for an Amber
topology. This phase does not parse `prmtop` and does not replace that reader.

## Module layout

```
gumol-sim/src/radiation/advanced/
  mod.rs
  pdb/
    mod.rs
    records.rs      # fixed-column ATOM/HETATM/CRYST1/CONECT
    topology.rs     # chains, residues, gaps, atom records
    library.rs      # the 20 amino acids: names, bonds, formal charge
    builder.rs      # System + topology, peptide internal coordinates
    write.rs        # structure PDB writer
data/advanced/
  amino_acids.toml  # atom names, intra-residue bonds, formal charges
  backbone_geometry.toml
```

`advanced` is declared from `gumol-sim/src/radiation/mod.rs`. The topology
type lives beside `System`. It is not pushed into the particle struct of
arrays. Bonds are still inserted with `System::add_bond` so the existing
angle and dihedral rebuild runs.

CLI dispatch is added in `src/main.rs`. Parsing of `pdb_reader` is added in
`gumol-input/src/simulations/system.rs`. JSON fixtures and process tests go in
`tests/agent-cli.rs`. The contract text goes in `docs/AGENT_CLI.md`.

## Reader

Accept `ATOM` and `HETATM`. Read the standard columns:

| Columns | Field |
|---------|-------|
| 1–6 | Record name |
| 7–11 | Serial |
| 13–16 | Atom name |
| 17 | Alternate location |
| 18–20 | Residue name |
| 22 | Chain ID |
| 23–26 | Residue sequence |
| 27 | Insertion code |
| 31–54 | x, y, z in Å |
| 55–60 | Occupancy |
| 61–66 | Temperature factor |
| 77–78 | Element, when present |
| 79–80 | Formal charge column, when present |

Rules:

- Use the first model. If `MODEL` records exist, count them, keep model 1, and
  warn on stderr. JSON field `models` is the count found.
- Keep alternate location blank or `A`. Drop other altLocs and count them in
  `alt_loc_dropped`.
- Element is the element column when it is present, otherwise inferred from
  the atom name. The particle name stored on the `System` remains the element,
  which is what the force field lookup already uses. The topology keeps the
  PDB atom name (`CA`, `N`, `OD1`).
- `CRYST1` sets an orthorhombic or triclinic `UnitCell` when the angles say
  so. A missing `CRYST1` leaves the cell unset so the existing input `cell`
  key still applies.
- `CONECT` is the bond source when any `CONECT` records exist. Otherwise bond
  atoms inside a standard residue from `amino_acids.toml`, and add a peptide
  bond between residue *i* C and residue *i+1* N when the sequence numbers are
  consecutive, the chain matches, and the distance is at most 1.8 Å. A
  sequence gap is recorded and not bonded.
- Waters named `HOH`, `WAT`, or `SOL` are residues with `kind = solvent`.
  Everything else unrecognized is `kind = other` and is still written back.
- Positions stay in Ångströms. Gumol's internal length unit is the Ångström.

Failure (exit 3) on a truncated ATOM line, a non-numeric coordinate, a
duplicate serial in the kept model, or a file with zero kept atoms.

## Residue library

`data/advanced/amino_acids.toml` covers the twenty standard names: ALA, ARG,
ASN, ASP, CYS, GLN, GLU, GLY, HIS, ILE, LEU, LYS, MET, PHE, PRO, SER, THR,
TRP, TYR, VAL. Each entry lists heavy-atom names, bonds between those names,
and an integer formal charge for the common protonation (ASP and GLU −1, LYS
and ARG +1, HIS 0 for HID-style neutral, others 0). Termini are flags on the
chain: neutral by default, `+1` on the N-terminus and `-1` on the C-terminus
when the CLI or TOML asks for charged ends.

Partial charges are not invented here. A later potential file or the Amber
reader supplies them. The builder sets `Particle::charge` from the formal
charge only when the caller passes `--formal-charges`. Otherwise charges stay
0 and the potential file remains authoritative.

Hydrogens are kept when the PDB contains them. This phase does not add
missing hydrogens.

## Peptide builder

`gumol pdb peptide` builds an extended chain from sequence using
`data/advanced/backbone_geometry.toml`. Initial geometry, which the file then
owns:

| Quantity | Value |
|----------|-------|
| Conformation `extended` | φ = −135°, ψ = 135°, ω = 180° |
| Bond N–CA | 1.458 Å |
| Bond CA–C | 1.525 Å |
| Bond C–N | 1.329 Å |
| Bond C=O | 1.231 Å |
| Bond CA–CB | 1.530 Å |
| Angle N–CA–C | 111.2° |
| Angle CA–C–N | 116.2° |
| Angle C–N–CA | 121.7° |
| Angle CA–C–O | 120.8° |

Atoms placed: N, CA, C, O, and CB for every residue except GLY, which has no
CB. Side chains beyond CB are omitted. The JSON field `side_chains` is
`cb_only`. A later revision of this phase may add a rotamer table. Shipping
without it is acceptable if `side_chains` says `cb_only`.

The chain id is `A`. Residue numbers start at 1. No periodic cell unless
`--box` gives an orthorhombic length in Å, in which case the peptide is
centered in that cube.

## Writer

The structure writer emits `CRYST1` when the cell is finite, then `ATOM`
records with the topology's residue name, chain, sequence, atom name,
occupancy, and B-factor, then `END`. Occupancy and B-factor pass through from
the topology. They are not replaced with forces or energies. Serial numbers
are 1-based and contiguous. Atom names are placed in columns 13–16 with the
usual PDB alignment (element in column 13 when the name is four characters
starting with a two-letter element, otherwise column 14).

`TER` is written between chains. `CONECT` is written when the topology's bond
source was `CONECT` or when `--conect` is set.

## TOML

```toml
[[systems]]
file = "protein.pdb"
pdb_reader = "native"   # omit to keep Chemfiles
```

`pdb_reader = "native"` on a non-PDB file is exit 3. The native reader builds
the `System` and attaches the topology on the input object so later phases can
find it. Potentials and velocities still run through the existing
`read_potentials` and `init_velocities` calls.

## CLI

Global `--output-format` and `--quiet` apply. See the
[module README](../../../docs/advanced-radiation-parameters/README.md) for the JSON family and exit codes.

### `gumol pdb validate FILE`

Reads with the native reader. Writes nothing.

```json
{
  "schema_version": 1,
  "family": "advanced-radiation",
  "status": "ok",
  "operation": "pdb-validate",
  "input": "structure.pdb",
  "atoms": 327,
  "residues": 46,
  "chains": ["A"],
  "models": 1,
  "alt_loc_dropped": 0,
  "gaps": 0,
  "standard_residues": 46,
  "solvent_residues": 0,
  "other_residues": 0,
  "bonds": 412,
  "bond_source": "residue-library",
  "has_cryst1": true,
  "elapsed_ms": 4
}
```

`bond_source` is `conect` or `residue-library`.

### `gumol pdb write`

| Flag | Required | Meaning |
|------|----------|---------|
| `--structure FILE` | yes | Input PDB |
| `--output FILE` | yes, unless `--validate` | Destination structure PDB |
| `--topology-json FILE` | no | Sidecar described in the viz contract |
| `--formal-charges` | no | Set particle charges from the library |
| `--conect` | no | Emit `CONECT` |
| `--validate` | no | Parse only. Do not create `--output` |

### `gumol pdb peptide`

| Flag | Required | Meaning |
|------|----------|---------|
| `--sequence STRING` | yes | One-letter codes, `ACDEFGHIKLMNPQRSTVWY` |
| `--conformation extended` | yes | Only `extended` in this phase |
| `--output FILE` | yes, unless `--validate` | Structure PDB |
| `--box ANGSTRON` | no | Cubic cell length |
| `--charged-termini` | no | N-terminus +1, C-terminus −1 in the formal-charge model |
| `--validate` | no | Check the sequence and write nothing |

Unknown one-letter codes are exit 3. JSON `operation` is `pdb-peptide` and
includes `sequence`, `conformation`, `residues`, `atoms`, and `side_chains`.

## Viz handoff

A successful `pdb write` or `pdb peptide` file must pass, on a machine that
has the viewer:

```bash
gumol-viz --validate --output-format json peptide.pdb
```

The file uses real residue names and a Cα per residue so cartoon mode has a
backbone. Details are in [viz-contract.md](../../../docs/advanced-radiation-parameters/viz-contract.md). The optional
`.pdb-topology.json` sidecar lists chains, gaps, `alt_loc_dropped`, and
`bond_source`. gumol-viz does not read that sidecar.

## Tests

| Test | Asserts |
|------|---------|
| Round trip a fixture with two chains, a `CRYST1`, one gap, and an altLoc | Residue names, chain ids, sequence numbers, coordinates within 1e-3 Å, gap count, altLoc drop count |
| `1CRN`-scale or a tiny hand-written peptide already in the repo | `standard_residues` matches the residue count; bonds include the peptide links |
| Peptide `AA` extended | φ and ψ of the central pair within 1° of −135° and 135°; GLY sequence has no CB |
| `gumol pdb validate --output-format json` | One stdout object, exit 0, `family` set |
| `pdb write --validate` against an existing output path | Destination bytes unchanged |
| `gumol --validate --output-format json` on `tests/data/md-helium/nve-verlet.toml` | Still schema 2, exit 0. No `family` field |
| Bad ATOM line | Exit 3, one error object |

Library tests live next to the module. Process tests live in
`tests/agent-cli.rs`.

## Acceptance

- The three commands above exist and match the JSON shapes.
- `docs/AGENT_CLI.md` documents the `pdb` subcommand and states that
  simulation schema 2 is unchanged.
- A native-read protein has one molecule per covalently connected chain, with
  angles and dihedrals rebuilt from bonds.
- `PDBOutput` tests in `tests/pdb-output.rs` still pass without modification
  of that writer's column convention.
- Chemfiles loading of existing examples is unchanged when `pdb_reader` is
  absent.
- `cargo test -p gumol-sim --lib` and `cargo test -p gumol --test agent-cli`
  pass.

## Held for later phases

CMAP evaluation, GPU electrostatics, dose tables, and ionization sampling are
the following phases. Missing-loop building, protonation prediction, and a
full side-chain rotamer library can extend the peptide command after the
acceptance bar above is met.
