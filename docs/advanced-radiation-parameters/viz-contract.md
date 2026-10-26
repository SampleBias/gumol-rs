# Viewer contract

Gumol writes files. [gumol-viz-engine](https://github.com/SampleBias/gumol-viz-engine)
draws them. The viz repository is private under `SampleBias/gumol-viz-engine`.
The binary is `gumol-viz`. This module does not link Bevy, does not vendor the
viz crate, and does not gain a Cargo dependency on that repository.

Agents that have the viz binary installed can check a file this module wrote:

```bash
gumol-viz --validate --output-format json structure.pdb
gumol-viz --mode cartoon --frame 0 --screenshot /tmp/frame.png --output-format json structure.pdb
```

Viz JSON is `schema_version` 1 with no `family` field. Its exit codes match
gumol: 0 success, 2 arguments, 3 parse failure, 4 screenshot or render
failure. A DCD file needs `--topology`. PDB and multi-frame XYZ do not.

Gumol CI does not require the viz binary. An optional test may run when
`GUMOL_VIZ` is set to the `gumol-viz` executable and must skip otherwise.
A skipped viz check is not evidence that a picture was produced.

## What the viewer reads today

From the viz PDB parser (`src/io/pdb.rs` in that repository):

| PDB field | Kept | Used for |
|-----------|------|----------|
| Atom serial | yes | Frame identity |
| Atom name | yes | Element and bond detection |
| Residue name | yes | Residue coloring, standard-residue cartoon classification |
| Chain ID | yes | Chain coloring |
| Residue sequence | yes | Ribbons and residue grouping |
| Occupancy | yes | Stored on the atom |
| Temperature factor | yes | B-factor coloring |
| `CRYST1` | coordinates only through the atom records the parser keeps | Box display is not a gumol acceptance item |
| `REMARK`, `SEQRES` | ignored | Human-readable notes only. A damage mark that exists only in a `REMARK` is invisible |

Supported load paths besides PDB: XYZ, GRO, DCD plus a topology, mmCIF.
Visualization modes an agent can set from the CLI: `cpk`, `ball-and-stick`,
`licorice`, `wireframe`, `surface`, `cartoon`, `tube`, `trace`, `points`.
The CLI has no `--color` flag yet. CPK, residue, chain, and B-factor colors
are selected in the UI.

Cartoon, tube, and trace need enough Cα atoms with consistent residue
numbering. A file written by today's `PDBOutput` does not meet that bar:
residue name and chain are slices of the particle name, and the residue
sequence is the atom index modulo 9999.

## Two PDB products

| File | Columns | Who reads it |
|------|---------|--------------|
| Structure PDB | Standard occupancy and B-factor. Real residue name, chain, sequence, atom name. | Simulation re-entry, `gumol pdb validate`, `gumol-viz --mode cartoon` |
| View PDB | Same coordinates and topology. B-factor encodes the quantity to see. Occupancy stays in 0–1. | `gumol-viz` B-factor coloring, plus `--validate` |

`PDBOutput` remains the radiation trajectory writer it is now, including its
force-in-occupancy and energy-in-B-factor convention. New writers in this
module use the structure and view conventions above. Mixing the two
conventions in one file makes both the physics and the picture wrong.

View B-factor codes for direct ionization (phase 5):

| B-factor | Meaning |
|----------|---------|
| 0 | No direct event on this atom |
| 1 | Ionization |
| 2 | Side-chain event |
| 3 | Backbone event |

If an atom has more than one class, the view file stores the largest code.
The sidecar JSON keeps the full event list. Agents treat the JSON as the
record and the B-factor as the picture.

## Sidecars

Anything the viz parser drops is a JSON file next to the structure, with a
fixed name suffix:

| Suffix | Phase | Contents |
|--------|-------|----------|
| `.pdb-topology.json` | 1 | Chains, gaps, dropped altLocs, bond source |
| `.cmap.json` | 2 | Per-residue φ, ψ, and CMAP energy |
| `.dose.json` | 4 | Reference-checked dose report |
| `.ionization.json` | 5 | Direct events, plus indirect yields from the existing radiolysis model |
| `.track.json` | 5 | Segment midpoints, direction, and deposited energy |

Coordinates in sidecars are Ångströms, matching PDB and the gumol internal
unit. Energies in sidecars are stated in the file (`eV` or `kJ/mol`) and the
field name carries the unit.

## Follow-ups that belong in the viz repository

These would make the pictures clearer. They are requests for
`gumol-viz-engine`, and no gumol phase waits on them:

- A `--color` CLI value: `cpk`, `residue`, `chain`, `b-factor`.
- A track overlay that reads `.track.json` polylines.
- A residue highlight that reads `.ionization.json`.
- Optional display of gumol `REMARK` lines in the inspector.

Until those exist, agents validate with `gumol-viz --validate` and screenshot
with `--mode cartoon` or `--mode licorice`. B-factor coloring is a manual UI
step.
