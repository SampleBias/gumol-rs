# Phase 5 — Direct ionization of the protein

**Status:** implemented. `gumol ionize` assigns direct hits with λ = E / W, writes the view PDB and the ionization report, and leaves indirect yields on the existing G-value model. Bond scission is not part of this phase.

**Depends on:** [phase 1](phase-01-native-pdb-builder.md) for residue
identity, and the existing track generator in
`gumol-sim/src/radiation/track.rs`. Phase 4 supplies an optional fluence
scale. CMAP and GPU Coulomb are for a later MD relaxation of the damaged
system. They are not required to assign events.

**Unblocks:** a per-residue direct-effect record that sits beside the
indirect water-radiolysis yields already produced by
`gumol-sim/src/radiation/radicals.rs`.

## Outcome

An agent can fire one track through a protein, list the direct ionizations
on residues, and write a view PDB that gumol-viz can open.

```bash
gumol ionize \
  --structure protein.pdb \
  --particle proton \
  --energy-mev 10 \
  --seed 7 \
  --report protein.ionization.json \
  --view protein.view.pdb \
  --track protein.track.json \
  --output-format json
```

The command does not move atoms and does not delete atoms. Charge changes are
off unless `--apply-charges` is set. Indirect yields are reported from the
existing G-value model and are labeled `indirect`. Direct events are labeled
`direct`. The two counts are not added into a single damage total.

## What the engine does today

`TrackGenerator` builds a `RadiationTrack` of segments with deposited energy
and a local LET. `WaterRadiolysis` turns deposited energy into •OH, aqueous
electrons, H•, H₂O₂, and superoxide through G-values. The radical module
describes that aqueous path as the dominant biological mechanism. Cascade
`DamageAnalysis` classifies lattice vacancies and interstitials. It does not
know residue names.

`site_index.rs` is a nearest-site tree for orthorhombic cascade references.
This phase can use the same spatial idea for atom queries, but the identity
of a hit comes from the phase 1 topology, not from a lattice site.

## Model

This is stochastic bookkeeping on a classical structure. It is not a quantum
ionization calculation.

For each track segment with deposited energy \(E\) (eV) and midpoint
\(\mathbf{r}\):

1. Expected direct ionizations \(\lambda = E / W\). Default \(W = 30\) eV,
   overridable with `--w-ev`. The value is the mean energy per ionization
   pair used as a counting parameter. The report echoes the value that was
   used.
2. Draw \(N \sim \mathrm{Poisson}(\lambda)\) from `--seed`. The seed is a
   single `u64` and the generator is named in the report (`pcg64` or the
   std generator already used by track sampling — pick one, document it, and
   test it). `--deterministic` sets \(N = \mathrm{round}(\lambda)\) and uses
   no random numbers, for tests and for `--validate` previews.
3. Candidate atoms are protein atoms within `--radius` of \(\mathbf{r}\).
   Default radius is 3.0 Å. Solvent residues (`HOH`, `WAT`, `SOL`) are
   excluded from direct assignment. Their deposited energy still feeds the
   indirect G-value total.
4. Weight each candidate by atomic number (electron-count proxy). Sample one
   atom per ionization. If no protein atom lies inside the radius, the
   ionization is counted as `unassigned_direct` and does not invent a
   residue.
5. Classify the atom from the topology atom name:
   - `N`, `CA`, `C`, `O` → `backbone`
   - any other protein atom → `side_chain`
   - a residue with only backbone atoms still counts as `backbone`

`--apply-charges` adds \(+1\) elementary charge to each directly ionized atom
on a copy of the system and writes that system with `gumol pdb write`. The
input structure is not modified. Charges stack if the same atom is hit twice,
and the report lists `charge_delta` per atom. Positions, bonds, and masses
stay as they were.

A backbone event does not break a bond in this phase. The class is a label
a later MD setup can turn into a topology change.

## Indirect column

On the same deposited-energy total, call the existing `WaterRadiolysis`
yield function and store the species counts in `indirect`. Do not retune
G-values. If the caller passes `--no-indirect`, the indirect object is null
and the radiolysis code is not called.

Optional fluence scale, when phase 4 is available:

```bash
gumol ionize --structure protein.pdb --dose protein.dose.json --events 100
```

`--dose` reads `absorbed_dose_rate_gy_per_day` and `assurance` from a phase 4
report and copies them into the ionization report. `--events` is the number
of independent tracks to sample. This phase does not recompute the dose
integral. If `--dose` is omitted, one track is run and `dose_assurance` is
null.

## Module layout

```
gumol-sim/src/radiation/advanced/ionization.rs
src/main.rs                         # `gumol ionize`
tests/agent-cli.rs
docs/AGENT_CLI.md
```

Track generation uses `TrackGenerator` and `RadiationParticle` as they exist.
Entry point and direction default to a centered ray along +x through the
bounding box of the protein. `--direction x,y,z` and `--entry x,y,z`
override them, in Ångströms. A zero direction is exit 3.

## CLI

| Flag | Required | Meaning |
|------|----------|---------|
| `--structure FILE` | yes | PDB, native reader |
| `--particle proton\|alpha\|electron\|gamma` | yes | Mapped onto `RadiationParticle` |
| `--energy-mev X` | yes | Kinetic energy |
| `--seed N` | yes, unless `--deterministic` | RNG seed |
| `--deterministic` | no | Round expected counts |
| `--w-ev X` | no | Default 30 |
| `--radius ANGSTRON` | no | Default 3.0 |
| `--direction x,y,z` | no | Track direction |
| `--entry x,y,z` | no | Entry point |
| `--apply-charges` | no | Write `--charged-pdb` |
| `--charged-pdb FILE` | required with `--apply-charges` | Structure with updated charges |
| `--report FILE` | no | `.ionization.json` |
| `--view FILE` | no | View PDB for gumol-viz |
| `--track FILE` | no | `.track.json` |
| `--dose FILE` | no | Phase 4 report to cite |
| `--events N` | no | Default 1 |
| `--no-indirect` | no | Skip G-value yields |
| `--validate` | no | Parse the PDB and flags. Write nothing |

```json
{
  "schema_version": 1,
  "family": "advanced-radiation",
  "status": "ok",
  "operation": "ionize",
  "input": "protein.pdb",
  "particle": "proton",
  "energy_mev": 10.0,
  "seed": 7,
  "w_ev": 30.0,
  "radius_angstrom": 3.0,
  "events": 1,
  "direct": {
    "ionizations": 4,
    "backbone": 1,
    "side_chain": 3,
    "unassigned": 0
  },
  "indirect": {
    "hydroxyl": 1.2,
    "aqueous_electron": 1.1,
    "model": "water-radiolysis-g-value"
  },
  "dose_assurance": null,
  "elapsed_ms": 15
}
```

`--validate` returns the object with `direct` and `indirect` set to null and
writes no file. A missing structure is exit 3. A track that fails inside
`TrackGenerator` (non-physical energy) is exit 4.

## Files written

**`.ionization.json`** — the stdout object plus `hits`: an array of
`{event, atom_serial, atom_name, residue_name, chain, sequence, x, y, z,
energy_ev}`. Coordinates are the atom position in Å.

**`.track.json`** — `{segments: [{x, y, z, deposited_ev, let_kev_per_um}]}`
using segment midpoints. This is the file a future viz overlay would draw.
gumol-viz does not read it yet.

**View PDB** — a phase 1 structure write of the same coordinates and residue
columns. B-factors follow the viz contract: 0 none, 1 ionization, 2
side chain, 3 backbone, largest code wins. Occupancy stays 1.0. The input
B-factors are not copied into the view file. The structure PDB from phase 1
is unchanged.

**Charged PDB** — structure convention, not the view convention. Formal
charges from `--apply-charges` are written in the charge column and stored
on `Particle::charge`. B-factors pass through from the input.

## TOML

Optional, for a simulation that should emit the report before dynamics:

```toml
[ionization]
structure_from_system = true
particle = "proton"
energy_mev = 10.0
seed = 7
report = "run.ionization.json"
view = "run.view.pdb"
```

`structure_from_system = true` requires `pdb_reader = "native"`. The block
runs once, before the propagator, and does not apply charges into the
running system unless `apply_charges = true`. Default is false. Dynamics
then see the updated charges only in that opt-in case. This phase does not
add a new propagator.

## Tests

| Test | Asserts |
|------|---------|
| One atom placed on a segment midpoint, \(E = W\) , `--deterministic` | Exactly one direct hit on that atom |
| Solvent-only box | `direct.ionizations == 0`, indirect yields match `WaterRadiolysis` for the same deposited energy |
| Two atoms in radius, different Z | The heavier atom is selected more often across a fixed seed sweep, or, under `--deterministic` with a weight tie broken by atom serial, the documented winner is chosen |
| Chain-end residue and a gap | No panic, backbone quartet is not required for a hit |
| `--validate` | Existing `--report` and `--view` paths are byte-identical afterward |
| `--apply-charges` | Charged PDB particle charge equals the input charge plus the hit count. Coordinates match |
| View PDB | `gumol pdb validate` reports the same residue count as the input. B-factors are only 0, 1, 2, or 3 |
| Same seed | Identical `hits` array |

## Viz handoff

```bash
gumol-viz --validate --output-format json protein.view.pdb
gumol-viz --mode cartoon --screenshot /tmp/protein.png --output-format json protein.view.pdb
```

Cartoon mode shows the backbone because phase 1 wrote real Cα residues.
B-factor coloring of the 0–3 codes is a UI step until the viz CLI grows
`--color`. The track polyline and per-residue highlight are follow-ups in
the viz repository, fed by `.track.json` and `.ionization.json`. See
[viz-contract.md](../../../docs/advanced-radiation-parameters/viz-contract.md).

## Acceptance

- `gumol ionize` implements the flags, the Poisson or deterministic count,
  solvent exclusion, and the backbone versus side-chain label.
- Indirect yields come from the existing radiolysis function and are labeled.
- View PDB and charged PDB follow the two-file convention in the viz
  contract.
- `docs/AGENT_CLI.md` documents the command.
- No atom is deleted, no bond is broken, and no G-value constant is edited.
- A run without `[ionization]` is unchanged.

## Held for later

Bond scission and fragment MD, residue-specific cross sections beyond the
atomic-number weight, time-resolved radical attack on the residues just
ionized, and a viz-side track overlay. Those can consume the JSON this phase
writes.
