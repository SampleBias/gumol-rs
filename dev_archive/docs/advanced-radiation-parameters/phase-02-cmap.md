# Phase 2 — CMAP

**Status:** implemented. `gumol cmap check` and `[[cmap]]` evaluate the correction. Simulation schema 2 is unchanged.

**Depends on:** [phase 1](phase-01-native-pdb-builder.md) for residue
identity and backbone atom names. The force evaluation itself uses dihedral
derivatives that already exist.

**Unblocks:** a protein backbone energy that depends on neighboring φ and ψ
together, which a sum of independent torsions cannot represent.

## Outcome

An agent can attach a CMAP grid to a native-PDB or peptide system, evaluate
the correction, and check that the Cartesian forces match a finite difference
of the energy.

```bash
gumol cmap check \
  --structure peptide.pdb \
  --grid data/advanced/cmap/example.dat \
  --output-format json
```

CMAP is off unless the command or a TOML block requests it. Amber `prmtop`
loading keeps its current Fourier dihedrals and does not gain a silent CMAP.

## What the engine does today

Proper dihedrals use `Torsion` and `TorsionSum`
(`gumol-core/src/energy/functions.rs`):

\[
V(\phi) = \sum_n k_n \left(1 + \cos(n\phi - \delta_n)\right)
\]

Forces are applied in `gumol-core/src/sys/compute.rs` from
`system.dihedral_and_derivatives(i, j, k, m)`, which returns the angle and
four Cartesian derivative vectors. The Amber reader builds those one-dimensional
terms and documents that it does not carry a CMAP grid. GPU bonded forces,
including dihedrals, stay on the CPU inside `GpuForceProvider`.

A CMAP term is a function of two dihedrals that share atoms. It does not fit
the `DihedralPotential` trait, which takes one angle. It is a new correction
evaluated after the one-dimensional dihedrals, added to the same energy total
and the same force buffer.

## Numerical model

A map is a rectangular grid of energies on \((\phi, \psi)\), both periodic on
\([-\pi, \pi)\). Interpolation is the periodic bicubic used by CHARMM CMAP:
the value and the first derivatives at the cell corners determine the patch,
and the second mixed derivatives are included so the surface is \(C^1\).
Energy is returned in kJ/mol, gumol's energy unit. Grids stored in kcal/mol
are converted at load with the factor already used elsewhere in the unit
module (1 kcal = 4.184 kJ).

The implementation needs the derivatives \(\partial V / \partial \phi\) and
\(\partial V / \partial \psi\) from the same bicubic patch. Cartesian forces on
the eight atom slots (the two dihedrals share the Cα neighborhood, so unique
atoms are fewer than eight) are

\[
\mathbf{F}_a \mathrel{+}=
\frac{\partial V}{\partial \phi} \frac{\partial \phi}{\partial \mathbf{r}_a}
+
\frac{\partial V}{\partial \psi} \frac{\partial \psi}{\partial \mathbf{r}_a}
\]

using the derivative vectors `dihedral_and_derivatives` already returns. Do
not finite-difference φ inside the force loop. Finite differences are for the
test only.

Backbone identification, from the phase 1 topology:

| Angle | Atoms, in order |
|-------|-----------------|
| φ of residue *i* | C(*i−1*), N(*i*), CA(*i*), C(*i*) |
| ψ of residue *i* | N(*i*), CA(*i*), C(*i*), N(*i+1*) |

A residue missing either quartet (chain end, gap, missing atom) has no CMAP
term. The JSON report counts `mapped_residues` and `skipped_residues`.

## Module layout

```
gumol-core/src/energy/cmap.rs          # grid, bicubic, dV/dφ, dV/dψ
gumol-core/src/sys/compute.rs          # add correction inside the force loop
gumol-core/src/sys/energy.rs           # add correction to the energy total
gumol-sim/src/radiation/advanced/cmap.rs  # pair topology residues with a grid
gumol-input                            # [[cmap]] table
data/advanced/cmap/example.dat         # synthetic grid shipped for tests
```

`CmapGrid` owns the energies and the precomputed corner derivatives. `System`
stores a list of `CmapTerm { phi: [usize; 4], psi: [usize; 4], grid: id }`.
Multiple grids may be loaded. A term references one grid id. The core type
does not know about PDB residue names. The advanced module does that pairing
and then registers terms on the system.

GPU: the correction is applied on the CPU with the other bonded terms. This
phase does not add a CMAP kernel. A run with `--gpu` still includes the CMAP
energy and forces in the host total.

## Grid file

Plain text, so agents can diff it:

```text
# gumol cmap 1
units kJ/mol
phi_min_deg -180
phi_step_deg 15
phi_count 24
psi_min_deg -180
psi_step_deg 15
psi_count 24
<phi_count * psi_count energies, row-major, φ fastest>
```

`phi_count` and `psi_count` are at least 2. The last column is the periodic
image of the first only when the file says `periodic_endpoint true`. The
default is a grid that does not repeat the endpoint, and the loader wraps
indices itself. Non-finite values, a short file, or a non-positive step are
exit 3.

The shipped `example.dat` is a synthetic surface, enough to test
interpolation and forces. Do not vendor CHARMM or Amber parameter files in
this repository. Users pass `--grid` or a TOML path to their own map.

## TOML

```toml
[[systems]]
file = "peptide.pdb"
pdb_reader = "native"

[[cmap]]
grid = "maps/protein.dat"
```

One `[[cmap]]` entry applies that grid to every residue the topology can map.
A second entry may set `chain = "B"` or `residue_name = "GLY"` to override
the grid for a subset. More specific entries win. A CMAP block with no
`pdb_reader = "native"` and no in-memory topology is exit 3, because φ and ψ
cannot be named.

## CLI

### `gumol cmap check`

| Flag | Required | Meaning |
|------|----------|---------|
| `--structure FILE` | yes | PDB read with the phase 1 native reader |
| `--grid FILE` | yes | CMAP grid |
| `--residue N` | no | Evaluate one residue sequence number on chain A, or the only chain |
| `--chain ID` | no | Restrict the report |
| `--output FILE` | no | Write `.cmap.json` |
| `--validate` | no | Load structure and grid, write nothing, still return counts |

Stdout when the check runs:

```json
{
  "schema_version": 1,
  "family": "advanced-radiation",
  "status": "ok",
  "operation": "cmap-check",
  "input": "peptide.pdb",
  "grid": "example.dat",
  "mapped_residues": 3,
  "skipped_residues": 2,
  "energy_kj_mol": 12.5,
  "max_force_relative_error": 1.2e-6,
  "elapsed_ms": 8
}
```

The command builds the terms, computes the CMAP energy, computes analytical
forces, and compares them to a central difference of the CMAP energy with
step \(10^{-4}\) Å on every atom that belongs to a term. Displacement uses
the minimum image when the cell is periodic. `max_force_relative_error` is
the max over atoms of \(\lVert F_\text{analytic} - F_\text{numeric} \rVert /
(\lVert F_\text{analytic} \rVert + 10^{-6})\). The process exits 4 when that
value exceeds \(10^{-4}\). Exit 4 is an execution failure of a valid grid, not
a bad file.

`--validate` returns the same object with `energy_kj_mol` and
`max_force_relative_error` set to `null`, and it does not displace atoms.

## Energy accounting

The correction is part of the dihedral contribution reported by the energy
evaluator, so existing logs that print a dihedral subtotal include it. A
separate accumulator `cmap_energy` is available to the `.cmap.json` sidecar
and to the check command. One-dimensional torsion energy is unchanged when
the grid is absent.

Virial: a CMAP force pair contributes to the atomic virial the same way a
dihedral force does today (bonded forces are internal). Do not add a second
virial path.

## Viz handoff

The optional `.cmap.json` sidecar stores, per mapped residue, `chain`,
`sequence`, `phi_deg`, `psi_deg`, and `energy_kj_mol`. gumol-viz has no φ/ψ
panel. Agents that want a picture write a view PDB whose B-factor is the
CMAP energy in kJ/mol and open it in the viz UI with B-factor coloring. That
view file is produced only when `--view FILE` is passed to `cmap check`. The
structure PDB from phase 1 stays free of that encoding. See
[viz-contract.md](../../../docs/advanced-radiation-parameters/viz-contract.md).

## Tests

| Test | Asserts |
|------|---------|
| Constant grid | Energy equals that constant times the number of mapped residues. Forces are zero within 1e-10 kJ/mol/Å |
| Grid that is \(k(1-\cos\phi)\) and independent of ψ | Matches `Torsion` energy at several φ, and ψ derivative is zero |
| Periodic wrap | An angle at −179° and +179° on a smooth map differ by a bounded interpolation error, not by a grid-edge jump |
| Finite-difference check on the shipped example and on the extended peptide | Relative force error under 1e-4 |
| Residue at a chain end | Counted in `skipped_residues`, no NaN |
| GPU feature enabled, CMAP present | Host energy matches the CPU-only energy. No new GPU kernel is required |
| Agent CLI | One JSON object, validate does not create `--output` or `--view` |

## Acceptance

- `CmapGrid` and the force-loop hook are in `gumol-core`, with the topology
  pairing in `radiation::advanced`.
- `gumol cmap check` implements the flags and the force check.
- A simulation TOML with `[[cmap]]` and `pdb_reader = "native"` runs at least
  one MD step and returns schema 2 (this phase does not bump the simulation
  schema).
- Systems without `[[cmap]]` produce the same energy as before, within the
  existing test tolerances.
- `docs/AGENT_CLI.md` documents `cmap check`.
- No CHARMM or Amber parameter file is added to the tree.

## Held for later

A GPU CMAP kernel, reading a CMAP section out of a `prmtop`, and per-residue
map assignment beyond chain and residue-name overrides. Phase 3 does not
move this correction onto the device.
