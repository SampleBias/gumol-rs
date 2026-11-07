# Periodic geometry diagnostic — 07 Nov 2026

This record concerns synthetic diagnostics and an opt-in, bounded offline
analysis mode. It does not change the shared simulation minimum-image operation
or establish study readiness. See the [approved build plan](../dev_archive/docs/BUILD_PLAN_2026-11-07.md)
and [gate ledger](FINAL_PUSH_GATE_LEDGER.md) for scope and evidence.

## Existing triclinic behavior

[`UnitCell::vector_image`](../gumol-core/src/sys/config/cells.rs) maps a
triclinic displacement by independently rounding its fractional components.
That maps into a centered fractional cell but does not guarantee the shortest
Cartesian lattice image for all skewed cells. The regression test in that file
documents the existing result for `a=(10,0)`, `b=(9,4)` Å and fractional
displacement `(0.49,0.49)`: the current image has length approximately
`9.514079` Å, while subtracting `b` gives approximately `2.063419` Å. This is
not an observation from a prepared SOD3 or CXCR4 system.

The shared operation is used by `UnitCell::distance`, angles and dihedrals,
[`Configuration`](../gumol-core/src/sys/config/configuration.rs),
[`System` compute](../gumol-core/src/sys/compute.rs), the
[neighbor list](../gumol-core/src/sys/neighbor.rs), and selected Ewald and Wolf
paths. Analysis distance and hydrogen-bond geometry call the same cell
operations. The radiation site index also uses `vector_image` when comparing
candidate sites; its existing exhaustive site comparison uses that same image
operation and therefore is not an independent nearest-lattice oracle. This list
identifies relevant call paths, not a quantified effect on a particular run.
Any change to shared behavior needs separate force, energy, neighbor-list,
compatibility and performance validation.

[`lattice_diagnostic.rs`](../gumol-sim/src/analysis/lattice_diagnostic.rs)
contains a **test-only** candidate. It bounds lattice translations using face
heights and the norm of an initial image, then compares candidate distances to
an explicit Cartesian lattice enumeration on selected well-conditioned cells.
The diagnostic rejects near-singular cells, fractional coordinates beyond its
declared limit, excessive candidate counts and ties. It is not called by the
engine or the reconstruction path and is not a general triclinic validation.

## Opt-in whole-molecule analysis

`offline-analysis --whole-molecule-max-bond ANGSTROM` selects the version 2
recorded policy described in the [CLI contract](AGENT_CLI.md). It reconstructs
one connected bonded molecule independently in each frame for RMSD, RMSF and Rg.
It does not alter the recorded trajectory or the source simulation, and rejects
mixed requests containing other observable kinds. It does not resolve relative
images between disconnected molecules or make a continuous no-jump trajectory.

The policy requires a finite, unchanged orthorhombic cell and a positive
caller-supplied maximum bond length strictly less than half the shortest cell
length. It checks that all selected atoms belong to one connected molecule,
traverses its complete recorded bond graph in deterministic order, and rejects
ambiguous half-cell images, degenerate or over-bound bonds and inconsistent
cycles. It rechecks the molecule's indexes, bonds and cell for each frame. The
bound and topology are assumptions provided by the caller: successful checks do
not prove an incomplete topology is complete or reveal a real bond that has
traveled by multiple box lengths.

For numerical protection, coordinates farther than `1e6` cell lengths from the
origin are rejected. The implementation uses a conservative margin of
`128 * f64::EPSILON * scale * (atom_count + 1)`, where `scale` is at least one
and covers cell lengths and the selected molecule's coordinate magnitudes. It
rejects a frame if this margin is too large relative to the supplied bound.
These are computational safeguards, not chemically validated bond limits.

The separately written NumPy comparison and TRR round trip use the
predeclared small-fixture tolerances in the build plan. Their inputs, source
hashes, environment and measured differences are recorded with the fixture;
they do not independently validate force fields, real proteins, periodic SASA,
multichain assemblies or the general triclinic case.
