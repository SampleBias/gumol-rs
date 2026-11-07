# Explicit assembly imaging diagnostic — 07 Nov 2026

This contract was declared before implementing or inspecting the diagnostic
tests. It is an analysis building block, not a production study policy.
A caller must select and review actual molecule
identities, links, bounds and topology; successful checks cannot establish that
a particular physical assembly is present.

## Supported contract

- A finite, fixed orthorhombic cell and at least two explicitly listed bonded
  molecules. One representative atom identifies each component; a root atom
  identifies the component whose reconstructed image stays fixed. The existing
  bounded `WholeMolecule` policy reconstructs each complete bonded component
  independently with an explicit, common maximum bond length.
- The caller explicitly supplies an undirected, connected graph of atom-pair
  links between the listed molecules. Each link carries a positive maximum
  separation in Å, strictly below half the shortest cell length. Links are
  geometric assumptions, not bonds, inferred contacts or evidence of a stable
  physical interface. No unspecified molecules are moved.
- For each frame, use the unique nearest orthorhombic image of each linked atom
  pair to translate whole components by lattice vectors relative to the root.
  Reject half-cell ties, degenerate links, distances at or above the declared link bound, duplicate
  links, missing or duplicate components, disconnected graphs, non-finite or
  numerically unsupported inputs, changed topology or cell, and inconsistent
  graph cycles. Do not guess an alternative configuration when checks fail.
- Return a coordinate copy; never mutate the input system. The result depends
  on the explicit root, graph, atom identities and bounds. Changing the root
  can change the assembly's global lattice translation. The algorithm does not
  choose contacts, infer oligomerization, identify dissociation, perform
  continuous no-jump tracking, handle triclinic cells or assess periodic SASA.
  A short nearest distance cannot prove that the true component occupied that
  image, and incorrect topology or links can yield a plausible wrong assembly.
  The inherited topology checks cover molecule indexes and bond lists, not
  chemical identities, masses or the completeness of the original topology.

## Prospective fixture checks

Use deterministic orthorhombic fixtures with coordinates below 50 Å, and
declare `1e-9` Å for reconstructed coordinate and link-vector comparisons and
`1e-8` Å for assembly Rg comparisons. Exercise two and four components, boundary
crossings, independent lattice translations, a spectator molecule, a graph
cycle and a globally translated root. A separate small Cartesian enumeration of
the 27 neighboring orthorhombic images will check accepted link vectors.
Explicitly reject half-cell ties, excessive separation, bad bounds, duplicate or
disconnected membership/links, inconsistent winding cycles, changed cell or
topology and non-finite coordinates. Confirm the source coordinates are
unchanged. These are diagnostic software tolerances, not study thresholds.

The offline workflow now supports this policy via an explicit snapshotted
assembly policy and version 3 record. It checks the policy on every frame at
analysis and verification time. Independent MD-engine comparison and review
of actual scientific selections remain open.

## Implementation and limits

The opt-in [`AnchoredAssembly`](../gumol-sim/src/analysis/assembly.rs) API
implements this graph policy in the simulation analysis crate. It uses a
numerical margin of `128 * f64::EPSILON * scale * (member_atom_count +
link_count + 1)`, where `scale` covers member coordinate magnitudes and cell
lengths; it rejects bounds that cannot be resolved at that scale. This is in
addition to each component's whole-molecule checks. The current implementation
copies full-system coordinates while reconstructing each component; it has not
been benchmarked for a study-sized system. A caller is responsible for saving
the input policy and checking the suitability of any downstream observable.

The [synthetic Rust tests](../gumol-sim/src/analysis/assembly_tests.rs) exercise
the prospective cases above, including all three axes and two conflicting
atom-pair links between the same components. Their bounded 27-image oracle is
an independently written calculation in the same test suite, not an independent
MD-engine comparison. A separate Python/NumPy exhaustive assembly comparison
now passes the [declared synthetic fixtures](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/numpy-enumeration-reference.json).
It is not a separate MD engine. The existing single-molecule GROMACS check does
not test assembly imaging. No SOD3 or CXCR4 configuration, production topology
or continuous trajectory has been validated by this work. The
[offline provenance contract](ASSEMBLY_OFFLINE_PROVENANCE_DESIGN.md) describes
the recorded policy and its trust limits.

## Direct GROMACS imaging comparison

The [cross-engine evidence](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/gromacs-assembly-reference.json)
uses double-precision GROMACS 2024.5 `trjconv -pbc whole` followed by
`-pbc cluster`, with the same static synthetic frames, bonds and equal masses
used by Gumol. In the compact two-component case, root-relative positions and
link vectors agreed within `0.021` Å, and Rg, fitted RMSD and RMSF agreed
within `0.02` Å. The maximum RMSF difference was `0.000464` Å; GROMACS wrote
its RMSF values to four decimal places in nm. These are fixture tolerances.

The wider three-component star probe produced different relative images. For
the root-to-component link with a 9 Å bound, Gumol's explicit graph selected
an image at approximately 8.03 Å, while GROMACS's cluster image placed that
component approximately 12.02 Å away. The relative coordinates differ by
one 20 Å cell vector. This is an observed policy difference: `cluster` uses an
iteratively updated cluster center and does not enforce Gumol's supplied
atom-pair graph. It does not establish that either image is physically correct
for a real assembly.

GROMACS returned non-finite fitted RMSF for five of six atoms in the original
rigid-translation star probe, despite exiting successfully. A post-observation
`-nofit` diagnostic returned finite values but includes translation and is not
equivalent to fitted RMSF. A separately specified post-observation non-rigid
follow-up returned finite fitted RMSF and the same image-policy difference; it
does not establish the cause of the original non-finite values. The comparison
record is therefore **partial**, and its script exits nonzero; the compact-case
agreement is recorded separately. These are two-frame synthetic GRO checks,
not independent MD simulations, study-model validation or a general proof of
either imaging policy.

## Fitted RMSF precision diagnostic and expanded fixtures

The [precision diagnostic](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/rmsf-precision-diagnostic.json)
recreated the rigid star probe at 1, 2, 3, 5, 10, 20 and 100 frames. Fitted
GROMACS RMSF was non-finite for counts 2, 3, 5, 10 and 100 in every tested
representation; counts 1 and 20 were finite. All no-fit controls were finite.
Matched-coordinate G96 and double-precision TRR controls, added after the
initial observation, reproduced the GRO non-finite atom indexes at every
count. Changing among these formats did not remove the pattern for this
fixture, but the controls do not establish the internal numerical cause. The diagnostic
remains `partial` and exits nonzero.

Separately, the [expanded comparison](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/representative-gromacs-reference.json)
passed its prospective tolerances for five static frames each of a 12-atom
synthetic trimer and a 16-atom synthetic tetramer, with four bonded atoms per
component. GROMACS and Gumol selected the same relative images in both compact
fixtures; maximum Rg, fitted RMSD and fitted RMSF differences were about
`4.91e-6`, `3.68e-7` and `4.73e-4` Å. These are still small artificial
systems, not prepared protein assemblies or independent dynamics simulations.

## Fitted RMSF numerical mechanism

The follow-up [runtime evidence](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/rmsf-moment-reproduction.json)
identifies the mechanism for this fixture and pinned AVX2 double-precision
build. The official [GROMACS 2024.5 source release](https://zenodo.org/records/14732103)
accumulates the mean and second moment of fitted coordinates and computes a
variance as the second moment minus the squared mean, then takes the square
root of the sum of its three diagonal components. When the real fluctuation is
close to zero, rounding in those nearly equal terms can make that sum negative.
The published archive checksum and the extracted source hash were checked;
the upstream archive alone does not establish the exact conda build sources or
compiler options.

The diagnostic interposes on the pinned fitting routine and records its actual
post-fit coordinates. It also records negative square-root arguments at the
pinned binary's RMSF output call site; the instrumented and uninstrumented
output files are byte-identical. The binary's relevant arithmetic uses fused
multiply-add operations. A reconstruction using that rounding reproduced all
17 observed negative arguments exactly and matched the non-finite atom indexes
for all seven counts. A centered calculation on the same fitted coordinates
returned non-negative variances. The observed number of affected atoms was 0,
5, 2, 3, 5, 0 and 2 for 1, 2, 3, 5, 10, 20 and 100 frames, respectively.
Finite counts are consistent with rounding changing sign; they are not proof
that all internal variances were measured. The original cross-engine comparison
remains partial, and this follow-up does not validate study models, dynamics,
or other GROMACS builds. Reproduce using the [diagnostic script](../research-results/20261030-sod3-cxcr4/reproduce_gromacs_rmsf_moments.py)
and its [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/RMSF_SOURCE_PROTOCOL.md).

## Controlled non-rigid RMSF amplitudes

The [amplitude comparison](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/rmsf-amplitude-comparison.json)
examined a different, compact six-atom fixture with 2, 5 and 20 frames and
peak single-atom displacements from zero through `0.1` Å. The input frames
were G96, converted to double-precision TRR and checked by G96 round-trip.
Gumol and an independently written NumPy SVD reference used the decoded
coordinates and the same fit reference. Gumol's maximum absolute difference
from the centered reference over all 27 conditions was `2.39e-15` Å, within
the prospectively declared `1e-8` Å diagnostic tolerance.

GROMACS had non-finite values in 8 conditions and relative errors over 1% in
9 conditions; 12 conditions had either issue. The relative calculation
excludes reference values at or below `1e-12` Å, so the three rigid controls
are evaluated for non-finite values but not assigned meaningful relative
errors. At displacements of `1e-8` and `1e-7` Å, some GROMACS values were
non-finite; at `1e-6` Å they were finite but some differed by over 1%. For this
fixture, the three tested frame counts at `1e-5` Å and above were finite and
all comparable atoms were within 1%. These amplitudes are fixture-specific,
not general numerical or scientific thresholds.

GROMACS's standard RMSF text rounds to `0.001` Å. The comparison therefore
captures the unrounded output argument at a call site in the pinned binary;
the instrumented and ordinary output files are identical. The two engines
consume the same already-imaged compact frames, so this is an observable
comparison, not another test of their assembly imaging policies. The
[protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-imaging/RMSF_AMPLITUDE_PROTOCOL.md)
and [reproduction script](../research-results/20261030-sod3-cxcr4/compare_rmsf_amplitudes.py)
record the conditions and limits. These static synthetic tests do not validate
study models, forces, dynamics or other GROMACS versions.
