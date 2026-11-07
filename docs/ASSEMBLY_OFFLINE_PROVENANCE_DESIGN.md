# Assembly offline-analysis provenance

`offline-analysis` and its verifier support the opt-in version 3 assembly
record, alongside version 1 stored-coordinate and version 2 single-molecule
records. They reject unknown record versions. Review this contract with the
[assembly limitations](ASSEMBLY_IMAGING_DIAGNOSTIC_2026-11-07.md) before use.

## Inputs and semantics

The caller supplies a separate, explicit assembly-policy JSON file alongside
the existing selections file. The file identifies a zero-based root atom, one
representative atom for every member molecule, a common maximum bond length,
and bounded undirected links between atoms in different members. No contacts,
components or bounds are inferred. The JSON uses exact binary64 bit encodings
for the bounds: 16 lowercase hexadecimal digits in big-endian bit order;
reject non-finite, nonpositive, negative-zero, ambiguous or out-of-range
values. Require unique members, valid atoms, a connected graph and the existing
orthorhombic and half-cell bounds. Normalize each link by ascending atom index,
sort links lexicographically, reject duplicate endpoint pairs and sort member
representatives by their resolved molecule IDs. Reject unknown policy fields
and duplicate JSON keys; input serialization order is otherwise irrelevant.
The policy-file shape is:

```json
{
  "policy_schema_version": 1,
  "root_atom": 0,
  "member_representative_atoms": [0, 2],
  "max_bond_angstrom_bits": "4000000000000000",
  "links": [
    {"first_atom": 0, "second_atom": 2, "max_distance_angstrom_bits": "4008000000000000"}
  ]
}
```

Indexes are nonnegative JSON integers within the reconstructed system's
atom count; decimal or exponent forms are not accepted. The parser accepts
exactly these fields and policy version 1; it rejects unknown
versions, extra fields, duplicate keys and nonintegral or overflowing indexes.
The illustrative values describe a synthetic graph, not a chemical policy.
The accompanying [structural JSON Schema](schemas/assembly-policy-v1.schema.json)
specifies structural limits for the existing 128-atom controlled-run scope. It
cannot detect duplicate keys after JSON parsing, validate the decoded binary64
values, or establish topology membership, graph connectivity or geometry. It
also treats numeric forms such as `1.0` as integers even though the Rust parser
requires integer tokens. The implementation performs those checks separately.

All resolved atoms used by RMSD, RMSF and Rg must lie in the declared member
components, and each declared member must contribute at least one such atom.
Reconstruct full bonded members and retain the root component's image. Reject
mixed distance, hydrogen-bond and SASA requests until separate coordinate
views have their own contracts. This is per-frame imaging, not no-jump
tracking; a valid link does not prove a physical interface or association.
The first analyzed frame remains the fit reference. Do not change any default
or permit fallback to stored coordinates on a failure.

Cap the policy snapshot at 1 MiB, members at 128 and links at 512, and enforce
the existing controlled-run atom and trajectory limits before allocation.
Reject malformed policies before creating the output directory. The existing
controlled capture is at most 128 atoms; this is not a study-size runner.

## Record fields

Version 3 extends the version 2 source, trajectory, selection, reference, time, report,
state and failure fields unchanged, with `schema_version: 3`,
`coordinate_policy: "anchored-assembly-orthorhombic-v1"` and
`stored_coordinate_policy_accepted: false`. The following fragment is
illustrative only; atom indexes and bounds are not study recommendations:

```json
{
  "assembly_policy": {
    "source": "/path/to/policy.json",
    "size": 123,
    "sha256": "<sha256-of-exact-input-bytes>",
    "digest_matched": false,
    "snapshot": {"path": "/path/to/analysis/assembly-policy.json", "size": 123, "sha256": "<same-sha256>"}
  },
  "reconstruction": {
    "version": 1,
    "method": "bonded-components-explicit-link-graph-per-frame",
    "cell": "fixed-orthorhombic",
    "max_bond_angstrom_bits": "4000000000000000",
    "root_atom": 0,
    "root_molecule_id": 0,
    "members": [
      {"representative_atom": 0, "molecule_id": 0, "atom_indices": [0, 1], "bond_pairs": [[0, 1]]},
      {"representative_atom": 2, "molecule_id": 1, "atom_indices": [2, 3], "bond_pairs": [[2, 3]]}
    ],
    "links": [{"first_atom": 0, "second_atom": 2, "max_distance_angstrom_bits": "4008000000000000"}]
  }
}
```

Record members in ascending molecule-ID order, their atom indexes in topology
order, each bond with ascending endpoints, and bond pairs lexicographically.
Store normalized links in lexicographic endpoint order. The root atom remains
the caller's exact chosen atom even though the imaging algorithm fixes its
component rather than using that atom as its internal reconstruction origin.
Record each component's complete bonded atom and bond lists, including atoms
outside observable selections. The source topology hash and input-bundle
identity remain essential; indexes and bonds alone do not identify chemistry.

Copy the exact policy bytes into a new `assembly-policy.json` snapshot, hash
and sync them as for the selection snapshot, and record both source and local
identity. The optional `--assembly-policy-sha256` pins those exact bytes;
it checks a digest obtained independently, not scientific suitability. Do not
make equivalent JSON encodings share a byte hash. The resolved reconstruction
metadata is separately normalized and must be independently rebuilt from the
snapshotted policy and the verified Amber topology. For a detached text report,
record the policy name, root, component count and policy-snapshot SHA-256 in a
single checked annotation. The full graph remains in the record and snapshot.

## Creation, verification and trust

On creation, verify the existing completed source run and segment, reconstruct
the source topology, parse and snapshot the policy and selections, and validate
the resolved graph. Before each analyzed frame, apply the assembly policy to a
copy of the frame; reject a cell or topology change, invalid bond or link,
ambiguous image or inconsistent cycle. Preserve the trajectory and source
attempt. On failure, leave the record in `failed` state and do not publish a
completed report. Follow the existing rechecks, finalization, sync and
no-replacement publication rules; do not claim protection from concurrent
writers or every filesystem failure.

The verifier must reject unknown versions or policies, malformed fields and
policy/topology/selection mismatches. It rechecks the independently pinned
source record if supplied, source capture and input bundle, topology, segment,
policy and selections snapshots, recorded bond graph and frame boundaries. It
replays the reconstruction validation for every frame and checks the detached
report annotation, integrity, structure, counts and times. It must not claim
to recompute RMSD, RMSF or Rg unless that computation is actually added and
tested. Successful verification means internal consistency with available
bytes, not proof that the report values were generated by the claimed program.

Unpinned hashes detect accidental changes but are not authentication: an
attacker who can rewrite a record and its files can recompute them. Independent
pins for the source record, selections, policy and final analysis record are
needed for integrity against such rewriting, with trust dependent on how those
pins are obtained. Even pinned artifacts do not prove the topology, link graph,
chosen chemistry, numerical model or results are scientifically valid.

## Implementation acceptance checks

Before enabling the mode, cover version 1/2 compatibility and version 3
round-trip; exact binary64 bounds and canonical order; multiple members and
subset selections; malformed, duplicate, disconnected and cyclic policies;
unsupported cells; changed topology, bounds or source files; every-frame
failure with no published report; byte snapshot and independent pin mismatch;
annotation tampering with recomputed report hash; unknown schemas and policy
versions; and legacy JSON stdout, exit-code and validation guarantees. The
independent [synthetic multiframe TRR comparison](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/trr-numpy-reference.json)
checks the recorded pipeline against NumPy, with GROMACS used for trajectory
decoding. Reconstruction of actual study assemblies, independent MD-engine
imaging and production readiness remain separate scientific gates.

## Recorded multiselection comparison

The [multiselection TRR comparison](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/multiselection-trr-reference.json)
extends that check to two seeded 20-frame synthetic runs, at 30 K and 300 K,
with three bonded components crossing the x boundary. It exercises one
six-atom selection and two overlapping four-atom selections, each with its own
fit, Rg, RMSD and RMSF. Both version-3 analyses and all supplied local digest
checks passed. The two temperature settings control the initial conditions;
the resulting displacements are measured from the recorded frames, not
prescribed or treated as a study protocol.

The recorded TRRs contain single-precision positions. The pinned GROMACS build
decoded them to nine-decimal-nm G96 without periodic processing; an independent
NumPy calculation then enumerated bond and link images and used centered fitted
coordinates for RMSF. Across both runs and all selections, the largest
absolute differences were `7.20e-9` Å for Rg, `8.23e-9` Å for RMSD and
`4.96e-9` Å for RMSF, within the prospectively declared `5e-7` Å diagnostic
tolerance. The smallest selection-wise maximum reference RMSF was `0.00151`
Å, above the protocol's `1e-5` Å minimum-motion check. G96 text cannot recover
precision absent from the single-precision trajectories.

The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/MULTISELECTION_TRR_PROTOCOL.md)
and [reproduction script](../research-results/20261030-sod3-cxcr4/validate_multiselection_offline_trr.py)
record conditions and identities. The source and analysis pins were computed
locally for the test and are not independent authentication. GROMACS served
as a trajectory decoder, not an independent simulation or assembly-imaging
reference; these synthetic checks do not validate the study models or sampling.

## Recorded boundary transition

The [boundary-transition diagnostic](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/boundary-transition-reference.json)
recorded synthetic runs in which a component crosses the centered cell's
`+15` Å x plane between saved frames. In the original 300 K condition its
center of mass crossed between steps 4 and 5; its representative atom crossed
between steps 12 and 13. In a closer-start 30 K control, added after observing
the first results, the respective crossings occurred between steps 2 and 3,
and 8 and 9. The three-selection offline analyses were independently checked
against decoded frames; all four conditions agreed within the existing
`5e-7` Å observable tolerance, with largest differences of `7.57e-9` Å for Rg,
`8.71e-9` Å for RMSD and `5.53e-9` Å for RMSF.

The overall diagnostic remains **partial**: the original 30 K condition's
representative atom did not cross during the saved frames, and the later
closer-start 300 K condition's center of mass had already crossed before its
first saved frame. Both conditions and their observable comparisons are
retained. The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/BOUNDARY_TRANSITION_PROTOCOL.md)
distinguishes the original fixture and post-observation control. The
reproduction script exits nonzero for this partial outcome.

The controlled integrator records continuous unwrapped coordinates, so these
are physical crossings of the chosen cell plane, not box-length jumps in the
source TRR. A separately reimaged reference control reconstructed equivalent
root-relative coordinates, but it was not fed to the recorded offline
workflow. Consequently this evidence does not validate handling of a recorded
image jump or establish continuous no-jump tracking. The trajectories are
synthetic and their locally computed digest pins are not independent producer
authentication.

## Wrapped recorded image-jump comparison

The opt-in `--wrap-trajectory` mode writes atom-wise centered orthorhombic
images from a copy of each controlled state. It records that choice in isolated
record schema 2, capture payload 4 and segment metadata 2. The captured MD
state remains unwrapped; final-frame verification applies the declared image
transformation before comparing positions. Existing unwrapped records retain
their earlier versions. The [CLI contract](AGENT_CLI.md) gives the supported
cell and verification limits.

The [wrapped-image diagnostic](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/wrapped-image-jump-reference.json)
uses the previously observed synthetic 300 K crossing as a targeted fixture.
Its recorded wrapped trajectory has a `29.99996` Å jump for atom 4 between
steps 12 and 13, while that atom's unwrapped displacement over the same
interval is approximately `-0.0000393` Å. Default and wrapped runs produced
identical captured state bundles. Version-3 offline assembly analysis and its
digest checks passed; all three selections' Rg, RMSD and RMSF agreed with an
independent reconstruction and centered NumPy reference within `5e-7` Å.
The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/WRAPPED_IMAGE_JUMP_PROTOCOL.md)
records the exact comparison. This one synthetic jump does not demonstrate
continuous no-jump tracking, independent dynamics, or study-model validity.

## Simultaneous multiaxis crossings

The [multiaxis comparison](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/multiaxis-wrapped-reference.json)
records three representative-atom image jumps between steps 10 and 11: the
root on x and the other two components on y and z. It uses one recorded
calibration run to adjust the starting positions, followed by default and
wrapped validation runs. Their captured state bundles matched, and all three
selections' recorded offline Rg, RMSD and RMSF values passed the independent
decoded-trajectory comparison. The root's reconstructed image itself changes
by nearly one cell; the root-relative reference coordinates agree across the
default and wrapped representations.

A separately declared, post-observation [component-center follow-up](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/simultaneous-component-reference.json)
calibrates both atoms in each component. In its recorded wrapped trajectory,
all six atoms have image jumps on their designated axes between steps 10 and
11, and each component's independently computed mass-weighted center crosses
the same plane in that interval. The smallest center-to-plane margin at either
frame is approximately `7.25e-6` Å. Some atoms within a component cross in
opposite directions, so atom jumps alone would not establish its center
crossing. The largest differences from the independent reference across all
selections are approximately `8.10e-9` Å for Rg, `9.42e-9` Å for RMSD and `4.10e-9` Å for
RMSF, within the declared `5e-7` Å limit.

Both checks use seeded, calibrated synthetic fixtures and a single-precision
recorded TRR; GROMACS is used to decode the recorded frames. They do not prove
continuous no-jump tracking, independently simulated dynamics, or study-model
validity. The [representative protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/MULTIAXIS_WRAPPED_PROTOCOL.md)
and [component-center protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/SIMULTANEOUS_COMPONENT_PROTOCOL.md)
describe calibration, tolerances and the locally computed digest pins.

## Wrapped-analysis failure checks

The [failure-path record](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/wrapped-failure-reference.json)
recreates the simultaneous-crossing wrapped fixture as a passing control. It
then derives tighter bond and link bounds from the recorded frames: both allow
the simultaneous image jumps and are first violated at step 20. Each analysis
returns its specific geometry error, writes a failed record and leaves no
published `analysis.txt`. The retained temporary reports contain steps 1–19;
they are incomplete and have no finalization marker.

Two separate near-static, controlled wrapped captures exercise half-cell
ambiguity for a bond and for an assembly link. The exact binary32 trajectory
coordinates place the relevant separation within the implementation's
ambiguity margin. Each produces the corresponding ambiguity error and no
published report. These fixtures do not themselves contain simultaneous
multiaxis jumps.

Wrong source-record and policy digest arguments were rejected before creating
an output directory. Wrong verifier pins and alterations to the source TRR,
offline TRR snapshot and policy snapshot were also rejected. After each
temporary alteration was restored, verification of the original analysis
passed and its checked artifacts retained their original hashes. There is no
separate trajectory-pin argument: the trajectory is bound through the source
record and snapshot identities. The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/WRAPPED_FAILURE_PROTOCOL.md)
and [reproduction script](../research-results/20261030-sod3-cxcr4/validate_wrapped_failure_paths.py)
specify the cases. Locally calculated pins demonstrate consistency checks,
not producer authentication or study-model validity.

## Interrupted wrapped-analysis retry check

The [interruption record](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/interrupted-wrapped-reference.json)
uses the verified simultaneous-crossing wrapped fixture and sends SIGKILL to
offline analysis at five controlled publication boundaries. At four boundaries
the authoritative record remained `prepared`, and verification rejected the
analysis. This included one case where the final report already existed and
another where `record.json.tmp` contained a completed-looking record. After
the completed record's rename, verification passed even though the process was
killed before returning.

For every interrupted directory, retrying into that same directory was
rejected without changing its contents. A fresh retry in a new sibling
directory completed, verified against the locally supplied pins, and produced
report bytes identical to the uninterrupted baseline. The source record,
capture, trajectory, selections and policy retained their original hashes.
The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/INTERRUPTED_WRAPPED_PROTOCOL.md)
and [reproduction script](../research-results/20261030-sod3-cxcr4/validate_interrupted_wrapped_analysis.py)
describe the test-only interposer and the forced short write. These are process
interruptions on one filesystem, not power-loss or concurrent-writer tests. In
particular, verification immediately after a record rename does not prove that
the rename would survive power loss before directory synchronization. The
[CLI retry guidance](AGENT_CLI.md) describes how to handle an interrupted
attempt without treating a filename or temporary record as completion.

## Wrapped-analysis filesystem error injection

The [filesystem-error record](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/wrapped-io-failure-reference.json)
injects one ENOSPC, EIO or EACCES error at each of 14 record, snapshot, report,
publication and synchronization stages. All commands returned structured
errors. Analyses with missing, prepared or failed authoritative records were
rejected by verification; a failed directory sync after the completed record
rename left a currently verifiable completed record. That successful
verification does not prove the failed synchronization was durable.

Some failures left a complete-looking temporary report or a visible final
report while the authoritative record was failed or prepared. Neither was
accepted as a completed analysis. Same-directory retries were rejected without
changing the files; all 14 fresh-directory retries verified and matched the
uninstrumented baseline report. The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/WRAPPED_IO_FAILURE_PROTOCOL.md)
specifies the test-only, single-error interposition and its limits.

The [initial observation](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/wrapped-io-failure-initial.json)
found that a report-write ENOSPC error reached stderr but was omitted from the
JSON message. Offline analysis now preserves available textual panic detail in
its structured error. In the repeated matrix, all 14 injected OS errors were
visible in JSON. The archived initial record refers to the pre-correction
source hashes; it is historical evidence, not a current-tree reproduction.
These tests do not simulate an actual full disk, power loss, concurrency, or
other filesystems.

## Persistent and compound I/O failures

The [compound-error evidence](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/compound-io-failure-reference.json)
covers four failures while publishing a failed record after report linking
fails, plus two failures while recording a persistently failing report write.
Injected call markers establish the order and repeated report failures. All
six JSON errors include both operating-system errors. Five cases left a
`prepared` authoritative record; the failed-record directory-sync case left a
visible `failed` record. All six failed verification. Same-directory retries
left the files unchanged, and fresh-directory retries verified and matched the
baseline. A fully written temporary failed record did not replace the prepared
record when its own sync or rename failed.

The [initial observation](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/compound-io-failure-initial.json)
found that the second error hid the first in all six responses. Offline
analysis now reports both. The initial record is historical evidence with
pre-correction source hashes. The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/COMPOUND_IO_FAILURE_PROTOCOL.md)
describes the injected faults and limits; these tests do not prove real
full-disk, power-loss, concurrent-writer or other-filesystem behavior.

## Original concurrent modification boundaries

The historical [controlled mutation results](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/concurrent-modification-reference.json)
describe the implementation before the additional checks below. They change
one file in place at each of three paused CLI boundaries. During report
writing, changes to the source record, capture, source trajectory or any of
the three local snapshots were detected by analysis. At the later boundary
immediately before report publication, changes to the source record, capture
or local snapshots escaped analysis's preceding checks: the command returned
success, but an independent verification while the mutation remained rejected
the output. A changed temporary report was detected by the published-report
identity check.

During verification, a change made just before opening the report was detected
for the selection, policy, trajectory or report snapshot, and for the analysis
record. Changes to the source record, capture or source trajectory at the same
boundary escaped that invocation because its source check had already run. A
second verification while the changes remained rejected all three. Shared
source bytes were restored, and the baseline and verification-phase outputs
verified again.

These observations are scoped to the tested points and in-place changes.
They do not cover atomic replacement, symlinks, transient changes restored
between checks, other schedules or filesystems. The workflow has no concurrent
writer isolation; successful verification describes checks performed during
the invocation, not an atomic snapshot or protection after it returns. The
[protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/CONCURRENT_MODIFICATION_PROTOCOL.md)
records the boundaries and limits.

## Narrowed windows and remaining races

Analysis now repeats source validation and local snapshot checks after the
report is published and before writing the completed record. Verification
repeats source validation near the end, followed by its existing local
identity and analysis-record checks. This adds I/O and source trajectory
validation; it does not lock any file or establish an atomic view.

The [follow-up mutation results](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/recheck-isolation-reference.json)
show that all 21 modifications at the original test boundaries, including an
additional source-trajectory case, were rejected by the running command. The
same experiment changed six source or local files just before the completed
record rename and six just before verification wrote its response. Those 12
commands returned success, while a separate verification rejected each
persistent change. The [protocol](../research-results/20261030-sod3-cxcr4/gates/20261107/assembly-offline-v3/RECHECK_ISOLATION_PROTOCOL.md)
defines the tested boundaries and limitations.

Preventing arbitrary writers from changing these files during and after the
checks requires isolation enforced outside these sequential rechecks, such as
access control and a trusted snapshot or storage mechanism. Cooperative locks
help only when all writers honor them. A second verification can detect a
persistent change; it cannot prove that files did not change and revert
between reads or remain unchanged after verification returns.
