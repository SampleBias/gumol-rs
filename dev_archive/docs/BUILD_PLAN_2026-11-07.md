# Build plan — 07 Nov 2026

**Status: approved by the user on 07 Nov 2026; supported implementation and an
initial synthetic GROMACS comparison complete.** This plan continues the approved
SOD3/CXCR4 direction without authorizing study production. The starting commit
is `0f3d6fc236ecd442e1776153163a83b40af89c84` on local `main`; the working
tree was clean when this plan was drafted. The last push to GitHub was verified
on 06 Nov. The plan does not claim that the remote or host will remain unchanged.

## Review of progress at the start of the plan

- The manuscript at `~/Downloads/Scimed_Gumol.pdf` remains available and its
  SHA-256 still matches the recorded
  `81305b331d7134f6f62e9b77c8e7243d4ba075875148b6377a847f18f8b04cdb`.
- The repository now has isolated smoke run records, input and executable
  identity checks, a bounded controlled Amber capture, one recorded TRR segment,
  and an offline analysis path that reconstructs Amber topology and records
  selection, trajectory and report identities. Saved offline results have a
  separate integrity and consistency verifier. These are diagnostic paths, not
  a complete production runner or restart system.
- On 07 Nov, `cargo test -p gumol-sim --lib analysis::` passed 23 tests;
  `cargo test -p gumol --test agent-cli offline_ --release` passed two tests;
  and `cargo test -p gumol-core --lib vector_image` passed one test. They
  emitted existing compilation warnings and do not independently validate
  study trajectories or general triclinic minimum-image geometry. The broader
  06 Nov evidence is in the [gate ledger](../../docs/FINAL_PUSH_GATE_LEDGER.md).
- The current offline path uses stored coordinates. RMSD, RMSF and Rg do not
  reconstruct split molecules; SASA does not use periodic occluders. The
  stored-coordinate acknowledgement is explicit and does not make these
  results scientifically validated. The controlled capture is limited to CPU,
  fixed-cell Amber, at most 128 atoms and 10,000 steps, unconstrained
  velocity-Verlet and CSVR; it does not resume or represent the study scale.
- Prepared and audited SOD3/CXCR4 models, metal parameterization, membrane and
  constrained-pressure validation, frozen endpoint and ranking rules, and
  independent observable validation remain open. No candidate production
  trajectories, ranking, biological efficacy results or study gate passes are
  claimed.

## Review finding: skewed periodic cells

[`UnitCell::vector_image`](../../gumol-core/src/sys/config/cells.rs) rounds each
fractional component separately. For a skewed triclinic cell, that operation
does not always select the shortest Cartesian lattice image. For example, take
two cell vectors `a = (10, 0)` Å and `b = (9, 4)` Å and fractional displacement
`(0.49, 0.49)`. Component rounding leaves a displacement of about `9.514` Å;
subtracting `b` gives an image of about `2.063` Å. This is an analytic
counterexample to treating component rounding as a general nearest-image
algorithm, not a measurement on a prepared study system. The current
triclinic site-index test compares against an exhaustive search over sites that
uses the same `vector_image` operation; it does not independently establish
the nearest lattice image.

The shared operation is used beyond offline analysis, including distances,
hydrogen-bond geometry and parts of force and neighbor calculations. Its
actual impact depends on the cell and coordinates. Do not silently change this
shared scientific behavior as part of an analysis-only feature. First document
the affected call paths and establish independent geometry tests; any broader
engine correction needs its own compatibility, force/energy and performance
assessment.

## Proposed 07 Nov build sequence

### 1. Specify and test the geometry boundary

1. Add a focused regression fixture documenting the skewed-cell counterexample
   without leaving the normal test suite intentionally failing, and enumerate
   the shared callers affected by a change. Compare a candidate
   nearest-lattice implementation with an independently implemented bounded
   exhaustive oracle on declared, well-conditioned test cells. Include ties,
   cells outside the supported bound and large or non-finite inputs; reject
   ambiguous or unsupported cases rather than silently choosing an image.
2. Define the first reconstruction contract for a **single connected molecule
   in a finite fixed orthorhombic cell**. Reconstruct the whole bonded component
   before applying a selection. Preserve atom order, topology and original
   trajectory bytes. The caller must explicitly provide and record a reviewed
   bond-length bound below half the shortest periodic repeat distance; ties,
   inconsistent bond cycles, missing connectivity, invalid cells and selections
   spanning disconnected components fail closed. The bound is an input
   assumption, not proof that an incorrectly supplied topology is complete or
   that an actual bond did not span multiple images.
3. Define this as frame-by-frame molecular wholeness, not a continuous
   no-jump trajectory. Global diffusion and relative imaging of multiple
   molecules are outside the first contract. In particular, independently
   reconstructing four disconnected SOD3 chains does not establish the
   tetramer's relative arrangement.

**Acceptance:** a written contract and regression tests reproduce the geometry
finding, distinguish the supported cell domain from unsupported cells, and
leave existing force and trajectory behavior unchanged. For small deterministic
double-precision fixtures with coordinates below 50 Å and non-degenerate fits,
the proposed implementation tolerances are `1e-9` Å for reconstructed bond
vectors and `1e-8` Å for analytic RMSD, RMSF and Rg checks. These are software
fixture tolerances, not study or biological acceptance thresholds. Record the
tests and tolerances before inspecting their results.

### 2. Implement opt-in offline reconstruction

1. Add the reconstruction logic in the owning simulation/analysis crate and
   connect it to the recorded offline workflow. The existing stored-coordinate
   mode remains available and unchanged. Reconstruction must be explicitly
   selected, with its mode, supported cell domain, bond-length bound and
   resolved molecule/atom identity recorded in the analysis provenance.
2. Apply reconstructed coordinates only to RMSD, RMSF and Rg. Preserve the
   original coordinate view for distances, hydrogen bonds and SASA; if the
   implementation cannot safely separate views, reject mixed-mode requests
   instead of changing those observables silently. SASA still needs its own
   explicit stored-coordinate acknowledgement and periodic-occlusion work.
3. Preserve existing version 1 offline records and verifier behavior. Introduce
   an appropriate new record/schema version before any incompatible change,
   update both creation and verification, and keep CLI JSON and exit-code
   behavior documented and non-interactive.

**Acceptance:** wrapped and equivalent whole-coordinate fixtures agree for
the supported single-molecule cases; a molecule crossing a boundary retains
stable fitted RMSD/RMSF and Rg. Tests cover invalid/ambiguous inputs, cycles,
disconnected selections, preserved original inputs, non-target observables,
version compatibility, provenance and failed-analysis handling. Existing
stored-coordinate results and `--validate` behavior must not change silently.

### 3. Independent comparison and evidence

1. Compare the supported synthetic outputs with a separately written NumPy
   reference for unwrapped coordinates, Kabsch alignment and mass-weighted Rg.
   Record the fixture, units, seeds if any, software versions and tolerances
   before running comparisons. Include a short TRR round trip with a proposed
   `1e-4` Å fixture tolerance for coordinates below 50 Å to account for
   format rounding; this is not a scientific acceptance threshold.
2. Seek a reproducible independent molecular-dynamics reference, preferably a
   pinned GROMACS environment, for the same cases. On this 07 Nov check,
   NumPy 2.5.4 is available, but `gmx`, `gmx_d`, MDAnalysis and MDTraj were
   not found in the checked locations. If a reference environment is not
   available, complete the local and NumPy work and record the external
   comparison as **open**; do not substitute a skipped test for a pass. Record
   the independent reference's output precision and predeclare its comparison
   tolerance before evaluating results.
3. Update the gate ledger and user-facing documentation with actual commands,
   revisions, results, failures, assumptions and limitations. Do not infer
   production readiness from the small fixtures.

### 4. Verify and hand off

Run narrow checks first, then the applicable broader checks:

```sh
cargo test -p gumol-core --lib
cargo test -p gumol-sim --lib
cargo test -p gumol-input
cargo test -p gumol --test agent-cli --test run-record --release
cargo fmt --check
cargo clippy --workspace --exclude gumol-gpu --lib --bins
cargo test -p gumol --tests --release
```

Run PME-enabled library checks if shared geometry or feature-gated behavior is
changed. Report warnings and ignored tests, and do not describe CPU-only tests
as GPU validation. Preserve the BSD license, attribution, existing user
changes and repository hygiene. No production trajectories or generated
simulation outputs are to be committed.

## Explicit stopping points and later work

- **Triclinic reconstruction:** keep unsupported until the nearest-image
  algorithm and its supported cell domain pass independent tests. Any global
  change to `vector_image` requires separate review of forces, energy,
  neighbor lists and other consumers.
- **Multicomponent complexes:** do not claim SOD3 tetramer or receptor–partner
  assembly reconstruction until an explicit, tested relative-imaging policy is
  designed and reviewed.
- **Periodic SASA, actual prepared models, independent observable references,
  constrained pressure, full recovery, pilot capacity and frozen statistical
  decisions:** remain separate open gates. Do not start the 80-trajectory study
  screen or infer candidate rankings or efficacy from these diagnostics.
- At handoff, report what was actually completed, remaining failures and the
  next proposed build item. Commit or push only when requested.
