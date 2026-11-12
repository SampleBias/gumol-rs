# Restart segment and output safety

The revised [isolated checkpoint patch](npt-restart-candidate-v2.patch)
adds non-overwriting checkpoint publication, permits only explicitly
resume-safe outputs for a resumed segment, rejects a zero-step resume and
prevents running the same resumed simulation a second time. The existing
constraint-history writer is resume-safe because it creates a fresh file and
never replaces one. Custom outputs must make the same guarantee themselves;
their constructors can still have side effects before an output is attached,
so callers must select safe constructors and distinct paths. Output continuity
is not stored inside the checkpoint.

The Rust regression checks an actual constrained split run with separate
histories: the first ends at step 5, the second begins at step 5 and ends at
step 8, and constraint targets agree. It also checks that trying to reuse the
checkpoint or history path does not change the existing bytes, that an
unapproved output is rejected before setup, and that a second run on the same
resumed simulation is rejected. All 276 applicable simulation-library tests
passed in the isolated copy, with one ignored. The three new pass-by-value
Clippy warnings in v1 were removed; the workspace Clippy command still emits
pre-existing warnings.

The [segment auditor](../../../../../scripts/phase2_npt_segment_audit.py)
checks a manifest's ordered history/checkpoint files, hashes, contiguous step
boundaries, constraint targets and input identities. It uses a separately
built [checkpoint inspector](npt-checkpoint-inspect.rs) to verify the
checkpoint envelope, component bindings and recorded counters. The auditor
currently requires a run starting at step and time zero, with one barostat
schedule step per MD step. The manifest and inspector must themselves come
from a trusted, recorded run. A manifest's claim that a segment used the prior
checkpoint is not independent proof of that causal use.

An end-to-end [small-system fixture](npt-segment-smoke.rs) produced two
constraint histories and two checkpoints, which the auditor accepted. Its
manifest SHA-256 is
`51b899f08c0d18361d834ff5b75186a24365864fb13733c0dd32978098ed7068`,
and the audit SHA-256 is
`50cd62efbd59163995f2bf34724658fb67527cc0bf4673f7e6f810198684460a`.
The inspector rejected a separate deliberately corrupted checkpoint. Python
tests cover valid chaining and rejection of tampering, altered targets, broken
lineage, reused paths and an unexpected inspector. A second
[small-system fixture](npt-segment-frames-smoke.rs) also writes separate,
non-overwriting structural-frame files and verifies their cadence and exact
boundary agreement using `--require-frames`. Its manifest SHA-256 is
`78d59f83fd3675862586a591c8868e35e725383be56833f3306440e66c4bd08f`;
the frame-only audit SHA-256 is
`2ff5fd1494c2a8fef87927ed720929207dc62c73633b3332b2e7bd62c4baecb7`.
Seven original Python tests cover these cases, including a deliberately changed
boundary frame and a hard-link alias. The audit also records its own source and
helper hashes; the earlier audit files remain available. These are workflow
checks, not physical equilibration or evidence of a production-ready GPU path.

A further [small-system fixture](npt-segment-trials-smoke.rs) forwards the
normal MD propagator while writing each actual pressure proposal to a fresh
file. Its two segments include frames, constraint histories, checkpoints and
trial records. With `--require-frames --require-trials`, the auditor verified
their timing, hashes, boundaries and Metropolis decisions. Its manifest
SHA-256 is `76dc9ef67ed6ea6607bc345972a970b961dd07ff23167c0b866aec72acbb78c8`;
the audit SHA-256 is
`752d2c8232d1b476ea5d97f17532583496196660e6fefa565cdcf4c3191a2744`.
All four proposals in this smoke happened to be accepted; a separate Python
test checks rejection and detects a deliberately wrong decision. Eight Python
tests now cover the audit. This fixture demonstrates a recording pattern; it
is not itself the full-membrane pilot driver. The separate
[pilot preparation](NPT_MEMBRANE_PILOT_PREPARATION_20261112.md) records the
full-system driver smoke and its outstanding gates.

Each manifest segment records `start_step`, `end_step`, the preceding
`start_checkpoint_sha256` (null for the first segment), and relative `history`
and `checkpoint` paths with SHA-256 digests. A manifest with
`frame_interval_steps` also records a separate `frames` artifact per segment;
`--require-frames` enforces its presence. A manifest with
`pressure_interval_steps` similarly records `trials`, and `--require-trials`
requires their validation. To repeat the completed audit with both locally:

```bash
python3 scripts/phase2_npt_segment_audit.py \
  --manifest dev_archive/generated/phase2-recovery-20261110/npt-segment-trials-smoke-v1/manifest.json \
  --inspector dev_archive/generated/phase2-recovery-20261110/npt-restart-candidate-v2/target/release/examples/phase2_npt_checkpoint_inspect \
  --require-frames --require-trials \
  --output /tmp/phase2-npt-segment-audit-repeat.json
```

The output file is created exclusively; choose another path if it already
exists. The audit checks saved-frame structure, cadence and exact segment
boundaries. It does not prove the manifest's causal claim that the next
segment used the cited checkpoint or establish physical sampling quality.

The revised patch is still isolated while the water study has its source lock.
Its [short POPC/WALP restart check](npt-restart-membrane-validation-v2.json)
passed for both systems: maximum position errors were `7.49e-12` and
`9.80e-12 nm`, maximum velocity errors were `3.11e-10` and `4.08e-10 nm/ps`,
cell errors were zero, and all sampled constraints passed. The manifest
SHA-256 is `769d0335dabc350d63ebb05d7105dda8e5e23a9fec7315c50308a9d7fc012cdd`;
all 10 recorded outputs matched their hashes. All 62 agent-CLI tests and the
input-crate test suite passed in the isolated copy. Retain the earlier v1
result and all failures. Promotion,
longer restart trials and a pilot still depend on completion and assessment of
the water cases and on a separately specified output and resource plan.
