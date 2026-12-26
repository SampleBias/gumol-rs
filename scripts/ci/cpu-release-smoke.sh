#!/bin/sh
# Build and exercise the CPU PME release targets from a full checkout.
set -eu
cd "$(dirname "$0")/../.."
root=$(pwd -P)
python=${PYTHON:-python3}
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$root/target}
case "$CARGO_TARGET_DIR" in
    /*) ;;
    *) CARGO_TARGET_DIR="$root/$CARGO_TARGET_DIR" ;;
esac
export LC_ALL=C CARGO_TERM_COLOR=never RAYON_NUM_THREADS=1

cargo build --locked --release -p gumol --no-default-features --features pme \
    --bin gumol --example study_segment --example study_core_rmsd
"$CARGO_TARGET_DIR/release/gumol" --version

# libtest exits successfully even for a filter matching no tests.
checkpoint_test=recovery::tests::envelope_writers_preserve_escaped_payload_bytes_and_newline
log=$(mktemp)
trap 'rm -f "$log"' EXIT
if cargo test --locked --release -p gumol-sim --lib "$checkpoint_test" -- --exact >"$log"; then
    cat "$log"
else
    cat "$log" >&2
    exit 1
fi
grep -Fxq "test $checkpoint_test ... ok" "$log"
grep -Fq 'test result: ok. 1 passed; 0 failed; 0 ignored;' "$log"

export PHASE5_WORKER="$CARGO_TARGET_DIR/release/examples/study_segment"
export PHASE5_RMSD_READER="$CARGO_TARGET_DIR/release/examples/study_core_rmsd"
test -x "$PHASE5_WORKER"
test -x "$PHASE5_RMSD_READER"
export PYTHONPATH="$root/scripts"
"$python" -B - <<'PY'
import unittest

prefix = 'test_study_attempt.StudyAttemptTests.'
names = [prefix + name for name in (
    'test_checkpoint_lineage_exact_replay_and_local_restore',
    'test_rmsd_readback_uses_native_timestep_not_cadence',
)]
suite = unittest.defaultTestLoader.loadTestsFromNames(names)
result = unittest.TextTestRunner(verbosity=2).run(suite)
if (not result.wasSuccessful() or result.testsRun != len(names)
        or result.skipped or result.expectedFailures):
    raise SystemExit('Native recovery smoke did not pass every required test')
PY
printf '%s\n' 'CPU release smoke passed: buffered envelope, fresh-process restore, and native RMSD.'
