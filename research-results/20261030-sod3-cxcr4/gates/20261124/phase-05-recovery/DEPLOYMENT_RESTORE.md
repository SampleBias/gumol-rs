# Receiving the Phase 5 recovery archive

The archive contains the two published CXCR4 E343D CPU chains at 310.15 K and 330 K, the failed parent-checkpoint attempt, and the Python verifier used for the local closeout. Both chains end at step 4. This procedure checks storage recovery without running the archived simulation executable. A receiving host needs Linux, Python 3.12 or newer, `sha256sum`, and about 2 GiB of free scratch space.

On the receiving host, set `ARCHIVE` to the absolute path of the archive retrieved from the selected store. Set `EXPECTED_SHA256` to the archive digest received through a separately trusted channel. Set `RECEIVE_ROOT` to a fresh absolute directory name on the receiving filesystem. The restore command uses file and directory sync on that filesystem.

```sh
set -eu
: "${ARCHIVE:?}" "${EXPECTED_SHA256:?}" "${RECEIVE_ROOT:?}"
umask 077
printf '%s  %s\n' "$EXPECTED_SHA256" "$ARCHIVE" | sha256sum --check --strict -
mkdir -m 700 -- "$RECEIVE_ROOT"
cd -- "$RECEIVE_ROOT"
python3 -I -m tarfile --filter data --extract "$ARCHIVE" .
mkdir restored receipts
for condition in physiologic thermal; do
    case "$condition" in
        physiologic) pin=8413e0b8111f052d2ccd2921dbea0b9a78ba97f41bd8489c915e17c2615f435b ;;
        thermal) pin=b9eb5a12620e7aa7a0af1a5e2354a0cda766f84020f73a1691c19eea3358e671 ;;
    esac
    python3 -E -s -B phase5/tools/study_backup.py restore "phase5/$condition" "restored/$condition" \
        --record-sha256 "$pin" > "receipts/$condition-restore.json"
    python3 -E -s -B phase5/tools/study_backup.py verify "restored/$condition" \
        --record-sha256 "$pin" > "receipts/$condition-verify.json"
done
python3 -E -s -B phase5/tools/study_attempt.py verify-failure phase5/wrong-parent \
    --record-sha256 cbcee5f6aa5438ae10e222d491473ab9a5aa763d9942cdbdf68e0f6ee9f2c8b0 > receipts/wrong-parent.json
```

Each successful chain receipt must identify its expected terminal digest, two segments, end step 4, and `run_complete: true`. The failure receipt must report `state: failed`, `stage: parent` and the recorded parent-digest mismatch.

For the deployment gate, retain the receipts, receiving host identity, storage location and version or snapshot identifier, retrieval time, and the source of the independent digest. Record the selected store's durability guarantees and test the applicable publication and recovery behavior there. A job that reads from persistent storage can serve as the second host. A native simulation restart has additional host, worker and library compatibility checks.
