#!/usr/bin/env bash
# Fast gumol agent-CLI handshake. Prints one JSON object on stdout.
set -euo pipefail

ROOT="$(git rev-parse --show-toplevel 2>/dev/null || true)"
if [[ -z "${ROOT}" || ! -f "${ROOT}/src/main.rs" || ! -f "${ROOT}/docs/AGENT_CLI.md" ]]; then
    echo "error: run this from the gumol-rs checkout" >&2
    exit 1
fi

BIN=""
if [[ -x "${ROOT}/target/debug/gumol" ]]; then
    BIN="${ROOT}/target/debug/gumol"
elif [[ -x "${ROOT}/target/release/gumol" ]]; then
    BIN="${ROOT}/target/release/gumol"
else
    cargo build -p gumol --bin gumol --manifest-path "${ROOT}/Cargo.toml" >&2
    BIN="${ROOT}/target/debug/gumol"
fi

FIXTURE="${ROOT}/tests/data/md-helium/nve-verlet.toml"
if [[ ! -f "${FIXTURE}" ]]; then
    echo "error: missing handshake fixture ${FIXTURE}" >&2
    exit 1
fi

OUT="$("${BIN}" --validate --quiet --output-format json "${FIXTURE}")"
STATUS="$?"
if [[ "${STATUS}" -ne 0 ]]; then
    echo "error: gumol validate exited ${STATUS}" >&2
    printf '%s\n' "${OUT}" >&2
    exit "${STATUS}"
fi

LINE_COUNT="$(printf '%s\n' "${OUT}" | grep -c . || true)"
if [[ "${LINE_COUNT}" -ne 1 ]]; then
    echo "error: expected one JSON object on stdout, got ${LINE_COUNT} lines" >&2
    printf '%s\n' "${OUT}" >&2
    exit 1
fi

case "${OUT}" in
    *'"status":"ok"'*'"operation":"validate"'* | *'"operation":"validate"'*'"status":"ok"'*)
        printf '%s\n' "${OUT}"
        ;;
    *)
        echo "error: validate JSON missing status=ok operation=validate" >&2
        printf '%s\n' "${OUT}" >&2
        exit 1
        ;;
esac
