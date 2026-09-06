---
name: connect-cli-layer
description: >-
  Hands off the gumol agentic CLI after a fast JSON validate. Use when the user
  says connect to the layer, connect to the CLI, connect to the CLI layer,
  connect to the agentic CLI layer, or asks to attach the gumol CLI for
  analysis.
---

# Connect CLI layer

Handshake only. Do not start SOD3, radiation, or long runs.

## Steps

1. From the repo root, run:

```bash
.cursor/skills/connect-cli-layer/scripts/connect.sh
```

2. Require exit `0` and one stdout JSON object with `"status":"ok"` and `"operation":"validate"`.
3. On success, reply with exactly:

All connected, ready for work.

4. On failure, say the CLI layer is not ready and quote the script error. Do not claim connected.
5. After a successful handshake, keep using `docs/AGENT_CLI.md`: `--output-format json`, logs on stderr, `--validate` before compute, `--steps` for bounded runs.

## Do not

- Validate or run `SOD3.pdb` / Downloads smoke inputs during handshake
- Run the full test suite unless the user asks
- Rebuild if `target/debug/gumol` or `target/release/gumol` already exists
