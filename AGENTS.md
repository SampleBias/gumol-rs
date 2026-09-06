# AGENTS.md

This file is the operating guide for coding agents working in this repository.

## Project map

- `gumol-core`: systems, topology, units, potentials, force/energy computation
- `gumol-sim`: MD/MC/minimization, outputs, cascade and radiation workflows
- `gumol-input`: TOML parsing and configuration construction
- `gumol-gpu`: optional CUDA force provider
- `src/main.rs`: user and automation CLI
- `tests/data`: reusable integration fixtures
- `docs/AGENT_CLI.md`: stable machine-interface contract

Keep domain logic in the owning crate. Keep CLI policy and serialization in the
root binary. Do not make the CPU build depend on CUDA.

## Fast verification

Run the narrowest relevant checks first:

```bash
cargo check -p gumol --bin gumol
cargo test -p gumol --test agent-cli
cargo test -p gumol-input
cargo test -p gumol-sim --lib
cargo test -p gumol-core --lib
```

Before handing off broad changes:

```bash
cargo fmt --check
cargo clippy --workspace --exclude gumol-gpu --lib --bins
cargo test -p gumol --tests --release
```

GPU tests require CUDA and may skip on CPU-only hosts. Do not report a skipped
GPU test as proof that GPU execution passed.

## CLI compatibility

The legacy form `gumol INPUT.toml` must remain supported. For agent usage,
preserve these invariants:

- `--output-format json` writes exactly one JSON object to stdout;
- logs and diagnostics go to stderr in JSON mode;
- exit codes follow `docs/AGENT_CLI.md`;
- add a new `schema_version` before making incompatible JSON changes;
- `--validate` must not create or truncate configured simulation outputs;
- commands must remain non-interactive.

Add or update `tests/agent-cli.rs` whenever this contract changes.

## Session handshake

When the user says "connect to the layer", "connect to the CLI",
"connect to the CLI layer", or "connect to the agentic CLI layer", run
`.cursor/skills/connect-cli-layer/scripts/connect.sh` and, on success, reply
exactly: `All connected, ready for work.` Do not start analysis until asked.
See `.cursor/skills/connect-cli-layer/SKILL.md`.

## Repository hygiene

- Do not commit trajectories, generated energy files, binaries, or `target/`.
- Preserve the BSD-3-Clause `LICENSE`, Lumol attribution, and `AUTHORS` file.
- Binary release archives must include `LICENSE`, `AUTHORS`, and `README.md`.
- Avoid changing scientific defaults silently; expose overrides explicitly and
  document whether a workflow is a smoke test or scientifically parameterized.
