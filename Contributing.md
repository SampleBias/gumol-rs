# Contributing to Gumol

Gumol is a radiation-environment molecular dynamics engine, forked from [Lumol](https://github.com/lumol-org/lumol). Thank you for helping improve it.

## Bug reports and feature requests

Open an [issue](https://github.com/SampleBias/gumol-rs/issues). For bugs, include what you ran, what you expected, what happened, and a minimal input file or code snippet when possible.

## How to contribute

- Documentation and examples
- Tests and validation (CPU/GPU agreement, radiation smoke tests—see [doc/VALIDATION.md](doc/VALIDATION.md))
- Bug fixes and performance work on MD, GPU, or radiation subsystems
- New potentials or algorithms (open an issue first for large design changes)

Pull requests are welcome against the default branch of [gumol-rs](https://github.com/SampleBias/gumol-rs).

## Local setup

```bash
git clone https://github.com/SampleBias/gumol-rs.git
cd gumol-rs   # or the repository root if named differently
cargo build --release
```

Optional CUDA build:

```bash
cargo build --release --features gpu
```

If you use [mise](https://mise.jdx.dev/) and see “config file not trusted” for `mise.toml`, run `mise trust` once in this directory (see [mise trust](https://mise.jdx.dev/cli/trust.html)). Chemfiles builds may require `cmake` on your PATH.

## Tests (before you push)

Run the same checks CI runs:

```bash
cargo fmt --check          # uses nightly rustfmt from rust-toolchain / CI; or: cargo +nightly fmt --check
cargo clippy --workspace --lib --bins
cargo test -p gumol-core --lib
cargo test -p gumol-gpu --lib
cargo test -p gumol-sim --lib 'radiation::'
cargo test -p gumol --tests --release
```

Optional GPU regression (needs NVIDIA + CUDA):

```bash
cargo test -p gumol --features gpu --test gpu-lj-agreement --release
```

The `gumol-input` integration harness (`cargo test -p gumol-input --test input`) depends on legacy `rustc-test` and may not compile on current Rust; treat input TOML tests as best-effort until that harness is replaced.

## Formatting

This repo’s [rustfmt.toml](rustfmt.toml) uses options that require **nightly** `rustfmt` (e.g. `error_on_line_overflow`). Install nightly and run:

```bash
rustup toolchain add nightly
cargo +nightly fmt
```

## Contribution checklist

- [ ] Branch from latest default branch
- [ ] Add or update tests for behavior changes
- [ ] Run `cargo fmt` (nightly), `cargo clippy --workspace --lib --bins`, and the test commands above
- [ ] Do not commit merge conflict markers (`<<<<<<<`); CI rejects them

## License

By contributing, you agree your contributions are under the same license as the project ([BSD-3-Clause](LICENSE)).

## Acknowledgments

Gumol builds on [Lumol](https://github.com/lumol-org/lumol). Thanks to the Lumol authors and contributors.
