# Constraint-distance guard: development result

**Status: targeted checks passed, 07 Nov 2026.** Following the
[protocol](CONSTRAINT_MONITOR_PROTOCOL.md), constrained position projection
now checks every active SHAKE bond and all three distances in each constrained
three-site water against the approved `1e-4` maximum relative error. Invalid
targets and non-finite distances also fail. The supported constrained
integrators call this after projection during setup and every integration step;
their remaining step operations update velocities rather than positions.

The source hash below identifies the earlier working-tree version at that
test point. The same file was subsequently extended with the opt-in impulse
diagnostic; its newer source and repeated tests are recorded separately in
the [impulse validation](constraint-impulse-validation.json).

Focused tests check accepted and rejected bond errors, periodic images,
non-finite coordinates and invalid targets, and all three water distances
against independently evaluated geometry. Existing tests exercise constrained
integration and both barostats. `cargo test -p gumol-sim --lib md::constraints`
passed nine tests with one ignored. The PME-enabled core, input and simulation
library suites passed 280, 51 and 236 tests respectively, with one simulation
test ignored. The CPU release integration suite passed 151 tests, and CPU
workspace clippy and formatting passed with existing warnings. These checks
do not count ignored tests as passes.

The guard stops a failed projection through the integrator's existing panic
mechanism. The controlled diagnostic session catches a panic and invalidates
the session. The maximum error is checked in memory and is not yet published as
a durable per-step history. This does not implement constraint virial, fix
pressure timing, validate constrained pressure coupling or establish a complete
production recovery contract. The [time-level audit](../../../../../docs/study-readiness/phase-02-pressure-time-level-audit.md)
records the next pressure work.

Commands:

```text
cargo test -p gumol-sim --lib md::constraints
cargo test -p gumol-core -p gumol-input -p gumol-sim --lib --features pme
cargo test -p gumol --tests --release
cargo clippy --workspace --exclude gumol-gpu --lib --bins
cargo fmt --check
```

The working tree was based on `02b3fbf781d0b69cabb5511d414ca40aba007e57` with
uncommitted changes, using Rust and Cargo 1.99.1. After the test run, a Rustdoc
sentence was added and the focused constraint tests were repeated. SHA-256:

```text
gumol-sim/src/md/constraints.rs  a8da7a068c392febc785a0f709579e83109f0ae744ab8240e84feab6ecece892
protocol                          51a772d89fde8bb5735c87807ed3b9ddda3666b67af518726f36b8afca1f55b7
```
