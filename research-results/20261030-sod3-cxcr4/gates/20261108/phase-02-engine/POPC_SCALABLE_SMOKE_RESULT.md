# Larger variable-cell capture: engineering preparation

Status: the bounded capture and its verification path are implemented and
tested on synthetic systems. A POPC trajectory has not been run or validated.
The separate POPC and WALP23 membrane benchmarks, the remaining Phase 2 gates
and study production readiness remain open. Reviewer selection is deferred.

The opt-in `--experimental-variable-cell-large-smoke` records source schema 4,
an execution profile version 2, capture version 6 and segment version 3. It
permits at most 40,000 atoms, four steps and 80,000 atom-steps, checked before
normal validation and again when the source is verified. The existing 128-atom
profile and its formats are retained. The new profile has the same experimental
diagnostic pressure targets and uses classical Ewald: these are not an approved
membrane protocol. Limits do not establish an upper bound on memory or runtime.
The cell trace now reads each step's cell from the controlled session without
serializing all phase coordinates and velocities at every frame.

The separate `verified-large-variable-cell-series` export uses schema 3. It
requires caller-provided source and analysis record hashes and rechecks the
source, capture, recorded trajectory and per-frame cell trace. The research
inspector accepts a pinned export and reports its in-plane areas; lipid counts,
if supplied, are caller claims and cannot establish composition or leaflets.
Hashes establish integrity against trusted pins, not authenticated provenance;
concurrent writers and restart remain outside the guarantee.

The release integration fixture contains 130 synthetic atoms in 65 dimers and
two steps. It exercises capture, verification, offline analysis and a changing
cell export, as well as budget rejection and tampering with a source snapshot,
trajectory, cell trace, profile and pins. The inspector is also tested on an
actual export from a separate four-atom synthetic run and rejects altered
exports. Neither fixture is a lipid membrane or a throughput benchmark.

Verification on this workspace: `cargo check -p gumol --bin gumol`,
`cargo test -p gumol-input --lib`, `cargo test -p gumol --tests --release`,
`cargo fmt --check`, and `cargo clippy --workspace --exclude gumol-gpu --lib
--bins` passed (with existing compiler and Clippy warnings). The new inspector
test and the nine existing verified POPC adapter tests passed under Python.
GPU test targets contained no tests on this CPU build and are not GPU evidence.

The locally available raw source `zenodo-popc.gro` declares 32,512 atoms;
two steps would consume 65,024 atom-steps, within the nominal profile budget.
Its SHA-256 is `5ec34d5a49f208af18b20eaeb97276bd5737e3c8bf6ef265f20fde3718b3e702`;
the accompanying `zenodo-popc.top` SHA-256 is
`fe563e68ad5a6759b1279c483ec4be77580bfdca570bac07d2322fa6d2a56959`.
These hashes are an inventory of local bytes, not independent authentication.
Compatible Amber files need to be regenerated and checked; the conversion
dependencies are not installed in the current Python environments. The actual
system's direct-Ewald memory and runtime remain unmeasured, and its scientific
validity must not be inferred from fitting the numerical budget.

Next, prepare and verify compatible POPC Amber inputs, check a suitably small
and physically coherent membrane fixture, and measure resource use before an
actual short capture. The full prespecified membrane benchmark is a later,
separate gate.
