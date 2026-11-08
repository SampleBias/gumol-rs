# Ewald exception repair: development result

**Status: targeted synthetic checks passed, 07 Nov 2026.** The
[predeclared protocol](EWALD_EXCEPTION_REPAIR_PROTOCOL.md) and the original
[failure](AMBER_EWALD_OUTSIDE_FAILURE.md) are retained. The exception
correction is now evaluated beyond the ordinary real-space cutoff. The
neighbor-list implementation separately visits exception candidates outside
the cutoff, including those in the neighbor-list skin, without counting them
twice. GPU evaluation applies the same correction on the host after its
scale-1 device kernel. The general `IntraMolecular` restriction falls back to
an all-pairs real-space evaluation; other restrictions also require rebuilding
an exception candidate set. Production-scale cost is not established.

The CPU checks cover excluded and fractional-scale pairs at two independently
fixed geometries; analytic energies and forces, finite-difference gradients
and strain, direct versus neighbor lists, atomic and molecular virials,
molecule-move energy differences, crossing the cutoff, topology and scale
variations, rings, and a 2,000-charged-particle case that exercises automatic
neighbor-list selection. Full Ewald and PME checks compare the exception's
energy, force and virial contributions. On the original diagnostic geometry,
removing the exclusion now changes energy by `14.078049966459396 kJ/mol` and
the first atom's force by `[-11.543349530484477, -2.8105546682918714,
-0.4015078097559801] kJ/mol/nm`; see the [recorded diagnostic](amber-ewald-outside-post-repair.json).
This is a pair-difference check; GROMACS still rejects that geometry, so it is
not a complete independent cross-engine reference.

The first focused unit-test run had one failure because the test particles had
zero default mass, producing an undefined molecular center of mass. Assigning
12 Da to both test particles corrected that fixture; the other focused tests
passed in the initial run. After the correction all focused tests passed.

The earlier independent GROMACS fixtures were rerun with the changed source:
[bonded](bonded-force-post-repair.json), [Amber LJ](amber-lj-post-repair.json),
[two-particle Ewald](amber-ewald-post-repair.json), and
[Ewald exclusions and scaling](amber-ewald-pairs-post-repair.json) all passed
their existing limits and negative controls. The results contain source,
binary, input and reference hashes. They are in-cutoff regression checks, not
an independent reference for the out-of-cutoff geometry.

On an NVIDIA GeForce GTX 1650, 4 GiB, compute capability 7.5, driver
615.78.08, the two new device-required Ewald and PME tests passed. The entire
GPU Coulomb suite passed nine tests; one was an intentional triclinic CPU
fallback, so it is not evidence of GPU execution. The other cases include the
two device-required stretched-chain comparisons. The GPU host-correction unit
test passed without requiring a device. `nvcc --version` reported CUDA 13.4.92;
this does not by itself identify every runtime library.

Validation commands:

```text
cargo test -p gumol-core -p gumol-input -p gumol-sim --lib --features pme
cargo test -p gumol-gpu --lib host_ewald_exception_is_corrected_beyond_device_cutoff
GUMOL_REQUIRE_GPU=1 cargo test -p gumol --features gpu,pme --test gpu-coulomb-agreement --release -- --nocapture
cargo clippy --workspace --exclude gumol-gpu --lib --bins
cargo clippy -p gumol-gpu --lib
cargo test -p gumol --tests --release
cargo fmt --check
```

The library suites passed 280 core, 51 input and 234 simulation tests; one
simulation test was ignored. Release integration tests and CPU and GPU crate
clippy checks passed.
Existing compiler and rustfmt-configuration warnings remain. The working tree
was based on `02b3fbf781d0b69cabb5511d414ca40aba007e57` with uncommitted
changes; Rust and Cargo reported 1.99.1. SHA-256 values at the test point:

```text
gumol-core/src/energy/global/ewald.rs  50569530499c6c54a24fd347dae1a6bb1f0761037130bb346c319ca63b0a4285
gumol-gpu/src/coulomb.rs             748ffca36d84d266d9fdf003f5602c510bfd602cd720d987d07f2063d9959763
tests/gpu-coulomb-agreement.rs        887a279fdb8d1b3c4346eec6495c95486843122d55c6fd203d323de7772e8f9f
protocol                              40075c7f366a29e91d073b4a020aee5ed3f247649c9fbdfad6e5ef8f17f525f9
GPU test executable                   78e463866aa056bd1bef890f7c499d0ce2e2117af72baf5e5fc5d11e878111e5
```

These results do not validate study-sized force fields, the full PME mesh,
constrained pressure, membrane physics, restart or the completed application.
Reviewer selection remains deferred; independent application validation
remains a later gate.
