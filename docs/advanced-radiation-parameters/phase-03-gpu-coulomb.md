# Phase 3 — GPU Coulomb

**Status:** implemented. Wolf and Ewald/PME real space run on the GPU. Reciprocal Ewald and the PME mesh stay on the CPU. cuFFT reciprocal PME is not part of this phase.

**Depends on:** the existing GPU pair-force path (`gpu` feature) and the CPU
Wolf, Ewald, and PME solvers. It does not depend on phases 1 or 2. It is
sequenced after them so the CLI dispatcher from phase 1 is already in place.
The files it touches (`gumol-gpu`, the simulation JSON schema) do not overlap
phase 2, so it can proceed in parallel with CMAP once that dispatcher exists.

**Unblocks:** charged proteins and radiolysis boxes whose electrostatics
currently stay on the host after every GPU pair-force call.

## Outcome

For a compatible system, Wolf electrostatics run on the GPU. Ewald and PME
real-space sums run on the GPU, and their reciprocal sums stay on the CPU.
The simulation JSON tells an agent whether Coulomb actually ran on the
device. `--require-gpu` keeps its current meaning (pair forces). A new flag
covers Coulomb.

```bash
gumol --gpu --output-format json charged.toml
gumol --require-gpu-coulomb --output-format json charged.toml
```

CPU-only builds and runs without `--gpu` keep today's solvers, including
their neighbor-list thresholds.

## What the GPU does today

`gumol-gpu` evaluates homogeneous Lennard-Jones and a generalized multi-species
pair kernel (LJ, ZBL, spline). `GpuForceProvider` then adds bonds, angles,
dihedrals, Coulomb, global potentials, exclusions, and force capping on the
CPU. `check_gpu_compatibility` does not reject a system merely because it has
charges. `PersistentState` in `gumol-gpu/src/lib.rs` uploads positions, types,
pair parameters, and the neighbor list. It does not upload charges.

`--require-gpu` fails (exit 4) when no GPU pair-force call ran. It does not
require electrostatics on the device. Simulation JSON is `schema_version` 2
with `gpu_force_calls`, `gpu_fallback_calls`, and `gpu_errors`.

Triclinic cells already fall back from the GPU pair path. This phase uses
that same fallback for Coulomb: a triclinic cell runs the existing CPU
solver, and `gpu_coulomb_calls` stays 0.

## Milestones

| Milestone | Required to close the phase | Behavior |
|-----------|-----------------------------|----------|
| M1 Wolf | yes | Cutoff Wolf energy, forces, and atomic virial on the GPU, orthorhombic and infinite cells |
| M2 Ewald and PME real space | yes | Real-space `erfc` sum on the GPU. Reciprocal Ewald sum and PME mesh stay on the CPU path that exists in `gumol-core` |
| M3 Reciprocal PME on the device | no | cuFFT mesh. Recorded so it is not implied by M1 or M2 |

M2 is compiled only when both `gpu` and `pme` are enabled for the PME half.
Ewald real space is available with `gpu` alone, because classical Ewald is
already in the default `gumol-core` build. Wolf is available with `gpu` alone.

## Numerical target

The device result must match the CPU solver already used for that system,
including the shift, the damping parameter, the cutoff, and the minimum-image
convention that solver uses. This phase does not retune α, `kmax`, grid
spacing, or the Wolf cutoff.

Exclusions and 1–4 scaling stay exact. The first implementation may compute
the full pair Coulomb sum on the device and subtract the excluded pairs on
the host, which is the same pattern the pair kernel uses for bonded
exclusions. The host correction has to match the CPU solver's exclusion
rules. A test with a four-atom charged fragment (a bond and a 1–4 pair)
locks that correction. An in-kernel exclusion list may replace the host
correction later in this phase if the agreement tests still pass. Silent
dropping of exclusions is a failed phase.

Force capping remains a host step after Coulomb is merged, as it is for pair
forces today.

## Module layout

```
gumol-gpu/src/kernels.rs        # Wolf kernel; real-space Ewald/PME kernel
gumol-gpu/src/lib.rs            # charge buffer on PersistentState, counters
gumol-gpu/src/dispatcher.rs     # coulomb kind: none, wolf, ewald, pme
gumol-core                      # no change to the CPU formulas
src/main.rs                     # --require-gpu-coulomb, schema 3 fields
docs/AGENT_CLI.md
gumol-gpu/README.md             # replace the "Coulomb is excluded" statement
tests/gpu-coulomb-agreement.rs
```

New counters on the provider:

| Counter | Meaning |
|---------|---------|
| `gpu_coulomb_calls` | Device Coulomb evaluations that completed |
| `gpu_coulomb_fallback_calls` | Coulomb left on the CPU because the cell, the solver, or the device path was unavailable |
| `gpu_coulomb_errors` | CUDA errors during a Coulomb call |

`gpu_force_calls` remains the pair-force counter. Do not overload it.

## Solver selection

| CPU solver on the system | `--gpu` and an orthorhombic or infinite cell | Otherwise |
|--------------------------|-----------------------------------------------|-----------|
| None | No Coulomb upload | Same |
| Wolf | M1 kernel | CPU Wolf, increment `gpu_coulomb_fallback_calls` |
| Ewald | M2 real-space kernel, CPU reciprocal | CPU Ewald |
| PME (`pme` feature) | M2 real-space kernel, CPU mesh | CPU PME |

An unknown or user-defined `CoulombicPotential` stays on the CPU and
increments the fallback counter. The pair-force GPU path is unchanged.

## CLI and schema

`--gpu` and `--require-gpu` keep their AGENT_CLI definitions. Add:

| Flag | Behavior |
|------|----------|
| `--require-gpu-coulomb` | Implies `--gpu`. Rejects `--validate`. Exit 4 unless `gpu_coulomb_calls > 0`. Exit 4 when the binary was built without `gpu`. |

If the simulation result is still schema 2, this phase bumps it to
`schema_version` 3. If phase 4 already performed that bump, add the Coulomb
fields under schema 3. The new fields are the three Coulomb counters plus:

```json
"gpu_coulomb_active": true
```

`gpu_coulomb_active` is `gpu_coulomb_calls > 0`. Existing fields stay.
Agents must accept schema 3 before reading the new fields. Schema 2
consumers keep working only against binaries that have not taken this phase.
`docs/AGENT_CLI.md` records that migration the same way it recorded the
schema 1 to schema 2 change for `gpu_active`.

`--validate` still does not run forces and does not need a device. It does
not report Coulomb counters. Those fields appear on `operation: "run"`.

Exit 4 messages name the missing piece: device init, zero Coulomb calls, or
a CUDA error. The JSON `phase` is `execution`.

## Agreement tests

Follow `tests/gpu-lj-agreement.rs`: compare CPU and GPU force components and
energy on the same system, with absolute and relative tolerances stated at
the top of the test file.

| System | Checks |
|--------|--------|
| NaCl-sized Wolf box already used by the Wolf tests | Energy and forces versus CPU Wolf |
| The same box with a triclinic cell | `gpu_coulomb_calls == 0`, forces match CPU, run still succeeds under `--gpu` |
| Four-atom fragment with a bond exclusion and a scaled 1–4 | Forces match CPU Wolf, including the excluded pairs |
| Small charged box with Ewald | Real-space-plus-reciprocal total matches CPU Ewald |
| PME, only when `pme` and CUDA are both available | Total matches CPU PME. Skip cleanly when CUDA is absent. `GUMOL_REQUIRE_GPU=1` turns the skip into a failure, consistent with `gumol-gpu/README.md` |

A skipped GPU test is not a pass of the device path. Say so in the test
output and in the phase handover.

## Viz handoff

This phase writes no new structure format. Faster charged runs produce the
same PDB or XYZ trajectories phase 1 and `PDBOutput` already define.
gumol-viz plays those files. No viz change is required.

## Acceptance

- M1 and M2 behave as the solver table says, with agreement tests in CI for
  the CPU side of the comparison always, and for the GPU side when CUDA is
  present.
- `--require-gpu` still succeeds when pair forces ran on the device and
  Coulomb ran on the host (a pre-M1 configuration, or a triclinic cell).
- `--require-gpu-coulomb` fails that same configuration.
- `schema_version` 3 is documented and covered by `tests/agent-cli.rs`.
- `gumol-gpu/README.md` describes the Coulomb split accurately.
- The CPU build (`cargo test -p gumol-core --lib` without `gpu`) does not
  link CUDA.
- Wolf, Ewald, and PME numerical defaults are unchanged on the CPU path.

## Held for the follow-on

M3 cuFFT reciprocal PME, in-kernel force capping, and a CMAP or bonded kernel.
Mixed precision (`prefer_fp32`) stays reserved, as it is today.
