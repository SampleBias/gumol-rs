# Validation status and limitations

This document separates **what is regression-tested** in CI from **exploratory or heuristic** models. It is not a substitute for peer-reviewed dosimetry or materials validation.

## CI jobs (`.github/workflows/ci.yml`)

Every push to `main`/`master` and every pull request runs:

| Job | Command / check | Purpose |
|-----|-----------------|--------|
| `merge-markers` | `git grep '<<<<<<<'` on `*.rs`, `*.toml`, `*.md` | Block unresolved merge conflicts |
| `fmt` | `cargo fmt --check` (nightly toolchain) | Formatting |
| `clippy` | `cargo clippy --workspace --exclude gumol-gpu --lib --bins` | Lint (stable) |
| `test` | See rows below (after fmt + clippy pass) | Core regression suite |
| `gpu-lj-agreement` | `cargo test -p gumol --features gpu --test gpu-lj-agreement --release` | GPU vs CPU LJ forces (skips without CUDA) |

The `test` job runs, in order:

1. `cargo test -p gumol-core --lib --features pme`
2. `cargo test -p gumol-gpu --lib` (only when CUDA tooling is present)
3. `cargo test -p gumol-sim --lib --tests --release`
4. `cargo test -p gumol-input --features pme`
5. `cargo test -p gumol --tests --release --features pme`

Integration tests under `tests/` include NIST Lennard-Jones and SPCE benchmarks, MD/MC suites (helium, water, NaCl, butane, methane, argon, ethane), documentation examples (`tests/docs.rs`), Wolf/Ewald neighbor-list agreement, cascade and radiation smoke tests, neighbor-list consistency, PDB output round-trip, and triclinic Ewald force–energy geometry checks.

**Not in CI today:** Criterion benchmarks (Dev 06).

## Regression-tested (automated)

| Area | What runs | Where |
|------|-----------|--------|
| Core energy & forces | Unit tests (pairs, Ewald/Wolf, neighbor lists, etc.) | `cargo test -p gumol-core --lib` |
| gumol-sim (incl. radiation, output, thermostats) | Full library unit tests | `cargo test -p gumol-sim --lib` |
| Integration physics | NIST Lennard-Jones benchmarks, NVE drift (helium, water), SPCE, MC/MD suites | `cargo test -p gumol --tests --release` |
| Wolf cell-list vs O(N²) | Energy/force agreement on charged lattices | `tests/wolf-neighbor-agreement.rs` |
| Ewald cell-list vs O(N²) | Real-space energy/force agreement on charged lattices | `tests/ewald-neighbor-agreement.rs` |
| Ewald triclinic geometry | Real-space forces match energy finite differences (minimum-image distances) | `tests/ewald-triclinic-force-energy.rs` |
| LJ neighbor-list forces | NL path matches O(N²) fallback; skin displacement rebuild; auto-enable at N ≥ 500 | `tests/neighbor-consistency.rs` |
| Cascade end-to-end | TOML `[cascade]` + `Cascade` propagator completes; damage tally smoke | `tests/cascade-smoke.rs` |
| Radiation TOML phase | Preset environments, deterministic track sampling, `[radiation]` parse | `tests/radiation-smoke.rs` |
| Reference-checked dose | Pinned proton-in-water stopping powers, hand-integrated bin, lock mismatch | `gumol dose compare` and `tests/agent-cli.rs` |
| Direct ionization | Deterministic one-atom hit, solvent exclusion, atomic-number weighting, charge stacking, view B-factors | `gumol ionize` and `gumol-sim` ionization tests |
| PDB trajectory output | Write MD frames; count ATOM/HETATM records; short argon trajectory + energy (SIGFPE scope) | `tests/pdb-output.rs` |
| GPU vs CPU (optional) | Homogeneous LJ pair forces vs CPU reference; **skips** without CUDA or if kernel init fails | `cargo test -p gumol --features gpu --test gpu-lj-agreement --release` |

Tolerances for the GPU agreement test are documented in [`tests/gpu-lj-agreement.rs`](../tests/gpu-lj-agreement.rs) (absolute and relative thresholds on force components).

Water NVE + Ewald energy drift is bounded at 3% relative (`tests/md-water.rs`); measured drift ≈ 2.4% on the 27-molecule f-SPC box (flexible bonds/angles, modest k-space convergence).

### Convergence and sampling gates

`tests/numerical-validation.rs` supplements the older endpoint tests and
independent NIST LJ/SPCE reference fixtures:

- Flexible water at 0.1, 0.05, and 0.025 fs runs over the same 10 fs interval.
  The maximum absolute energy error over the entire trajectory, normalized by
  initial kinetic energy, must fall by more than 2.5× on each timestep halving;
  the finest timestep must stay below 0.1%. This is a short convergence check,
  not a long-term stability qualification of the default water input.
- PME forces on off-lattice charges in a tilted cell must converge toward
  converged Ewald as grid spacing decreases from 2 to 1 to 0.5 Å, with final
  relative L2 error below 0.1%. Independent central energy differences check
  all force components and all nine virial components.
- CSVR kinetic-energy means and variances are compared with the canonical
  distribution across three seeds and 2, 3, and 10 particles, using 50,000
  samples after equilibration. These simulation integration tests now run in CI.

Core regressions compare sparse Monte Carlo trial energies with full evaluation
across acceptance, rejection, long jumps, cell changes, and periodic/infinite
boxes. Neighbor pairs in skewed and thin periodic boxes are checked against
exhaustive search. PME cache tests mutate coordinates, charges, and cell without
changing the step number, including calls through cloned solvers.

Cascade tests enforce bounded execution, output lifecycle/cadence, and elapsed
physical time. CLI tests protect the single-object JSON contract and verify
that invalid validation inputs leave existing output and log files intact.
Adaptive integration bounds the combined velocity and acceleration displacement
and fails explicitly if the required timestep is below `dt_min`.

### Radiation sampling scope

Photon paths sample an untruncated exponential free path and allow transmission
out of the box. Attenuation converts cm²/g × g/cm³ to inverse Å; the library
`TrackGenerator::set_photon_mass_attenuation` accepts an explicit coefficient.
The default `0.05 / sqrt(E / MeV)` cm²/g remains a heuristic water approximation,
not a tabulated material model. A 10,000-seed regression checks transmission
against the analytic exponential law. Charged-track steps stop at the boundary
or available incident energy, whichever comes first, including coarse steps
and straggling. These checks establish sampling and energy-budget consistency;
they do not calibrate the transport model or its energy-transfer approximation.

## Exploratory / not a dosimetry product

- **Space radiation presets** (GCR, SPE, trapped belt, Mars surface) and **`estimated_dose_rate_gy_per_day`** are simplified schematics for simulation workflows, not mission dosimetry. A separate calculator, `gumol dose compute`, can report `assurance: "reference-checked"` when it uses the pinned NIST PSTAR water table whose sha256 matches `data/advanced/dose/tables.lock.toml`. That label means the table hash and the shipped comparison fixture agree. It does not mean an outside authority has approved the binary. Preset dose rates stay on this exploratory list. `--estimator exploratory` calls the legacy function and is labeled `exploratory`.
- **Water radiolysis, radical pools, and scavenging kinetics** are useful for mechanism exploration; calibrate against experiment for quantitative yields.
- **Direct ionization (`gumol ionize`)** counts events with λ = deposited energy / W (default W = 30 eV) and weights candidate atoms by atomic number. It is bookkeeping on a classical structure, not a cross-section or quantum ionization model. Indirect yields are the existing G-value function and stay in their own column.
- **Collision cascades and damage metrics** depend on force fields and thresholds; compare to literature or MD codes for your material and energy range.

Wigner–Seitz damage distances are minimum-image distances to the nearest
reference site, not distances to each atom's original position. A same-species
site occupant at or beyond the configured threshold is reported as `Displaced`
and counted in `DamageReport::displaced`; previously it was labeled
`Undisplaced` but omitted from the undisplaced count. Adding this enum variant
and report field may require updates to downstream Rust consumers. Vacancy,
interstitial, replacement, and Frenkel-pair calculations are unchanged.

## Input-file integration tests

| Area | What runs | Where |
|------|-----------|--------|
| TOML simulation & interactions fixtures | Good/bad fixture suites, radiation block, cascade schema, negative paths | `cargo test -p gumol-input` |

Fixtures live under `gumol-input/tests/simulation/` and `gumol-input/tests/interactions/`. Expected errors in `bad/` files use a `#^ message` line. End-to-end cascade CLI example: repo-root `cascade.toml`.

## Known limitations (outside CI)

- Long-running examples with heavy trajectory output (e.g. `examples/argon.rs` with thousands of steps) may hit numerical edge cases not covered by the short argon output regression in `tests/pdb-output.rs`.
- `gumol-core/tests/force-neighbor-agreement.rs` duplicates F1 coverage at the crate level; CI integration coverage is in `tests/neighbor-consistency.rs`.
