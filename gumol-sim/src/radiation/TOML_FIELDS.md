# Cascade TOML fields

The `[cascade]` section is parsed by `gumol-input`; the simulation API lives
in `gumol-sim/src/radiation/cascade.rs`.

All fields map to public fields on [`CascadeConfig`](cascade.rs) unless noted.
Use the flat PKA keys shown below.

## Required

| TOML key | Rust field / type | Description |
|----------|-------------------|-------------|
| `pka_energy` | `PKAInjection::new(..., energy_ev, ...)` | PKA kinetic energy in eV |
| `pka_atom_index` | `PKAInjection::new(atom_index, ...)` | Index of knocked atom (default: 0) |
| `pka_direction` | `PKAInjection::new(..., direction)` | `[x, y, z]` direction vector (normalized internally) |

Alternatively, use `pka_hkl = [h, k, l]` for direction components. The library
offers the same convention through `PKAInjection::along_direction`.

## Integration limits

| TOML key | Rust field | Default | Units |
|----------|------------|---------|-------|
| `max_cascade_steps` | `max_cascade_steps` | `100_000` | steps |
| `equilibration_steps` | `equilibration_steps` | `0` | steps |
| `relaxation_steps` | `relaxation_steps` | `10_000` | steps |
| `output_frequency` | `output_frequency` | `100` | steps (stride for trajectory/output writes) |

## Timestep control

The adaptive bound includes velocity and acceleration, including particles at
rest. If the bound requires less than `dt_min`, the run fails with a diagnostic;
lower `dt_min` explicitly for that workload. All bounds must be finite and
positive, with `dt_min` no greater than either maximum.

| TOML key | Rust field | Default | Units |
|----------|------------|---------|-------|
| `dt_max_ballistic` | `dt_max_ballistic` | `1.0` | fs |
| `dt_min` | `dt_min` | `0.001` | fs |
| `dt_max_relaxation` | `dt_max_relaxation` | `2.0` | fs |
| `max_displacement` | `max_displacement` | `0.03` | Å |

## Electronic stopping

| TOML key | Rust field | Default | Units |
|----------|------------|---------|-------|
| `electronic_stopping_beta` | `electronic_stopping_beta` | `1e-4` | amu/fs |
| `electronic_stopping_threshold` | `electronic_stopping_threshold` | `1.0` | internal KE units |

## Phase transition thresholds

| TOML key | Rust field | Default | Units |
|----------|------------|---------|-------|
| `ballistic_ke_threshold_ev` | `ballistic_ke_threshold_ev` | `10.0` | eV (max per-atom KE to leave ballistic phase) |
| `thermal_spike_temperature_k` | `thermal_spike_temperature_k` | `600.0` | K (system T to leave thermal spike) |

## Damage analysis

| TOML key | Rust field | Default | Units |
|----------|------------|---------|-------|
| `damage_threshold` | `damage_threshold` | `0.75` | Å (Wigner-Seitz displacement cutoff) |

## Example TOML (illustrative)

```toml
[[simulations]]
nsteps = 0                  # legacy full-phase budget; --steps overrides it
[simulations.propagator]
type = "Cascade"

[cascade]
pka_atom_index = 0
pka_energy = 5000.0          # eV
pka_direction = [1.0, 0.0, 0.0]
max_cascade_steps = 50000
equilibration_steps = 1000
relaxation_steps = 5000
output_frequency = 100       # write outputs every 100 steps
dt_max_ballistic = 1.0
dt_min = 0.001
dt_max_relaxation = 2.0
max_displacement = 0.03
electronic_stopping_beta = 1.0e-4
electronic_stopping_threshold = 1.0
ballistic_ke_threshold_ev = 10.0
thermal_spike_temperature_k = 600.0
damage_threshold = 0.5          # Å — atoms displaced less count as undisplaced
```

## Library construction

```rust
use gumol_sim::radiation::{CascadeConfig, CascadeSimulation, PKAInjection};
use gumol_core::Vector3D;

let pka = PKAInjection::new(
    pka_atom_index,
    pka_energy,
    Vector3D::new(dx, dy, dz),
);
let mut config = CascadeConfig::new(pka);
config.max_cascade_steps = max_cascade_steps;
config.output_frequency = output_frequency;
// ... set remaining fields from TOML ...
let mut cascade = CascadeSimulation::new(config);
let report = cascade.run(&mut system);
```

## Notes

- `PKAInjection::new` panics on zero/negative energy or zero direction.
- `output_frequency = 1` writes every step; `0` disables periodic writes for
  outputs without an explicit frequency. Each output can override this default
  with its own positive `frequency`, honored in all phases.
- TOML `nsteps = 0` resolves to the total phase budgets for compatibility.
  A positive `nsteps` or `--steps N` bounds actual integration; `--steps 0`
  performs no PKA injection or integration. Setup/finish hooks still run.
- A partial report is available when a step budget ends before all phases;
  reports include actual steps, physical time in fs, and phase completion.
- Phase thresholds are heuristic — tune per material (see cascade module rustdoc).
- Damage analysis runs automatically at the end of `CascadeSimulation::run`.
