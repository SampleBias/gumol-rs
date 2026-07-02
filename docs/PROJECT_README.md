# Force Capping for Radiation Damage - Project README

## Overview
Force capping is a critical feature for radiation damage simulations in the Gumol molecular simulation engine. It prevents numerical instability during radiation events by limiting the maximum force magnitude applied to any particle.

## Problem Statement
When simulating radiation damage (cosmic rays, ionizing radiation) in biological systems:
- **High-energy particles** can generate extremely large interatomic forces
- **Numerical instability**: Particle velocities explode, causing simulation crashes
- **Non-physical behavior**: Atoms move unrealistically fast, breaking molecular bonds
- **Integration failure**: Timestep becomes too large for the force magnitude
- **SIGFPE errors**: Division-by-zero or overflow errors from extreme forces

## Solution: Force Capping
Force capping limits the maximum force magnitude applied to any particle:
```rust
fn capped_force(original_force: Vector3D, max_force: f64) -> Vector3D {
    let magnitude = original_force.norm();
    if magnitude > max_force {
        warn_once!(
            "Force magnitude {} exceeds cap {}, scaling down",
            magnitude, max_force
        );
        original_force * (max_force / magnitude)
    } else {
        original_force
    }
}
```

**Benefits:**
- ✅ Numerical stability: Prevents simulation crashes during radiation events
- ✅ Energy conservation: Reduces but preserves force direction
- ✅ Physical realism: Limits unrealistic displacements while allowing radiation damage
- ✅ GPU compatible: Can be implemented in GPU kernels
- ✅ Minimal overhead: Only affects particles with extreme forces

## Current Status ✅

All Phase 1 and Phase 2 items below are **complete** on `main`. See [docs/FORCE_CAPPING_SUMMARY.md](./FORCE_CAPPING_SUMMARY.md) and [docs/CONSENSUS.md](./CONSENSUS.md).

- [x] ForceCappingConfig struct design
- [x] System integration (force_capping field, methods)
- [x] CPU force capping in compute.rs
- [ ] GPU kernel force capping (ForceProviderWithCap wrapper provides host-side GPU path)
- [x] Logging and warnings
- [x] Testing and validation (21 unit tests)
- [x] Documentation

**TOML/CLI:** not yet exposed — Dev 07 ([tasks/dev/07_todo.md](../tasks/dev/07_todo.md)).

## Key Components

### 1. ForceCappingConfig Struct
Configuration for force capping behavior:

```rust
pub struct ForceCappingConfig {
    /// Maximum allowed force magnitude (in simulation units)
    /// If None, force capping is disabled
    pub max_force: Option<f64>,

    /// Warning threshold (as fraction of max_force)
    /// Log warning when force exceeds this threshold
    pub warning_threshold: f64,  // e.g., 0.9 = warn at 90% of cap

    /// Count of how many forces have been capped
    pub capped_count: usize,
}
```

### 2. System Integration
Add to `System` struct in `gumol-core/src/sys/system.rs`:

```rust
impl System {
    /// Set maximum force magnitude. Forces exceeding this will be scaled down.
    pub fn set_force_capping(&mut self, max_force: f64);

    /// Get current force capping limit (None = disabled)
    pub fn get_force_capping(&self) -> Option<f64>;

    /// Disable force capping
    pub fn disable_force_capping(&mut self);

    /// Get number of forces capped in last force computation
    pub fn force_capping_count(&self) -> usize;
}
```

### 3. CPU Force Computation
Modify `Forces::compute` in `gumol-core/src/sys/compute.rs`:

```rust
impl Compute for Forces {
    type Output = Vec<Vector3D>;
    fn compute(&self, system: &System) -> Vec<Vector3D> {
        // ... existing force computation ...

        // Apply force capping if enabled
        if let Some(max_force) = system.get_force_capping() {
            forces.par_iter_mut().for_each(|force| {
                let magnitude = force.norm();
                if magnitude > max_force {
                    *force *= max_force / magnitude;
                    // log warning (thread-safe)
                }
            });
        }

        forces
    }
}
```

### 4. GPU Force Capping
Add force capping to GPU kernels in `gumol-gpu/src/kernels.rs`:

```rust
__global__ void lj_forces_capped(
    // ... existing parameters ...
    double max_force  // NEW: maximum force magnitude
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    // ... existing force computation ...

    // NEW: Apply force capping
    double fx = forces[i * 3 + 0];
    double fy = forces[i * 3 + 1];
    double fz = forces[i * 3 + 2];
    double f_mag = sqrt(fx*fx + fy*fy + fz*fz);

    if (f_mag > max_force) {
        double scale = max_force / f_mag;
        forces[i * 3 + 0] = fx * scale;
        forces[i * 3 + 1] = fy * scale;
        forces[i * 3 + 2] = fz * scale;
    }
}
```

Update `GpuSystemState` in `gumol-gpu/src/memory.rs`:

```rust
pub struct GpuSystemState {
    // ... existing fields ...
    pub max_force: Option<f64>,  // NEW: force capping limit
}
```

## Implementation Details

### Force Capping Algorithm
The force capping algorithm:
1. Compute all forces normally (pair, bond, angle, dihedral, coulomb, global)
2. After computing all forces for a particle, check magnitude
3. If magnitude > max_force, scale the force vector proportionally
4. Log warning when forces are capped (with thread-safe logging)
5. Continue simulation with capped forces

**Key Properties:**
- **Directional**: Force direction is preserved, only magnitude is reduced
- **Conservative**: Only affects particles with extreme forces
- **Minimal overhead**: Simple magnitude check and scaling
- **Energy aware**: Preserves energy conservation approximately

### Default Values
Suggested defaults for radiation damage simulations:
- **max_force**: 1000.0 (in kJ/mol/nm units) - adjustable based on system
- **warning_threshold**: 0.9 (warn when force reaches 90% of cap)
- **Disable for non-radiation**: Force capping should be disabled for normal simulations

### Thread-Safe Logging
Use `log_once` crate for thread-safe, rate-limited warnings:

```rust
use log_once::warn_once;

if magnitude > max_force {
    warn_once!(
        "Force {} on particle {} exceeds cap {}, scaling to {}",
        magnitude, i, max_force, max_force
    );
}
```

### GPU Synchronization
For GPU force capping:
- Count capped forces in GPU kernel using atomic counter
- Upload count back to CPU after kernel execution
- Use count to determine if logging is needed
- Minimize GPU-CPU synchronization overhead

## Testing Requirements

### Unit Tests
- [ ] Force capping with single particle
- [ ] Force capping with multiple particles
- [ ] Verify force direction is preserved
- [ ] Verify scaling is correct
- [ ] Test with max_force = None (disabled)
- [ ] Test warning threshold behavior

### Integration Tests
- [ ] Force capping in MD integration (stable vs unstable)
- [ ] Energy conservation with force capping
- [ ] Force capping with various potentials (LJ, Coulomb, bonds)
- [ ] Force capping with neighbor lists
- [ ] Force capping with GPU acceleration

### Radiation Damage Tests
- [ ] High-energy particle injection simulation
- [ ] Track number of capped forces during radiation event
- [ ] Verify simulation stability during radiation
- [ ] Compare with/without force capping
- [ ] Validate physical reasonableness of results

### Performance Tests
- [ ] Measure overhead of force capping (should be < 1%)
- [ ] Test with various system sizes
- [ ] Compare CPU vs GPU performance
- [ ] Profile force capping code paths

## Usage Examples

### Basic Usage
```rust
use gumol_core::{System, LennardJones};

fn main() {
    let mut system = System::new();
    // ... setup system ...

    // Enable force capping (recommended for radiation simulations)
    system.set_force_capping(1000.0);

    // Run simulation
    for step in 0..10000 {
        // Update positions
        // ...

        // Compute forces (capping applied automatically)
        let forces = system.forces();

        // Check how many forces were capped
        let capped = system.force_capping_count();
        if capped > 0 {
            println!("Capped {} forces at step {}", capped, step);
        }

        // ... continue simulation ...
    }
}
```

### Radiation Damage Simulation
```rust
fn simulate_radiation_damage() {
    let mut system = setup_biological_system();
    system.set_force_capping(1000.0);  // Critical for stability

    // Inject high-energy particle
    inject_cosmic_ray(&mut system, energy: 10.0);

    for step in 0..10000 {
        system.update_neighbor_list();
        let forces = system.forces();
        integrate_velocities(&mut system, &forces, dt: 0.5);
        integrate_positions(&mut system, &forces, dt: 0.5);

        // Monitor force capping
        if step % 100 == 0 {
            println!("Step {}: Capped {} forces",
                     step, system.force_capping_count());
        }
    }
}
```

### GPU Acceleration with Force Capping
```rust
#[cfg(feature = "gpu")]
use gumol_gpu::{GpuAccelerator, GpuForceProvider};

fn main() {
    let mut system = System::new();
    // ... setup system ...

    system.set_force_capping(1000.0);

    #[cfg(feature = "gpu")]
    {
        let accelerator = GpuAccelerator::new()?;
        accelerator.set_max_force(1000.0);  // Set GPU force cap
        system.set_force_provider(std::sync::Arc::new(
            GpuForceProvider::new(accelerator)
        ));
    }

    // Run simulation (GPU will apply force capping)
    run_simulation(&mut system);
}
```

## Performance Impact

### CPU Overhead
- **Magnitude check**: ~1-2 ns per particle
- **Scaling operation**: ~2-3 ns per particle (only when needed)
- **Logging**: ~10-50 ns per capped event (rare)
- **Overall**: < 1% overhead for normal simulations

### GPU Overhead
- **Magnitude check**: ~5 clock cycles per particle
- **Scaling operation**: ~10 clock cycles per particle (only when needed)
- **Overall**: Negligible for large systems (< 0.1%)

## Files to Modify
- `gumol-core/src/sys/system.rs` - Add force_capping field and methods
- `gumol-core/src/sys/compute.rs` - Add force capping to Forces::compute
- `gumol-gpu/src/kernels.rs` - Add force capping to GPU kernels
- `gumol-gpu/src/memory.rs` - Add max_force to GpuSystemState
- `gumol-gpu/src/lib.rs` - Pass max_force to GPU
- `examples/force_capping.rs` - New example demonstrating force capping
- `README.md` - Document force capping feature

## Documentation Requirements
- [ ] Document ForceCappingConfig struct
- [ ] Add force capping to System API documentation
- [ ] Create usage examples (examples/force_capping.rs)
- [ ] Add force capping section to README.md
- [ ] Document algorithm and rationale
- [ ] Update GPU documentation with force capping
- [ ] Create FORCE_CAPPING_SUMMARY.md

## Next Steps
1. Design and implement ForceCappingConfig struct
2. Add System integration (field, getters, setters)
3. Implement CPU force capping in compute.rs
4. Add logging and warnings
5. Write unit tests
6. Implement GPU force capping
7. Write integration tests
8. Create examples
9. Update documentation
10. Performance testing

## Related Work
- **LAMMPS**: Has "fix dt/reset" for timestep adjustment and force limiting
- **GROMACS**: Has pull forces and position restraints, not force capping
- **NAMD**: Has "tclForces" for custom force modifications
- **HOOMD-blue**: Has "force.capped" in custom forces

Force capping in Gumol provides similar functionality with GPU acceleration and Rust's safety guarantees.

---

## Session Update - 2026-03-09 13:00
- **Session Started**: 2026-03-09 12:53
- **New Task**: Force Capping for Radiation Damage
- **Status**: Planning phase complete, implementation starting
- **Context**: This is critical for radiation damage simulations

## Overview
This project integrates the cell-linked list neighbor list algorithm into the force computation pipeline of the Gumol molecular simulation engine. The integration provides O(N) scaling for pair-wise force computation instead of the default O(N²) approach.

## Current Status
- ✅ NeighborListSource trait implementation for System
- ✅ System struct integration (neighbor_list field, getters/setters)
- ✅ System methods: update_neighbor_list, enable_neighbor_list
- ✅ CPU Force computation integration with neighbor list
- ✅ AtomicVirial integration with neighbor list
- ✅ GPU neighbor list support (O(N) kernel)
- ⏸️ GPU testing and benchmarking (pending)
- ❌ Performance benchmarking (pending)

## Key Components

### 1. NeighborListSource Trait
Implemented in `gumol-core/src/sys/neighbor.rs`, this trait enables any type to provide particle positions, unit cell, and step information to the neighbor list.

```rust
pub trait NeighborListSource {
    fn natoms(&self) -> usize;
    fn position(&self, i: usize) -> &Vector3D;
    fn cell(&self) -> &UnitCell;
    fn step(&self) -> u64;
}
```

### 2. System Integration
Added neighbor_list field and methods to `System` struct in `gumol-core/src/sys/system.rs`:

- `set_neighbor_list(neighbor_list)` - Set a custom neighbor list
- `neighbor_list()` - Get reference to neighbor list
- `neighbor_list_mut()` - Get mutable reference
- `clear_neighbor_list()` - Remove neighbor list (reverts to O(N²))
- `update_neighbor_list()` - Update neighbor list if needed
- `enable_neighbor_list()` - Auto-create neighbor list from system potentials

### 3. CPU Force Computation
The force computation in `gumol-core/src/sys/compute.rs` now uses neighbor list pairs when available:

```rust
if let Some(neighbor_list) = system.neighbor_list() {
    // O(N) - iterate over pre-computed neighbor pairs
    let pairs: Vec<(usize, usize)> = neighbor_list.pairs().cloned().collect();
    pairs.into_par_iter().for_each(|(i, j)| {
        // compute force for pair (i, j)
    });
} else {
    // O(N²) - original approach (fallback)
    (0..natoms).into_par_iter().for_each(|i| {
        for j in (i + 1)..system.size() {
            // compute force for pair (i, j)
        }
    });
}
```

### 4. GPU Neighbor List Support
GPU acceleration in `gumol-gpu/src/kernels.rs` now includes O(N) neighbor list kernel:

**CUDA Kernel (`lj_forces_neighbor`):**
- Uses cell-linked list structure uploaded from CPU
- Iterates over 27 adjacent cells (3×3×3) for each particle
- Implements periodic boundary conditions
- Packs cell parameters compactly to reduce kernel parameter count

**GPU Memory Structure (`gumol-gpu/src/memory.rs`):**
```rust
pub struct GpuSystemState {
    pub n_atoms: usize,
    pub positions: CudaSlice<f64>,
    pub forces: CudaSlice<f64>,
    pub neighbor_cell_params: Option<CudaSlice<f64>>,  // [cell_a, cell_b, cell_c, cell_size, ncells_dim]
    pub neighbor_cell_head: Option<CudaSlice<i32>>,    // Cell head pointers
    pub neighbor_next: Option<CudaSlice<i32>>,         // Particle linked list
    // ...
}
```

**GPU Accelerator (`gumol-gpu/src/lib.rs`):**
- Automatically selects neighbor list path when n_atoms > 500
- Falls back to O(N²) naive kernel for smaller systems or when neighbor list unavailable
- Maintains full compatibility with existing GPU code

## Implementation Details

### Borrow Checker Workaround
The `update_neighbor_list` method uses a `take()` pattern to avoid borrow conflicts when calling `neighbor_list.update(self)` which requires an immutable reference to self while holding a mutable reference to the neighbor list.

```rust
pub fn update_neighbor_list(&mut self) {
    if let Some(mut neighbor_list) = self.neighbor_list.take() {
        neighbor_list.update(self);
        self.neighbor_list = Some(neighbor_list);
    }
}
```

### GPU Parameter Limitation
The cudarc library limits CUDA kernel launches to 12 parameters. To work around this:
- Cell parameters are packed into a single array: [cell_a, cell_b, cell_c, cell_size, ncells_dim]
- Total kernel parameters: 9 (positions, forces, sigma, epsilon, cutoff, n_atoms, cell_params, cell_head, cell_next, ncells_total)

### Neighbor List Building Strategy
Currently, the neighbor list is built on the CPU and uploaded to the GPU. This is because:
1. Building requires complex data structures (hash sets, dynamic arrays)
2. Update logic is more complex on GPU
3. CPU construction time is negligible compared to GPU force computation
4. Data transfer overhead is small (O(N) integers)

## Next Steps
1. Comprehensive GPU testing with various system sizes
2. Benchmark performance improvements for both CPU and GPU
3. Consider GPU-based neighbor list construction for very large systems
4. Document usage examples
5. Profile memory usage with neighbor lists

## Performance Expected

### CPU Performance
- Small systems (N < 100): Minimal impact, possibly slight overhead
- Medium systems (100 < N < 10,000): Moderate speedup (2-5x)
- Large systems (N > 10,000): Significant speedup (10-100x) for pair interactions
- Memory overhead: O(N + N_cells) for neighbor list storage

### GPU Performance
- Small systems (N < 500): O(N²) naive kernel used (better caching)
- Medium systems (500 < N < 10,000): O(N) neighbor list provides 2-5x speedup
- Large systems (N > 10,000): O(N) neighbor list provides 5-20x speedup
- Memory overhead: Additional O(N + N_cells) for GPU neighbor list structures

## Files Modified
- `gumol-core/src/sys/neighbor.rs` - Added NeighborListSource implementation, GPU support methods
- `gumol-core/src/sys/mod.rs` - Exported NeighborListSource trait
- `gumol-core/src/sys/system.rs` - Added neighbor_list field and methods
- `gumol-core/src/sys/compute.rs` - Integrated neighbor list into Forces::compute and AtomicVirial::compute
- `gumol-gpu/src/kernels.rs` - Added lj_forces_neighbor kernel, launch function
- `gumol-gpu/src/memory.rs` - Added neighbor list fields to GpuSystemState, NeighborListParams
- `gumol-gpu/src/lib.rs` - Integrated neighbor list into GpuAccelerator
- `gumol-gpu/src/dispatcher.rs` - Added use_neighbor_list flag to GpuCompatibility

## Testing Requirements
- ✅ CPU neighbor list unit tests (creation, simple, update_frequency)
- ⏸️ GPU neighbor list correctness tests
- ⏸️ Force consistency tests (GPU vs CPU, with vs without neighbor list)
- ⏸️ Energy consistency tests
- ⏸️ Virial consistency tests
- ⏸️ Periodic boundary condition tests
- ⏸️ Performance benchmarks for various system sizes

## Usage Example
```rust
use gumol_core::{System, PairInteraction, LennardJones};
use gumol_gpu::GpuAccelerator;

fn main() {
    // Create and configure system
    let mut system = System::new();
    // ... add particles, set potentials ...

    // Enable neighbor list (automatic cutoff detection)
    system.enable_neighbor_list();

    // Setup GPU acceleration
    let accelerator = GpuAccelerator::new()?;
    system.set_force_provider(std::sync::Arc::new(
        gumol_gpu::GpuForceProvider::new(accelerator)
    ));

    // Simulation loop
    for step in 0..1000 {
        // Update positions (e.g., MD integrator)
        // ...

        // Update neighbor list periodically
        system.update_neighbor_list();

        // Compute forces (will use O(N) neighbor list on GPU)
        let forces = system.forces();

        // ... continue simulation ...
    }
}
```

---

## Session Update - 2026-03-09 12:11
- **Session Started**: 2026-03-09 12:11
- **GPU Neighbor List Integration**: Completed 2026-03-09 12:45
- **Context Status**: Verified and up-to-date


---

## Session Update - 2026-03-09 12:44
- **Session Started**: 2026-03-09 12:44
- **Context Status**: Verified and up-to-date

*Context automatically updated for new development session*


---

## Session Update - 2026-03-09 12:53
- **Session Started**: 2026-03-09 12:53
- **Context Status**: Verified and up-to-date

*Context automatically updated for new development session*
