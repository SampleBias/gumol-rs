# Neighbor List Force Integration - Project README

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
