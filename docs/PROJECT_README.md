# Neighbor List Force Integration - Project README

## Overview
This project integrates the cell-linked list neighbor list algorithm into the force computation pipeline of the Gumol molecular simulation engine. The integration provides O(N) scaling for pair-wise force computation instead of the default O(N²) approach.

## Current Status
- ✅ NeighborListSource trait implementation for System
- ✅ System struct integration (neighbor_list field, getters/setters)
- ✅ System methods: update_neighbor_list, enable_neighbor_list
- ⏸️ Force computation integration (in progress)
- ❌ AtomicVirial integration (pending)
- ❌ Testing and benchmarking (pending)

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

### 3. Force Computation
The force computation in `gumol-core/src/sys/compute.rs` needs to be updated to use neighbor list pairs when available. The Forces::compute method should:
1. Check if neighbor_list exists on system
2. If yes, iterate over neighbor_list.pairs() instead of all (i, j) pairs
3. If no, use original O(N²) approach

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

## Next Steps
1. Complete Forces::compute integration with neighbor list
2. Update AtomicVirial::compute to use neighbor list
3. Add comprehensive tests
4. Benchmark performance improvements
5. Document usage examples

## Performance Expected
- Small systems (N < 100): Minimal impact, possibly slight overhead
- Medium systems (100 < N < 10,000): Moderate speedup (2-5x)
- Large systems (N > 10,000): Significant speedup (10-100x) for pair interactions
- Memory overhead: O(N + N_cells) for neighbor list storage

## Files Modified
- `gumol-core/src/sys/neighbor.rs` - Added NeighborListSource implementation for System
- `gumol-core/src/sys/mod.rs` - Exported NeighborListSource trait
- `gumol-core/src/sys/system.rs` - Added neighbor_list field and methods
- `gumol-core/src/sys/compute.rs` - Pending neighbor list integration

## Testing Requirements
- Verify forces identical with and without neighbor list
- Test neighbor list update triggers (step-based, displacement-based)
- Test periodic boundary conditions
- Test various system sizes
- Benchmark performance gains
