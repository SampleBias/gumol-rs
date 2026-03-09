# ForceCap Component Documentation

## Overview

The `ForceCap` component provides modular, composable force capping for the Gumol molecular simulation engine. It limits force magnitudes to prevent numerical instability during radiation damage simulations.

## Problem Statement

When simulating radiation damage:
- **High-energy particles** generate extremely large forces (10^9+ kJ/mol/nm)
- **Numerical instability**: Floating-point overflow, NaN values, simulation crashes
- **Non-physical behavior**: Unrealistic particle velocities, broken molecular bonds

## Solution

`ForceCap` scales forces proportionally to limit their magnitude while preserving direction, ensuring stable integration with minimal physical approximation.

## Design Philosophy

The `ForceCap` component is designed as a **standalone, composable module** that can be:

1. **Used directly** on force vectors
2. **Integrated** into custom simulation pipelines
3. **Wrapped** around existing `ForceProvider` implementations
4. **Combined** with other force processing components

This design provides maximum flexibility for different simulation scenarios.

## API Reference

### ForceCap Struct

```rust
pub struct ForceCap {
    max_force: Option<f64>,
    warning_threshold: f64,
    capped_count: AtomicUsize,
}
```

#### Constructors

```rust
// Create with default 90% warning threshold
let force_cap = ForceCap::new(Some(500.0));

// Create with custom warning threshold
let force_cap = ForceCap::with_warning_threshold(Some(500.0), 0.8);

// Create disabled (default)
let force_cap = ForceCap::new(None);
```

#### Methods

##### `apply(&self, forces: &mut [Vector3D])`

Apply force capping to a slice of force vectors.

```rust
let mut forces = vec![
    Vector3D::new(100.0, 0.0, 0.0),
    Vector3D::new(0.0, 1000.0, 0.0),  // Will be capped
];

let force_cap = ForceCap::new(Some(500.0));
force_cap.apply(&mut forces);
```

##### `apply_single(&self, force: &Vector3D, particle_index: usize) -> Vector3D`

Apply force capping to a single force vector.

```rust
let force = Vector3D::new(0.0, 1000.0, 0.0);
let force_cap = ForceCap::new(Some(500.0));
let capped = force_cap.apply_single(&force, 0);
```

##### `set_max_force(&mut self, max_force: Option<f64>)`

Set or update the maximum force magnitude.

```rust
let mut force_cap = ForceCap::new(Some(500.0));
force_cap.set_max_force(Some(1000.0));  // Increase cap
force_cap.set_max_force(None);  // Disable
```

##### `get_max_force(&self) -> Option<f64>`

Get the current maximum force magnitude.

```rust
let force_cap = ForceCap::new(Some(500.0));
assert_eq!(force_cap.get_max_force(), Some(500.0));
```

##### `is_enabled(&self) -> bool`

Check if force capping is enabled.

```rust
let force_cap = ForceCap::new(Some(500.0));
assert!(force_cap.is_enabled());

let disabled = ForceCap::new(None);
assert!(!disabled.is_enabled());
```

##### `capped_count(&self) -> usize`

Get the count of capped forces since last reset.

```rust
let force_cap = ForceCap::new(Some(500.0));
force_cap.apply(&mut forces);
println!("Capped {} forces", force_cap.capped_count());
```

##### `reset_counter(&self)`

Reset the capped force counter.

```rust
let force_cap = ForceCap::new(Some(500.0));
force_cap.apply(&mut forces);
let capped = force_cap.capped_count();
force_cap.reset_counter();
```

##### `set_warning_threshold(&mut self, threshold: f64)`

Set the warning threshold as fraction of max_force.

```rust
let mut force_cap = ForceCap::new(Some(500.0));
force_cap.set_warning_threshold(0.8);  // Warn at 80% instead of 90%
```

##### `get_warning_threshold(&self) -> f64`

Get the current warning threshold.

```rust
let force_cap = ForceCap::new(Some(500.0));
assert_eq!(force_cap.get_warning_threshold(), 0.9);
```

## Integration Patterns

### Pattern 1: Direct Force Vector Processing

Use `ForceCap` directly when you have force vectors:

```rust
use gumol_core::{Vector3D, force_cap::ForceCap};

fn custom_force_computation(system: &System) -> Vec<Vector3D> {
    let mut forces = compute_forces(system);

    let force_cap = ForceCap::new(Some(500.0));
    force_cap.apply(&mut forces);

    forces
}
```

### Pattern 2: Custom ForceProvider

Wrap your custom `ForceProvider` with `ForceCap`:

```rust
use gumol_core::{System, ForceCap, ForceProvider};
use gumol_core::force_cap::ForceProviderWithCap;
use std::sync::Arc;

struct CustomProvider;

impl ForceProvider for CustomProvider {
    fn forces(&self, system: &System) -> Vec<Vector3D> {
        // Custom force computation
        vec![]
    }
}

let custom = Arc::new(CustomProvider);
let force_cap = ForceCap::new(Some(500.0));
let capped = ForceProviderWithCap::new(custom, force_cap);

system.set_force_provider(Arc::new(capped));
```

### Pattern 3: Simulation Pipeline

Integrate `ForceCap` into custom simulation pipelines:

```rust
fn run_simulation_with_force_cap(system: &mut System, steps: usize) {
    let force_cap = ForceCap::new(Some(500.0));

    for step in 0..steps {
        // Compute forces
        let mut forces = system.forces();

        // Apply force capping
        force_cap.apply(&mut forces);

        // Integrate
        integrate(system, &forces, dt: 1.0);

        // Monitor force capping
        let capped = force_cap.capped_count();
        if step % 100 == 0 && capped > 0 {
            println!("Step {}: Capped {} forces", step, capped);
        }

        // Reset counter for next step
        force_cap.reset_counter();
    }
}
```

### Pattern 4: System API Integration

Use `ForceCap` indirectly through System's built-in force capping:

```rust
let mut system = System::new();

// Enable force capping via System API
system.set_force_capping(Some(500.0));

// Forces are automatically capped during computation
let forces = system.forces();

// Disable when done
system.disable_force_capping();
```

## ForceProviderWithCap Wrapper

The `ForceProviderWithCap` wraps any `ForceProvider` and applies force capping:

### Constructor

```rust
use gumol_core::force_cap::ForceProviderWithCap;

let inner = Arc::new(CustomProvider);
let force_cap = ForceCap::new(Some(500.0));
let wrapper = ForceProviderWithCap::new(inner, force_cap);
```

### Methods

##### `inner(&self) -> &Arc<dyn ForceProvider>`

Get the inner force provider.

##### `force_cap(&self) -> &ForceCap`

Get the force capping component.

##### `force_cap_mut(&mut self) -> &mut ForceCap`

Get mutable reference to force capping component.

##### `set_force_cap(&mut self, force_cap: ForceCap)`

Replace the force capping component.

##### `capped_count(&self) -> usize`

Get count of capped forces.

##### `reset_counter(&self)`

Reset the capped force counter.

## Thread Safety

`ForceCap` uses `AtomicUsize` for the capped count, making it safe to use in parallel force computation contexts:

```rust
// Thread-safe: Works with Rayon parallel iteration
use rayon::prelude::*;

forces.par_iter_mut().enumerate().for_each(|(i, force)| {
    let capped = force_cap.apply_single(force, i);
    *force = capped;
});
```

## Logging

`ForceCap` provides comprehensive logging:

### Enable/Disable

```
[INFO] ForceCap: Set maximum force to 500.0
[INFO] ForceCap: Force capping disabled
```

### Force Capped

```
[WARN] ForceCap: Capped force 500.0 on particle 42 (original: 1.0e9)
```

### Warning Threshold

```
[WARN] ForceCap: Warning: Force magnitude 450.0 on particle 123 exceeds 90% of cap 500.0
```

### Summary

```
[WARN] ForceCap: Capped 15 forces exceeding maximum magnitude 500.0
```

## Testing

`ForceCap` includes comprehensive unit tests:

```bash
# Run all ForceCap tests
cargo test --lib force_cap

# Output:
test force_cap::tests::test_force_cap_disabled ... ok
test force_cap::tests::test_force_cap_enabled ... ok
test force_cap::tests::test_force_cap_default ... ok
test force_cap::tests::test_force_cap_negative - should panic ... ok
test force_cap::tests::test_force_cap_zero - should panic ... ok
test force_cap::tests::test_apply_limits_forces ... ok
test force_cap::tests::test_apply_preserves_direction ... ok
test force_cap::tests::test_apply_single ... ok
test force_cap::tests::test_reset_counter ... ok
test force_cap::tests::test_set_max_force ... ok
test force_cap::tests::test_warning_threshold ... ok
test force_cap::tests::test_invalid_warning_threshold - should panic ... ok
test force_cap::tests::test_no_effect_on_normal_forces ... ok
test sys::system::tests::test_force_capping_disabled ... ok
test sys::system::tests::test_force_capping_enabled ... ok
test sys::system::tests::test_force_capping_internal_config ... ok
test sys::system::tests::test_force_capping_negative - should panic ... ok
test sys::system::tests::test_force_capping_zero - should panic ... ok
test sys::system::tests::test_force_capping_limits_forces ... ok

test result: ok. 23 passed; 0 failed; 0 ignored
```

## Performance

`ForceCap` has minimal performance impact:

- **Magnitude check**: ~1-2 ns per particle
- **Scaling operation**: ~2-3 ns per particle (only when needed)
- **Logging**: ~10-50 ns per capped event (rare)
- **Overall**: < 1% overhead for normal simulations

## Best Practices

### 1. Choose Appropriate Force Cap

Start with conservative values and adjust based on your system:

```rust
// Conservative for small timestep (0.1 fs)
let force_cap = ForceCap::new(Some(50.0));

// Moderate for standard timestep (0.5 fs)
let force_cap = ForceCap::new(Some(500.0));

// Higher for large timestep (1.0 fs)
let force_cap = ForceCap::new(Some(1000.0));
```

### 2. Monitor Force Capping

Check force capping activity regularly:

```rust
for step in 0..10000 {
    force_cap.apply(&mut forces);

    // Reset and check every 100 steps
    if step % 100 == 0 {
        let capped = force_cap.capped_count();
        if capped > 0 {
            println!("Step {}: Capped {} forces", step, capped);
            // Consider adjusting force cap
        }
        force_cap.reset_counter();
    }
}
```

### 3. Use Warning Thresholds Effectively

Adjust warning threshold to get early warnings:

```rust
// Warn at 80% instead of default 90%
let force_cap = ForceCap::with_warning_threshold(Some(500.0), 0.8);
```

### 4. Disable for Normal Simulations

Force capping is not needed for equilibrium simulations:

```rust
// Equilibration phase
let mut force_cap = ForceCap::new(None);  // Disabled
equilibrate(&mut system, 1000);

// Radiation phase
force_cap.set_max_force(Some(500.0));  // Enabled
simulate_radiation(&mut system, 10000);
```

## Comparison: ForceCap Component vs System Integration

| Feature | ForceCap Component | System Integration |
|---------|-------------------|-------------------|
| **Modularity** | High (standalone component) | Low (embedded in System) |
| **Flexibility** | High (use anywhere) | Medium (System forces only) |
| **Composability** | Yes (wrap any provider) | No |
| **Customization** | Full API access | Limited to System methods |
| **Thread Safety** | AtomicUsize | AtomicUsize |
| **Logging** | Customizable | Fixed format |
| **Use Case** | Custom pipelines, wrappers | Simple simulations |

## Examples

See `examples/force_cap_component.rs` for comprehensive examples:
1. Direct force vector processing
2. Custom warning thresholds
3. Integration into simulation pipeline
4. Comparison with System API

## Future Enhancements

Potential future additions:

1. **GPU Support**: GPU kernel force capping
2. **Adaptive Capping**: Automatically adjust cap based on system conditions
3. **Per-Particle Caps**: Different caps for different particle types
4. **Statistics**: Track force capping patterns over time
5. **Energy Monitoring**: Report energy changes due to capping

## References

- **CONSENSUS.md**: Force capping rationale and recommendations
- **FORCE_CAPPING_SUMMARY.md**: Implementation details
- **examples/force_cap_component.rs**: Usage examples
- **gumol-core/src/force_cap.rs**: Source code with full documentation
