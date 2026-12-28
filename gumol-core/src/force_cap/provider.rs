// Gumol - ForceCap ForceProvider Wrapper
// Copyright (C) Gumol's contributors — BSD license

//! ForceProvider wrapper for ForceCap component
//!
//! This module provides a `ForceProvider` implementation that wraps another
//! `ForceProvider` and applies force capping to the computed forces.
//!
//! # Example
//!
//! ```
//! use gumol_core::{System, ForceCap, ForceProvider, Vector3D};
//! use gumol_core::force_cap::provider::ForceProviderWithCap;
//! use std::sync::Arc;
//!
//! struct ExampleProvider;
//! impl ForceProvider for ExampleProvider {
//!     fn forces(&self, _: &System) -> Vec<Vector3D> {
//!         vec![Vector3D::new(1000.0, 0.0, 0.0)]
//!     }
//! }
//! let system = System::new();
//!
//! // Create force cap
//! let force_cap = ForceCap::new(Some(500.0));
//!
//! // Use an existing force provider (e.g., GPU)
//! let existing_provider = Arc::new(ExampleProvider);
//!
//! // Wrap with force cap
//! let capped_provider = ForceProviderWithCap::new(
//!     existing_provider,
//!     force_cap
//! );
//!
//! assert_eq!(capped_provider.forces(&system)[0].norm(), 500.0);
//! ```

use std::sync::Arc;

use crate::force_cap::ForceCap;
use crate::{ForceProvider, System, Vector3D};

/// ForceProvider wrapper that applies force capping.
///
/// This wraps another `ForceProvider` and caps the resulting forces
/// before returning them. This allows force capping to be used with
/// any force provider (CPU, GPU, custom, etc.).
///
/// # Example
///
/// ```
/// # use gumol_core::{System, ForceCap, ForceProvider, Vector3D};
/// # use gumol_core::force_cap::provider::ForceProviderWithCap;
/// # use std::sync::Arc;
///
/// struct CustomForceProvider;
///
/// impl ForceProvider for CustomForceProvider {
///     fn forces(&self, _system: &System) -> Vec<Vector3D> {
///         // Custom force computation
///         vec![]
///     }
/// }
///
/// let mut system = System::new();
/// // ... setup system ...
///
/// // Create custom force provider
/// let custom_provider = Arc::new(CustomForceProvider);
///
/// // Wrap with force cap
/// let force_cap = ForceCap::new(Some(500.0));
/// let capped_provider = ForceProviderWithCap::new(
///     custom_provider,
///     force_cap
/// );
///
/// // Use wrapped provider
/// system.set_force_provider(Arc::new(capped_provider));
/// let forces = system.forces();  // Forces will be capped
/// ```
pub struct ForceProviderWithCap {
    /// Inner force provider (CPU, GPU, custom, etc.)
    inner: Arc<dyn ForceProvider>,

    /// Force capping component
    force_cap: ForceCap,
}

impl ForceProviderWithCap {
    /// Create a new `ForceProviderWithCap` wrapper.
    ///
    /// # Arguments
    ///
    /// * `inner` - Inner force provider to wrap.
    /// * `force_cap` - Force capping component.
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::{System, ForceCap};
    /// # use gumol_core::force_cap::provider::ForceProviderWithCap;
    /// # use gumol_core::ForceProvider;
    /// # use std::sync::Arc;
    /// # struct DummyProvider;
    /// # impl ForceProvider for DummyProvider {
    /// #     fn forces(&self, _s: &System) -> Vec<gumol_core::Vector3D> { vec![] }
    /// # }
    /// let inner = Arc::new(DummyProvider);
    /// let force_cap = ForceCap::new(Some(500.0));
    /// let wrapper = ForceProviderWithCap::new(inner, force_cap);
    /// ```
    pub fn new(inner: Arc<dyn ForceProvider>, force_cap: ForceCap) -> Self {
        ForceProviderWithCap { inner, force_cap }
    }

    /// Get a reference to the inner force provider.
    pub fn inner(&self) -> &Arc<dyn ForceProvider> {
        &self.inner
    }

    /// Get a reference to the force capping component.
    pub fn force_cap(&self) -> &ForceCap {
        &self.force_cap
    }

    /// Get a mutable reference to the force capping component.
    pub fn force_cap_mut(&mut self) -> &mut ForceCap {
        &mut self.force_cap
    }

    /// Replace the force capping component.
    pub fn set_force_cap(&mut self, force_cap: ForceCap) {
        self.force_cap = force_cap;
    }

    /// Get the number of forces capped in last computation.
    pub fn capped_count(&self) -> usize {
        self.force_cap.capped_count()
    }

    /// Reset the force capping counter.
    pub fn reset_counter(&self) {
        self.force_cap.reset_counter();
    }
}

impl ForceProvider for ForceProviderWithCap {
    fn forces_into(&self, system: &System, forces: &mut Vec<Vector3D>) {
        self.inner.forces_into(system, forces);
        self.force_cap.apply(forces);
    }

    fn forces(&self, system: &System) -> Vec<Vector3D> {
        // Compute forces using inner provider
        let mut forces = self.inner.forces(system);

        // Apply force capping
        self.force_cap.apply(&mut forces);

        forces
    }

    fn manages_own_neighbor_list(&self) -> bool {
        self.inner.manages_own_neighbor_list()
    }

    fn constrain_positions(
        &self,
        topology: &crate::sys::ConstraintTopologyDesc,
        cell: &crate::UnitCell,
        previous_cell: &crate::UnitCell,
        previous_positions: &[Vector3D],
        positions: &mut [Vector3D],
        shake_tol: f64,
        monitor_tol: f64,
    ) -> Result<Option<f64>, crate::sys::ForceError> {
        self.inner.constrain_positions(
            topology,
            cell,
            previous_cell,
            previous_positions,
            positions,
            shake_tol,
            monitor_tol,
        )
    }

    fn constrain_velocities(
        &self,
        topology: &crate::sys::ConstraintTopologyDesc,
        cell: &crate::UnitCell,
        positions: &[Vector3D],
        velocities: &mut [Vector3D],
        radial_tol: f64,
    ) -> Result<Option<()>, crate::sys::ForceError> {
        self.inner
            .constrain_velocities(topology, cell, positions, velocities, radial_tol)
    }

    fn monitor_constraints(
        &self,
        topology: &crate::sys::ConstraintTopologyDesc,
        cell: &crate::UnitCell,
        positions: &[Vector3D],
        monitor_tol: f64,
    ) -> Result<Option<f64>, crate::sys::ForceError> {
        self.inner.monitor_constraints(topology, cell, positions, monitor_tol)
    }

    fn invalidate_resident_state(&self) {
        self.inner.invalidate_resident_state();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Dummy force provider for testing
    struct TestForceProvider;

    impl ForceProvider for TestForceProvider {
        fn forces(&self, _system: &System) -> Vec<Vector3D> {
            vec![
                Vector3D::new(100.0, 0.0, 0.0),
                Vector3D::new(0.0, 1000.0, 0.0), // Will be capped
                Vector3D::new(0.0, 0.0, 50.0),
            ]
        }
    }

    #[test]
    fn test_force_provider_with_cap() {
        let system = System::new();
        let inner = Arc::new(TestForceProvider);

        let force_cap = ForceCap::new(Some(500.0));
        let wrapper = ForceProviderWithCap::new(inner, force_cap);

        let forces = wrapper.forces(&system);

        // Second force should be capped to 500.0
        assert_eq!(forces[0].norm(), 100.0); // Unchanged
        assert_eq!(forces[1].norm(), 500.0); // Capped
        assert_eq!(forces[2].norm(), 50.0); // Unchanged
        assert_eq!(wrapper.capped_count(), 1);
    }

    #[test]
    fn test_force_provider_with_cap_disabled() {
        let system = System::new();
        let inner = Arc::new(TestForceProvider);

        let force_cap = ForceCap::new(None); // Disabled
        let wrapper = ForceProviderWithCap::new(inner, force_cap);

        let forces = wrapper.forces(&system);

        // All forces should be unchanged
        assert_eq!(forces[0].norm(), 100.0);
        assert_eq!(forces[1].norm(), 1000.0);
        assert_eq!(forces[2].norm(), 50.0);
        assert_eq!(wrapper.capped_count(), 0);
    }

    #[test]
    fn test_force_provider_accessors() {
        let _system = System::new();
        let inner = Arc::new(TestForceProvider);
        let force_cap = ForceCap::new(Some(500.0));

        let mut wrapper = ForceProviderWithCap::new(inner.clone(), force_cap);

        // Test inner accessor (cast to trait object)
        let inner_ref: &Arc<dyn ForceProvider> = wrapper.inner();
        let inner_dyn: Arc<dyn ForceProvider> = inner;
        assert!(Arc::ptr_eq(inner_ref, &inner_dyn));

        // Test force_cap accessor
        assert!(wrapper.force_cap().is_enabled());

        // Test force_cap_mut
        wrapper.force_cap_mut().set_max_force(None);
        assert!(!wrapper.force_cap().is_enabled());

        // Test set_force_cap
        let new_cap = ForceCap::new(Some(1000.0));
        wrapper.set_force_cap(new_cap);
        assert_eq!(wrapper.force_cap().get_max_force(), Some(1000.0));
    }
}
