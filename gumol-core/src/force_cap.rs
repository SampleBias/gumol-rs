// Gumol - Force Capping Component
// Copyright (C) Gumol's contributors — BSD license

//! Force capping component for preventing numerical instability
//!
//! The `ForceCap` component limits the maximum force magnitude applied to
//! particles, preventing numerical instability during radiation damage simulations.
//!
//! # Example
//!
//! ```
//! use gumol_core::{System, Vector3D};
//! use gumol_core::force_cap::ForceCap;
//!
//! let mut system = System::new();
//! // ... setup system ...
//!
//! // Create force cap component
//! let force_cap = ForceCap::new(Some(500.0));  // 500 kJ/mol/nm
//!
//! // Compute forces
//! let mut forces = system.forces();
//!
//! // Apply force capping
//! force_cap.apply(&mut forces);
//!
//! // Check how many forces were capped
//! println!("Capped {} forces", force_cap.capped_count());
//! ```

pub mod provider;

use std::sync::atomic::{AtomicUsize, Ordering};

use crate::Vector3D;
use log_once::warn_once;

/// Component that caps force magnitudes to prevent numerical instability.
///
/// Force capping is critical for radiation damage simulations, where high-energy
/// particles can generate extremely large forces (10^9+ kJ/mol/nm) that cause
/// simulation crashes due to floating-point overflow or NaN values.
///
/// The `ForceCap` component scales forces proportionally to limit their magnitude
/// while preserving direction. This ensures stable integration while maintaining
/// physical reasonableness.
///
/// # Thread Safety
///
/// `ForceCap` uses `AtomicUsize` for the capped count, making it safe to
/// use in parallel force computation contexts.
///
/// # Design Philosophy
///
/// `ForceCap` is designed as a standalone component that can be:
/// - Applied directly to force vectors
/// - Used as a `ForceProvider` wrapper
/// - Integrated into custom force computation pipelines
///
/// This composability allows flexible integration into different simulation scenarios.
pub struct ForceCap {
    /// Maximum allowed force magnitude.
    /// If None, force capping is disabled.
    max_force: Option<f64>,

    /// Warning threshold as fraction of max_force (e.g., 0.9 = 90%).
    /// Forces exceeding this threshold will trigger a warning.
    warning_threshold: f64,

    /// Count of how many forces have been capped.
    /// Uses AtomicUsize for thread safety.
    capped_count: AtomicUsize,
}

impl Clone for ForceCap {
    fn clone(&self) -> Self {
        ForceCap {
            max_force: self.max_force,
            warning_threshold: self.warning_threshold,
            capped_count: AtomicUsize::new(self.capped_count.load(Ordering::Relaxed)),
        }
    }
}

impl ForceCap {
    /// Create a new `ForceCap` component.
    ///
    /// # Arguments
    ///
    /// * `max_force` - Maximum allowed force magnitude (in simulation units).
    ///                 Use None to disable force capping.
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::force_cap::ForceCap;
    /// // Disable force capping
    /// let force_cap = ForceCap::new(None);
    ///
    /// // Enable force capping at 500.0 kJ/mol/nm
    /// let force_cap = ForceCap::new(Some(500.0));
    ///
    /// // Enable force capping at 1000.0 kJ/mol/nm
    /// let force_cap = ForceCap::new(Some(1000.0));
    /// ```
    pub fn new(max_force: Option<f64>) -> Self {
        if let Some(force) = max_force {
            assert!(force > 0.0, "Force cap must be positive");
        }

        ForceCap {
            max_force,
            warning_threshold: 0.9, // Default: warn at 90% of cap
            capped_count: AtomicUsize::new(0),
        }
    }

    /// Create a new `ForceCap` with custom warning threshold.
    ///
    /// # Arguments
    ///
    /// * `max_force` - Maximum allowed force magnitude.
    /// * `warning_threshold` - Fraction of max_force at which to warn (0.0-1.0).
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::force_cap::ForceCap;
    /// // Warn at 80% of cap
    /// let force_cap = ForceCap::with_warning_threshold(
    ///     Some(500.0),
    ///     0.8
    /// );
    /// ```
    pub fn with_warning_threshold(max_force: Option<f64>, warning_threshold: f64) -> Self {
        assert!(
            warning_threshold > 0.0 && warning_threshold < 1.0,
            "Warning threshold must be between 0.0 and 1.0"
        );

        if let Some(force) = max_force {
            assert!(force > 0.0, "Force cap must be positive");
        }

        ForceCap {
            max_force,
            warning_threshold,
            capped_count: AtomicUsize::new(0),
        }
    }

    /// Set the maximum force magnitude.
    ///
    /// # Arguments
    ///
    /// * `max_force` - New maximum force magnitude. Use None to disable.
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::force_cap::ForceCap;
    /// let mut force_cap = ForceCap::new(Some(500.0));
    ///
    /// // Disable force capping
    /// force_cap.set_max_force(None);
    ///
    /// // Enable with different value
    /// force_cap.set_max_force(Some(1000.0));
    /// ```
    pub fn set_max_force(&mut self, max_force: Option<f64>) {
        if let Some(force) = max_force {
            assert!(force > 0.0, "Force cap must be positive");
            log::info!("ForceCap: Set maximum force to {}", force);
        } else {
            log::info!("ForceCap: Force capping disabled");
        }
        self.max_force = max_force;
        self.reset_counter();
    }

    /// Get the current maximum force magnitude.
    ///
    /// Returns None if force capping is disabled.
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::force_cap::ForceCap;
    /// let force_cap = ForceCap::new(Some(500.0));
    /// assert_eq!(force_cap.get_max_force(), Some(500.0));
    /// ```
    pub fn get_max_force(&self) -> Option<f64> {
        self.max_force
    }

    /// Check if force capping is enabled.
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::force_cap::ForceCap;
    /// let force_cap = ForceCap::new(Some(500.0));
    /// assert!(force_cap.is_enabled());
    ///
    /// let force_cap_disabled = ForceCap::new(None);
    /// assert!(!force_cap_disabled.is_enabled());
    /// ```
    pub fn is_enabled(&self) -> bool {
        self.max_force.is_some()
    }

    /// Apply force capping to a slice of force vectors.
    ///
    /// Forces exceeding `max_force` are scaled down proportionally,
    /// preserving direction. Warnings are logged for forces approaching
    /// the cap threshold.
    ///
    /// # Arguments
    ///
    /// * `forces` - Mutable slice of force vectors to cap.
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::{Vector3D, force_cap::ForceCap};
    /// let mut forces = vec![
    ///     Vector3D::new(100.0, 0.0, 0.0),
    ///     Vector3D::new(0.0, 1000.0, 0.0),  // Will be capped
    ///     Vector3D::new(0.0, 0.0, 50.0),
    /// ];
    ///
    /// let force_cap = ForceCap::new(Some(500.0));
    /// force_cap.apply(&mut forces);
    ///
    /// // Second force is capped to 500.0
    /// assert_eq!(forces[1].norm(), 500.0);
    /// ```
    pub fn apply(&self, forces: &mut [Vector3D]) {
        if !self.is_enabled() {
            return; // Force capping disabled
        }

        let max_force = self.max_force.unwrap();
        let warning_threshold = self.warning_threshold * max_force;

        for (i, force) in forces.iter_mut().enumerate() {
            let magnitude = force.norm();

            if magnitude > max_force {
                // Force exceeds cap, scale it down
                let scale = max_force / magnitude;
                *force *= scale;
                let _ = self.capped_count.fetch_add(1, Ordering::Relaxed);

                warn_once!(
                    "ForceCap: Capped force {} on particle {} (original: {})",
                    max_force,
                    i,
                    magnitude
                );
            } else if magnitude > warning_threshold {
                // Force approaching cap, warn user
                warn_once!(
                    "ForceCap: Warning: Force magnitude {} on particle {} exceeds {:.0}% of cap {}",
                    magnitude,
                    i,
                    self.warning_threshold * 100.0,
                    max_force
                );
            }
        }

        // Log summary if forces were capped
        let capped = self.capped_count.load(Ordering::Relaxed);
        if capped > 0 {
            log::warn!(
                "ForceCap: Capped {} forces exceeding maximum magnitude {}",
                capped,
                max_force
            );
        }
    }

    /// Apply force capping to a single force vector.
    ///
    /// Returns the capped force (or original if not capped).
    ///
    /// # Arguments
    ///
    /// * `force` - Force vector to cap.
    /// * `particle_index` - Index of the particle (for logging).
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::{Vector3D, force_cap::ForceCap};
    /// let force = Vector3D::new(0.0, 1000.0, 0.0);
    /// let force_cap = ForceCap::new(Some(500.0));
    ///
    /// let capped = force_cap.apply_single(&force, 0);
    /// assert_eq!(capped.norm(), 500.0);  // Capped to 500.0
    /// ```
    pub fn apply_single(&self, force: &Vector3D, particle_index: usize) -> Vector3D {
        if !self.is_enabled() {
            return *force; // Force capping disabled
        }

        let max_force = self.max_force.unwrap();
        let warning_threshold = self.warning_threshold * max_force;
        let magnitude = force.norm();

        if magnitude > max_force {
            // Force exceeds cap, scale it down
            let scale = max_force / magnitude;
            let _ = self.capped_count.fetch_add(1, Ordering::Relaxed);

            warn_once!(
                "ForceCap: Capped force {} on particle {} (original: {})",
                max_force,
                particle_index,
                magnitude
            );

            *force * scale
        } else if magnitude > warning_threshold {
            // Force approaching cap, warn user
            warn_once!(
                "ForceCap: Warning: Force magnitude {} on particle {} exceeds {:.0}% of cap {}",
                magnitude,
                particle_index,
                self.warning_threshold * 100.0,
                max_force
            );

            *force
        } else {
            *force
        }
    }

    /// Get the count of capped forces since last reset.
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::{Vector3D, force_cap::ForceCap};
    /// let mut forces = vec![
    ///     Vector3D::new(1000.0, 0.0, 0.0),
    ///     Vector3D::new(2000.0, 0.0, 0.0),
    /// ];
    ///
    /// let force_cap = ForceCap::new(Some(500.0));
    /// force_cap.apply(&mut forces);
    ///
    /// assert_eq!(force_cap.capped_count(), 2);
    /// ```
    pub fn capped_count(&self) -> usize {
        self.capped_count.load(Ordering::Relaxed)
    }

    /// Reset the capped force counter.
    ///
    /// Useful for calling periodically (e.g., every simulation step) to
    /// monitor force capping activity.
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::force_cap::ForceCap;
    /// let force_cap = ForceCap::new(Some(500.0));
    ///
    /// // ... simulation ...
    /// let capped = force_cap.capped_count();
    /// if capped > 0 {
    ///     println!("Capped {} forces this step", capped);
    /// }
    /// force_cap.reset_counter();
    /// ```
    pub fn reset_counter(&self) {
        self.capped_count.store(0, Ordering::Relaxed);
    }

    /// Set the warning threshold as fraction of max_force.
    ///
    /// # Arguments
    ///
    /// * `threshold` - Fraction of max_force (0.0-1.0).
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::force_cap::ForceCap;
    /// let mut force_cap = ForceCap::new(Some(500.0));
    ///
    /// // Warn at 80% of cap instead of default 90%
    /// force_cap.set_warning_threshold(0.8);
    /// ```
    pub fn set_warning_threshold(&mut self, threshold: f64) {
        assert!(
            threshold > 0.0 && threshold < 1.0,
            "Warning threshold must be between 0.0 and 1.0"
        );
        self.warning_threshold = threshold;
    }

    /// Get the current warning threshold.
    pub fn get_warning_threshold(&self) -> f64 {
        self.warning_threshold
    }
}

impl Default for ForceCap {
    fn default() -> Self {
        // Default: force capping disabled
        Self::new(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_force_cap_disabled() {
        let force_cap = ForceCap::new(None);
        assert!(!force_cap.is_enabled());
        assert_eq!(force_cap.get_max_force(), None);
    }

    #[test]
    fn test_force_cap_enabled() {
        let force_cap = ForceCap::new(Some(500.0));
        assert!(force_cap.is_enabled());
        assert_eq!(force_cap.get_max_force(), Some(500.0));
    }

    #[test]
    fn test_force_cap_default() {
        let force_cap = ForceCap::default();
        assert!(!force_cap.is_enabled());
    }

    #[test]
    #[should_panic(expected = "Force cap must be positive")]
    fn test_force_cap_negative() {
        let _ = ForceCap::new(Some(-100.0));
    }

    #[test]
    #[should_panic(expected = "Force cap must be positive")]
    fn test_force_cap_zero() {
        let _ = ForceCap::new(Some(0.0));
    }

    #[test]
    fn test_apply_limits_forces() {
        let mut forces = vec![
            Vector3D::new(100.0, 0.0, 0.0),
            Vector3D::new(0.0, 1000.0, 0.0), // Will be capped
            Vector3D::new(0.0, 0.0, 50.0),
        ];

        let force_cap = ForceCap::new(Some(500.0));
        force_cap.apply(&mut forces);

        assert_eq!(forces[0].norm(), 100.0); // Unchanged
        assert_eq!(forces[1].norm(), 500.0); // Capped
        assert_eq!(forces[2].norm(), 50.0); // Unchanged
        assert_eq!(force_cap.capped_count(), 1);
    }

    #[test]
    fn test_apply_preserves_direction() {
        let force = Vector3D::new(300.0, 400.0, 0.0); // Magnitude: 500
        let force_cap = ForceCap::new(Some(250.0));

        let capped = force_cap.apply_single(&force, 0);

        // Direction should be preserved
        let original_dir = force.normalized();
        let capped_dir = capped.normalized();

        assert!((original_dir - capped_dir).norm() < 1e-10);
        // Magnitude should be capped
        assert_eq!(capped.norm(), 250.0);
    }

    #[test]
    fn test_apply_single() {
        let force = Vector3D::new(0.0, 1000.0, 0.0);
        let force_cap = ForceCap::new(Some(500.0));

        let capped = force_cap.apply_single(&force, 0);
        assert_eq!(capped.norm(), 500.0);
        assert_eq!(force_cap.capped_count(), 1);
    }

    #[test]
    fn test_reset_counter() {
        let mut forces = vec![
            Vector3D::new(1000.0, 0.0, 0.0),
            Vector3D::new(2000.0, 0.0, 0.0),
        ];

        let force_cap = ForceCap::new(Some(500.0));
        force_cap.apply(&mut forces);

        assert_eq!(force_cap.capped_count(), 2);
        force_cap.reset_counter();
        assert_eq!(force_cap.capped_count(), 0);
    }

    #[test]
    fn test_set_max_force() {
        let mut force_cap = ForceCap::new(Some(500.0));
        assert_eq!(force_cap.get_max_force(), Some(500.0));

        force_cap.set_max_force(None);
        assert_eq!(force_cap.get_max_force(), None);
        assert!(!force_cap.is_enabled());

        force_cap.set_max_force(Some(1000.0));
        assert_eq!(force_cap.get_max_force(), Some(1000.0));
        assert!(force_cap.is_enabled());
    }

    #[test]
    fn test_warning_threshold() {
        let force_cap = ForceCap::with_warning_threshold(Some(500.0), 0.8);
        assert_eq!(force_cap.get_warning_threshold(), 0.8);
    }

    #[test]
    #[should_panic(expected = "Warning threshold must be between 0.0 and 1.0")]
    fn test_invalid_warning_threshold() {
        let _ = ForceCap::with_warning_threshold(Some(500.0), 1.5);
    }

    #[test]
    fn test_no_effect_on_normal_forces() {
        let mut forces = vec![
            Vector3D::new(10.0, 0.0, 0.0),
            Vector3D::new(0.0, 20.0, 0.0),
            Vector3D::new(0.0, 0.0, 30.0),
        ];

        let force_cap = ForceCap::new(Some(1_000_000.0)); // Very high cap
        let forces_original = forces.clone();

        force_cap.apply(&mut forces);

        // Forces should be unchanged
        for (f_orig, f_capped) in forces_original.iter().zip(forces.iter()) {
            assert_eq!(f_orig, f_capped);
        }
        assert_eq!(force_cap.capped_count(), 0);
    }
}
