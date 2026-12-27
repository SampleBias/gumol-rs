// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Trait and error type for pluggable force computation (e.g. GPU acceleration).

use std::fmt;

use crate::{System, Vector3D};

/// Typed failure returned by a [`ForceProvider`] when force evaluation cannot complete.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ForceError {
    /// Strict GPU mode required device pair forces, but the pair path fell back or failed.
    GpuFallback {
        /// Diagnostic reason reported by the GPU provider.
        reason: String,
    },
    /// Strict GPU mode required device real-space Coulomb forces, but the Coulomb path fell back or failed.
    GpuCoulombFallback {
        /// Diagnostic reason reported by the GPU Coulomb path.
        reason: String,
    },
    /// Another force-provider failure.
    Provider(String),
}

impl fmt::Display for ForceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ForceError::GpuFallback { reason } => {
                write!(f, "GPU required but force computation fell back: {reason}")
            }
            ForceError::GpuCoulombFallback { reason } => {
                write!(f, "GPU required but Coulomb computation failed: {reason}")
            }
            ForceError::Provider(reason) => write!(f, "force provider error: {reason}"),
        }
    }
}

impl std::error::Error for ForceError {}

/// Provider for force computation, allowing GPU or other accelerators to
/// override the default CPU path.
///
/// When set on a [`System`], [`System::forces`] and [`System::try_forces_into`]
/// use this provider instead of the default CPU implementation.
pub trait ForceProvider: Send + Sync {
    /// Compute forces for the system.
    ///
    /// The implementation may use GPU acceleration when the system is
    /// compatible, and fall back to CPU otherwise.
    fn forces(&self, system: &System) -> Vec<Vector3D>;

    /// Compute forces into reusable caller-owned storage. Existing providers
    /// remain compatible through this default implementation.
    fn forces_into(&self, system: &System, forces: &mut Vec<Vector3D>) {
        *forces = self.forces(system);
    }

    /// Fallibly compute forces into reusable caller-owned storage.
    ///
    /// Providers with strict execution requirements should override this method
    /// to return a typed [`ForceError`] rather than panicking.
    fn try_forces_into(
        &self,
        system: &System,
        forces: &mut Vec<Vector3D>,
    ) -> Result<(), ForceError> {
        self.forces_into(system, forces);
        Ok(())
    }

    /// Whether this provider builds and maintains its own neighbor list (for example
    /// on a GPU) so [`System::update_neighbor_list`] can defer host rebuilds until a
    /// CPU consumer needs host pairs.
    fn manages_own_neighbor_list(&self) -> bool {
        false
    }
}
