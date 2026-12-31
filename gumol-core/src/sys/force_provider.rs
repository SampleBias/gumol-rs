// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Trait and error type for pluggable force computation (e.g. GPU acceleration).

use std::fmt;

use crate::{Matrix3, System, UnitCell, Vector3D};

/// Plain-data rigid 3-site water constraint descriptor for device offload.
#[derive(Clone, Copy, Debug)]
pub struct WaterConstraintDesc {
    /// Oxygen atom index.
    pub oxygen: u32,
    /// First hydrogen atom index.
    pub hydrogen_a: u32,
    /// Second hydrogen atom index.
    pub hydrogen_b: u32,
    /// Target O–H bond length in Å.
    pub oxygen_hydrogen: f64,
    /// Target H–H separation in Å.
    pub hydrogen_hydrogen: f64,
    /// Inverse oxygen mass (`1 / m_O`).
    pub inv_mass_oxygen: f64,
    /// Inverse hydrogen mass (`1 / m_H`).
    pub inv_mass_hydrogen: f64,
}

/// Plain-data distance constraint inside a disjoint SHAKE/RATTLE cluster.
#[derive(Clone, Copy, Debug)]
pub struct BondConstraintDesc {
    /// First atom index.
    pub i: u32,
    /// Second atom index.
    pub j: u32,
    /// Target bond length in Å.
    pub distance: f64,
    /// Inverse mass of atom `i`.
    pub inv_mass_i: f64,
    /// Inverse mass of atom `j`.
    pub inv_mass_j: f64,
}

/// Flat CSR description of disjoint constraint clusters for device offload.
///
/// Every rigid water and every bond cluster `cluster_offsets[c]..cluster_offsets[c + 1]`
/// touches a disjoint set of atoms so each cluster can execute independently in parallel.
#[derive(Clone, Debug)]
pub struct ConstraintTopologyDesc {
    /// Topology revision at construction time (for device cache keying).
    pub topology_revision: u64,
    /// Total atom count of the system.
    pub natoms: usize,
    /// Disjoint rigid 3-site waters solved via SETTLE/RATTLE.
    pub waters: Vec<WaterConstraintDesc>,
    /// Disjoint non-water distance constraints grouped by connected component.
    pub bonds: Vec<BondConstraintDesc>,
    /// Exclusive prefix offsets into `bonds` delimiting each independent cluster.
    pub cluster_offsets: Vec<u32>,
}

/// Per-step diagnostics returned by [`ForceProvider::gpu_resident_nvt_step`].
#[derive(Clone, Copy, Debug)]
pub struct GpuResidentStepOutput {
    /// Post-thermostat kinetic energy computed deterministically on the device.
    pub kinetic_energy: f64,
    /// Maximum relative distance error after position constraint projection (0.0 if unconstrained).
    pub max_constraint_rel_err: f64,
    /// Number of constrained distances audited (0 if unconstrained).
    pub constraint_distances: usize,
}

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

    /// Fallibly compute forces and the full atomic virial tensor in a single
    /// device pass when supported. Returns `Ok(Some(virial))` when the provider
    /// populated `forces` and computed the full `AtomicVirial`, or `Ok(None)`
    /// to leave `forces` untouched and let callers use the regular path.
    fn try_forces_and_virial_into(
        &self,
        _system: &System,
        _forces: &mut Vec<Vector3D>,
    ) -> Result<Option<Matrix3>, ForceError> {
        Ok(None)
    }

    /// Whether this provider builds and maintains its own neighbor list (for example
    /// on a GPU) so [`System::update_neighbor_list`] can defer host rebuilds until a
    /// CPU consumer needs host pairs.
    fn manages_own_neighbor_list(&self) -> bool {
        false
    }

    /// Optional device-accelerated position projection (SETTLE + SHAKE) with
    /// post-projection relative distance audit against `monitor_tol`.
    ///
    /// Returns `Ok(Some(max_rel_err))` when executed on the device, or `Ok(None)`
    /// to delegate to the CPU solver (including rare non-convergence fallbacks).
    #[allow(clippy::too_many_arguments)]
    fn constrain_positions(
        &self,
        _topology: &ConstraintTopologyDesc,
        _cell: &UnitCell,
        _previous_cell: &UnitCell,
        _previous_positions: &[Vector3D],
        _positions: &mut [Vector3D],
        _shake_tol: f64,
        _monitor_tol: f64,
    ) -> Result<Option<f64>, ForceError> {
        Ok(None)
    }

    /// Optional device-accelerated velocity projection (RATTLE).
    ///
    /// Returns `Ok(Some(()))` when executed on the device, or `Ok(None)` to
    /// delegate to the CPU solver.
    fn constrain_velocities(
        &self,
        _topology: &ConstraintTopologyDesc,
        _cell: &UnitCell,
        _positions: &[Vector3D],
        _velocities: &mut [Vector3D],
        _radial_tol: f64,
    ) -> Result<Option<()>, ForceError> {
        Ok(None)
    }

    /// Optional device-accelerated constraint geometry monitor.
    ///
    /// Returns `Ok(Some(max_rel_err))` when all distances are finite and within
    /// `monitor_tol`, or `Ok(None)` to fall back to the CPU monitor (including
    /// when a violation requires exact per-bond CPU diagnostics).
    fn monitor_constraints(
        &self,
        _topology: &ConstraintTopologyDesc,
        _cell: &UnitCell,
        _positions: &[Vector3D],
        _monitor_tol: f64,
    ) -> Result<Option<f64>, ForceError> {
        Ok(None)
    }

    /// Optional GPU-resident fixed-cell NVT velocity-Verlet + constraint +
    /// velocity-rescaling thermostat step.
    ///
    /// Keeps positions, velocities, accelerations, and forces on the device
    /// across steps to eliminate per-step PCIe round-trips. Host arrays are
    /// synchronized back only when `sync_host_positions_velocities` or
    /// `sync_host_accelerations` is true. Returns `Ok(None)` to fall back cleanly
    /// to the standard host-coordinated step (leaving host state valid).
    #[allow(clippy::too_many_arguments)]
    fn gpu_resident_nvt_step(
        &self,
        _system: &mut System,
        _owner_id: u64,
        _accelerations: &mut Vec<Vector3D>,
        _dt: f64,
        _constraints: Option<(&ConstraintTopologyDesc, f64, f64, f64)>,
        _thermostat_scale: &mut dyn FnMut(f64) -> f64,
        _sync_host_positions_velocities: bool,
        _sync_host_accelerations: bool,
    ) -> Result<Option<GpuResidentStepOutput>, ForceError> {
        Ok(None)
    }

    /// Invalidate any device-resident integrator cache after host-side state
    /// mutations (e.g., setup, checkpoint restore, or cell changes).
    fn invalidate_resident_state(&self) {}
}
