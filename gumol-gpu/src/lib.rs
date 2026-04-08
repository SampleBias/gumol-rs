// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! GPU acceleration for Gumol molecular simulation using CUDA.
//!
//! This module provides GPU-accelerated force computation for compatible
//! systems, with automatic fallback to CPU for incompatible systems.

use gumol_core::{System, Vector3D};
use std::sync::Arc;

pub mod dispatcher;
pub mod kernels;
pub mod memory;
pub mod profile;

pub use dispatcher::{check_gpu_compatibility, GpuCompatibility};
pub use memory::{GpuSystemState, NeighborListParams};
pub use profile::{GpuProfile, GpuProfileBuilder};

use gumol_core::sys::compute::{Compute, Forces};

/// Error type for GPU operations
#[derive(Debug)]
pub enum GpuError {
    /// No CUDA device available
    NoDeviceAvailable,
    /// Device does not meet requirements
    DeviceNotSupported,
    /// GPU memory allocation failed
    MemoryAllocationFailed,
    /// Kernel launch failed
    KernelLaunchFailed,
    /// PTX compilation failed
    KernelCompilationFailed(String),
    /// CUDA driver error
    Driver(String),
}

impl std::fmt::Display for GpuError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            GpuError::NoDeviceAvailable => write!(f, "No CUDA device available"),
            GpuError::DeviceNotSupported => write!(f, "Device not supported"),
            GpuError::MemoryAllocationFailed => write!(f, "GPU memory allocation failed"),
            GpuError::KernelLaunchFailed => write!(f, "Kernel launch failed"),
            GpuError::KernelCompilationFailed(s) => write!(f, "Kernel compilation failed: {s}"),
            GpuError::Driver(s) => write!(f, "CUDA driver error: {s}"),
        }
    }
}

impl std::error::Error for GpuError {}

/// Main GPU accelerator for Gumol
pub struct GpuAccelerator {
    device: Arc<cudarc::driver::CudaDevice>,
    profile: GpuProfile,
}

impl GpuAccelerator {
    /// Create a new GPU accelerator with default (GTX 1050) profile
    pub fn new() -> Result<Self, GpuError> {
        Self::with_profile(GpuProfile::default())
    }

    /// Create a new GPU accelerator with the specified profile
    pub fn with_profile(profile: GpuProfile) -> Result<Self, GpuError> {
        let device =
            cudarc::driver::CudaDevice::new(0).map_err(|e| GpuError::Driver(e.to_string()))?;

        Ok(GpuAccelerator { device, profile })
    }

    /// Check if GPU acceleration is available on this system
    pub fn is_available() -> bool {
        cudarc::driver::CudaDevice::new(0).is_ok()
    }

    /// Get device information
    pub fn device_info(&self) -> String {
        format!("CUDA device: ordinal {}", self.device.ordinal())
    }

    /// Get the GPU profile
    pub fn profile(&self) -> &GpuProfile {
        &self.profile
    }

    /// Set the GPU profile (e.g. when upgrading to a different GPU)
    pub fn set_profile(&mut self, profile: GpuProfile) {
        self.profile = profile;
    }

    /// Compute pair forces on GPU for a compatible system.
    ///
    /// Returns `Ok(Some(forces))` if GPU path was used, `Ok(None)` if system
    /// is not GPU-compatible (caller should use CPU), or `Err` on GPU failure.
    ///
    /// Automatically selects the optimal kernel:
    /// - Legacy LJ kernel for homogeneous Lennard-Jones systems (fastest)
    /// - Generalized kernel with shared memory tiling for mixed-potential systems
    ///   (ZBL, spline, multi-species)
    pub fn compute_pair_forces(&self, system: &System) -> Result<Option<Vec<Vector3D>>, GpuError> {
        let compat = check_gpu_compatibility(system, &self.profile);
        if !compat.compatible {
            return Ok(None);
        }

        let n_atoms = system.size();
        let positions: Vec<Vector3D> = system.particles().position.to_vec();
        let lengths = system.cell.lengths();
        let cell_lengths = [lengths[0], lengths[1], lengths[2]];

        if compat.use_generalized_kernel {
            return self.compute_general_pair_forces(
                system,
                &compat,
                &positions,
                cell_lengths,
                n_atoms,
            );
        }

        if compat.use_neighbor_list && system.neighbor_list().is_some() {
            self.compute_lj_forces_neighbor(system, &compat, &positions, cell_lengths)
        } else {
            self.compute_lj_forces_naive(&compat, &positions, cell_lengths, n_atoms)
        }
    }

    /// Compute pair forces using the legacy naive O(N^2) LJ kernel.
    fn compute_lj_forces_naive(
        &self,
        compat: &GpuCompatibility,
        positions: &[Vector3D],
        cell_lengths: [f64; 3],
        n_atoms: usize,
    ) -> Result<Option<Vec<Vector3D>>, GpuError> {
        let mut state = GpuSystemState::upload(&self.device, positions, cell_lengths)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        kernels::launch_lj_forces(
            &self.device,
            &self.profile,
            &state.positions,
            &mut state.forces,
            compat.sigma,
            compat.epsilon,
            compat.cutoff,
            cell_lengths[0],
            cell_lengths[1],
            cell_lengths[2],
            n_atoms,
        )?;

        self.device.synchronize().map_err(|e| GpuError::Driver(e.to_string()))?;
        let forces = state
            .download_forces(&self.device)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        Ok(Some(forces))
    }

    /// Compute pair forces using the legacy O(N) LJ neighbor-list kernel.
    fn compute_lj_forces_neighbor(
        &self,
        system: &System,
        compat: &GpuCompatibility,
        positions: &[Vector3D],
        cell_lengths: [f64; 3],
    ) -> Result<Option<Vec<Vector3D>>, GpuError> {
        let n_atoms = system.size();
        let neighbor_list = system.neighbor_list().unwrap();

        let neighbor_params = Some(NeighborListParams {
            cell_head: neighbor_list.head().to_vec(),
            next: neighbor_list.next().to_vec(),
            ncells: neighbor_list.ncells(),
            cell_size: neighbor_list.cell_size(),
        });

        let mut state = GpuSystemState::upload_with_neighbor_list(
            &self.device,
            positions,
            cell_lengths,
            neighbor_params,
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        if let (Some(cp), Some(ch), Some(cn)) =
            (&state.neighbor_cell_params, &state.neighbor_cell_head, &state.neighbor_next)
        {
            kernels::launch_lj_forces_neighbor(
                &self.device,
                &self.profile,
                &state.positions,
                &mut state.forces,
                cp,
                ch,
                cn,
                compat.sigma,
                compat.epsilon,
                compat.cutoff,
                n_atoms,
                state.neighbor_ncells_total,
            )?;
        } else {
            return self.compute_lj_forces_naive(compat, positions, cell_lengths, n_atoms);
        }

        self.device.synchronize().map_err(|e| GpuError::Driver(e.to_string()))?;
        let forces = state
            .download_forces(&self.device)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        Ok(Some(forces))
    }

    /// Compute pair forces using the generalized multi-potential kernel.
    ///
    /// Supports LJ, ZBL, and ZBL-LJ spline potentials with per-pair-type
    /// parameters. Uses shared memory tiling for the O(N^2) path, and
    /// per-dimension cell indexing for the neighbor-list path.
    fn compute_general_pair_forces(
        &self,
        system: &System,
        compat: &GpuCompatibility,
        positions: &[Vector3D],
        cell_lengths: [f64; 3],
        n_atoms: usize,
    ) -> Result<Option<Vec<Vector3D>>, GpuError> {
        let mut state = GpuSystemState::upload(&self.device, positions, cell_lengths)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        let atom_types_dev = self
            .device
            .htod_sync_copy(&compat.atom_types)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let pair_params_dev = self
            .device
            .htod_sync_copy(&compat.pair_params_table)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        if compat.use_neighbor_list && system.neighbor_list().is_some() {
            let neighbor_list = system.neighbor_list().unwrap();
            let ncells = neighbor_list.ncells();

            // Generalized kernel uses per-dimension cell counts
            let cell_params_vec: Vec<f64> = vec![
                cell_lengths[0],
                cell_lengths[1],
                cell_lengths[2],
                neighbor_list.cell_size(),
                ncells[0] as f64,
                ncells[1] as f64,
                ncells[2] as f64,
            ];
            let cell_params_dev = self
                .device
                .htod_sync_copy(&cell_params_vec)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            let cell_head_dev = self
                .device
                .htod_sync_copy(neighbor_list.head())
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            let cell_next_dev = self
                .device
                .htod_sync_copy(neighbor_list.next())
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            let ncells_total = ncells[0] * ncells[1] * ncells[2];

            kernels::launch_general_forces_neighbor(
                &self.device,
                &self.profile,
                &state.positions,
                &atom_types_dev,
                &mut state.forces,
                &pair_params_dev,
                n_atoms,
                compat.n_types,
                &cell_params_dev,
                &cell_head_dev,
                &cell_next_dev,
                ncells_total,
            )?;
        } else {
            kernels::launch_general_forces_tiled(
                &self.device,
                &self.profile,
                &state.positions,
                &atom_types_dev,
                &mut state.forces,
                &pair_params_dev,
                cell_lengths[0],
                cell_lengths[1],
                cell_lengths[2],
                n_atoms,
                compat.n_types,
            )?;
        }

        self.device.synchronize().map_err(|e| GpuError::Driver(e.to_string()))?;
        let forces = state
            .download_forces(&self.device)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        Ok(Some(forces))
    }
}

impl Default for GpuAccelerator {
    fn default() -> Self {
        Self::new().expect("GPU not available")
    }
}

/// Force provider that uses GPU when possible, falls back to CPU otherwise.
///
/// Use with [`System::set_force_provider`] to enable GPU acceleration:
/// ```ignore
/// let accelerator = GpuAccelerator::with_profile(GpuProfile::gtx_1050())?;
/// system.set_force_provider(std::sync::Arc::new(GpuForceProvider::new(accelerator)));
/// ```
///
/// Note: For best performance with large systems (>500 atoms), enable neighbor lists:
/// ```ignore
/// system.enable_neighbor_list();
/// system.set_force_provider(std::sync::Arc::new(GpuForceProvider::new(accelerator)));
/// ```
pub struct GpuForceProvider {
    accelerator: GpuAccelerator,
}

impl GpuForceProvider {
    /// Create a new GPU force provider
    pub fn new(accelerator: GpuAccelerator) -> Self {
        Self { accelerator }
    }

    /// Get the accelerator (e.g. to change profile for a different GPU)
    pub fn accelerator(&self) -> &GpuAccelerator {
        &self.accelerator
    }

    /// Get mutable accelerator
    pub fn accelerator_mut(&mut self) -> &mut GpuAccelerator {
        &mut self.accelerator
    }
}

impl gumol_core::ForceProvider for GpuForceProvider {
    fn forces(&self, system: &System) -> Vec<Vector3D> {
        match self.accelerator.compute_pair_forces(system) {
            Ok(Some(mut forces)) => {
                // GPU only computed pair forces. We must add bonded, angle,
                // dihedral, Coulomb, and global contributions on CPU.
                for molecule in system.molecules() {
                    for bond in molecule.bonds() {
                        let (i, j) = (bond.i(), bond.j());
                        let d = system.nearest_image(i, j);
                        let dn = d.normalized();
                        let r = d.norm();
                        if let Some(potential) = system.bond_potential(i, j) {
                            let force = potential.force(r) * dn;
                            forces[i] += force;
                            forces[j] -= force;
                        }
                    }

                    for angle in molecule.angles() {
                        let (i, j, k) = (angle.i(), angle.j(), angle.k());
                        let (theta, d1, d2, d3) = system.angle_and_derivatives(i, j, k);
                        if let Some(potential) = system.angle_potential(i, j, k) {
                            let force = potential.force(theta);
                            forces[i] += force * d1;
                            forces[j] += force * d2;
                            forces[k] += force * d3;
                        }
                    }

                    for dihedral in molecule.dihedrals() {
                        let (i, j, k, m) = (dihedral.i(), dihedral.j(), dihedral.k(), dihedral.m());
                        let (phi, d1, d2, d3, d4) = system.dihedral_and_derivatives(i, j, k, m);
                        if let Some(potential) = system.dihedral_potential(i, j, k, m) {
                            let force = potential.force(phi);
                            forces[i] += force * d1;
                            forces[j] += force * d2;
                            forces[k] += force * d3;
                            forces[m] += force * d4;
                        }
                    }
                }

                if let Some(coulomb) = system.coulomb_potential() {
                    coulomb.forces(system, &mut forces);
                }

                for global in system.global_potentials() {
                    global.forces(system, &mut forces);
                }

                forces
            }
            _ => Forces.compute(system),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gpu_availability() {
        // This test will fail on systems without NVIDIA GPUs
        // It's okay to skip it in CI
        if GpuAccelerator::is_available() {
            let accel = GpuAccelerator::new().unwrap();
            let info = accel.device_info();
            assert!(!info.is_empty());
        }
    }
}
