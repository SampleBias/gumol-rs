// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! GPU acceleration for Gumol molecular simulation using CUDA.
//!
//! This module provides GPU-accelerated **pair force** computation for compatible
//! systems, with automatic fallback to CPU for incompatible systems.
//!
//! ## Scope
//!
//! The GPU path handles homogeneous Lennard-Jones and generalized multi-species
//! pair potentials. Bonded terms (bonds, angles, dihedrals), Coulomb
//! electrostatics, and global potentials are computed on the CPU inside
//! [`GpuForceProvider`]. Systems with Coulomb enabled still use the GPU for
//! pair forces when compatible; see [`dispatcher::check_gpu_compatibility`].
//!
//! ## Force capping
//!
//! Force capping is applied on the **host** after GPU pair forces are merged
//! with CPU bonded/electrostatic contributions ([`apply_force_capping`] in
//! [`GpuForceProvider::forces`]). In-kernel capping is not implemented: the
//! host path matches the CPU [`Forces`] compute kernel and keeps a single
//! capping implementation. Wrapping with `ForceProviderWithCap` from
//! `gumol-core` remains supported for custom providers.
//!
//! ## Performance
//!
//! Enable neighbor lists for systems with more than 500 atoms
//! (`system.enable_neighbor_list()`). Below the profile's
//! [`GpuProfile::min_atoms_for_gpu`] threshold the GPU path is skipped.

use gumol_core::{System, Vector3D};
use std::sync::{Arc, Mutex};

use cudarc::driver::{CudaSlice, DeviceSlice};

pub mod dispatcher;
pub mod kernels;
pub mod memory;
pub mod profile;

pub use dispatcher::{check_gpu_compatibility, GpuCompatibility};
pub use memory::{GpuSystemState, NeighborListParams};
pub use profile::{GpuProfile, GpuProfileBuilder};

use gumol_core::sys::compute::{Compute, Forces};

/// Persistent GPU buffers reused across force computations.
///
/// Keeping device allocations alive between MD steps avoids reallocating and
/// re-uploading the entire system state (positions, forces, static type and
/// parameter tables) every step. Only the data that actually changed (the
/// positions, and the cell list on a rebuild) is transferred each step.
struct PersistentState {
    /// Device-resident positions/forces and neighbor-list buffers.
    state: GpuSystemState,
    /// Cached per-atom type indices (constant for a given system).
    atom_types: Option<CudaSlice<i32>>,
    /// Cached pair parameter table (constant for a given system).
    pair_params: Option<CudaSlice<f64>>,
}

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
    /// PTX compilation failed (often NVRTC arch mismatch or missing CUDA toolkit)
    KernelCompilationFailed { arch: String, detail: String },
    /// CUDA driver error
    Driver(String),
}

impl GpuError {
    fn from_device_init(err: cudarc::driver::DriverError) -> Self {
        let msg = err.to_string();
        if msg.contains("No CUDA devices")
            || msg.contains("no CUDA-capable device")
            || msg.contains("CUDA driver version is insufficient")
        {
            GpuError::NoDeviceAvailable
        } else {
            GpuError::Driver(format!(
                "failed to open CUDA device 0: {msg}. \
                 Ensure the NVIDIA driver is installed and a GPU is visible (check `nvidia-smi`)"
            ))
        }
    }
}

impl std::fmt::Display for GpuError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            GpuError::NoDeviceAvailable => write!(
                f,
                "No CUDA device available. Install an NVIDIA driver and CUDA runtime, \
                 then verify with `nvidia-smi`"
            ),
            GpuError::DeviceNotSupported => write!(f, "Device not supported"),
            GpuError::MemoryAllocationFailed => write!(
                f,
                "GPU memory allocation failed (system may exceed profile max_atoms or VRAM)"
            ),
            GpuError::KernelLaunchFailed => {
                write!(f, "Kernel launch failed (grid/block configuration or driver error)")
            }
            GpuError::KernelCompilationFailed { arch, detail } => write!(
                f,
                "PTX compilation failed for NVRTC target `{arch}`: {detail}. \
                 Try a profile matching your GPU compute capability \
                 (see GpuProfile::from_compute_capability or GpuProfile::from_name)"
            ),
            GpuError::Driver(s) => write!(f, "{s}"),
        }
    }
}

impl std::error::Error for GpuError {}

/// Main GPU accelerator for Gumol
pub struct GpuAccelerator {
    device: Arc<cudarc::driver::CudaDevice>,
    profile: GpuProfile,
    /// Persistent device buffers reused across calls. Guarded by a mutex so
    /// the accelerator stays `Sync` for use behind a shared [`GpuForceProvider`].
    persistent: Mutex<Option<PersistentState>>,
}

impl GpuAccelerator {
    /// Create a new GPU accelerator with default (GTX 1050) profile
    pub fn new() -> Result<Self, GpuError> {
        Self::with_profile(GpuProfile::default())
    }

    /// Create a new GPU accelerator with the specified profile
    pub fn with_profile(profile: GpuProfile) -> Result<Self, GpuError> {
        let device = cudarc::driver::CudaDevice::new(0).map_err(GpuError::from_device_init)?;

        Ok(GpuAccelerator {
            device,
            profile,
            persistent: Mutex::new(None),
        })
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

        // Reuse the persistent device buffers across steps: only positions
        // (and, on a rebuild, the cell list) are transferred each step.
        let mut guard = self.persistent.lock().expect("GPU state mutex poisoned");
        let needs_alloc = guard.as_ref().map_or(true, |p| !p.state.matches_size(n_atoms));
        if needs_alloc {
            let state = GpuSystemState::upload(&self.device, &positions, cell_lengths)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            *guard = Some(PersistentState {
                state,
                atom_types: None,
                pair_params: None,
            });
        } else {
            let p = guard.as_mut().unwrap();
            p.state
                .update_positions(&self.device, &positions)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            p.state
                .update_cell_lengths(&self.device, cell_lengths)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
        }
        let persistent = guard.as_mut().unwrap();

        if compat.use_generalized_kernel {
            return self.compute_general_pair_forces(
                persistent,
                system,
                &compat,
                cell_lengths,
                n_atoms,
            );
        }

        if compat.use_neighbor_list && system.neighbor_list().is_some() {
            self.compute_lj_forces_neighbor(persistent, system, &compat, cell_lengths)
        } else {
            self.compute_lj_forces_naive(persistent, &compat, cell_lengths, n_atoms)
        }
    }

    /// Compute pair forces using the legacy naive O(N^2) LJ kernel.
    fn compute_lj_forces_naive(
        &self,
        persistent: &mut PersistentState,
        compat: &GpuCompatibility,
        cell_lengths: [f64; 3],
        n_atoms: usize,
    ) -> Result<Option<Vec<Vector3D>>, GpuError> {
        let state = &mut persistent.state;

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
        persistent: &mut PersistentState,
        system: &System,
        compat: &GpuCompatibility,
        cell_lengths: [f64; 3],
    ) -> Result<Option<Vec<Vector3D>>, GpuError> {
        let n_atoms = system.size();
        let neighbor_list = system.neighbor_list().unwrap();

        // Push the (small) cell-list arrays, reusing existing allocations.
        let params = NeighborListParams {
            cell_head: neighbor_list.head().to_vec(),
            next: neighbor_list.next().to_vec(),
            ncells: neighbor_list.ncells(),
            cell_size: neighbor_list.cell_size(),
        };
        persistent
            .state
            .refresh_neighbor_list(&self.device, cell_lengths, &params)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        let state = &mut persistent.state;
        if let (Some(cp), Some(ch), Some(cn)) = (
            state.neighbor_cell_params.as_ref(),
            state.neighbor_cell_head.as_ref(),
            state.neighbor_next.as_ref(),
        ) {
            // Reborrow positions/forces separately from the neighbor buffers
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
            return self.compute_lj_forces_naive(persistent, compat, cell_lengths, n_atoms);
        }

        self.device.synchronize().map_err(|e| GpuError::Driver(e.to_string()))?;
        let forces = persistent
            .state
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
        persistent: &mut PersistentState,
        system: &System,
        compat: &GpuCompatibility,
        cell_lengths: [f64; 3],
        n_atoms: usize,
    ) -> Result<Option<Vec<Vector3D>>, GpuError> {
        // Upload the static type/parameter tables once and reuse them.
        if persistent
            .atom_types
            .as_ref()
            .map_or(true, |b| b.len() != compat.atom_types.len())
        {
            persistent.atom_types = Some(
                self.device
                    .htod_sync_copy(&compat.atom_types)
                    .map_err(|e| GpuError::Driver(e.to_string()))?,
            );
        }
        if persistent
            .pair_params
            .as_ref()
            .map_or(true, |b| b.len() != compat.pair_params_table.len())
        {
            persistent.pair_params = Some(
                self.device
                    .htod_sync_copy(&compat.pair_params_table)
                    .map_err(|e| GpuError::Driver(e.to_string()))?,
            );
        }

        let use_neighbor = compat.use_neighbor_list && system.neighbor_list().is_some();
        if use_neighbor {
            let neighbor_list = system.neighbor_list().unwrap();
            let params = NeighborListParams {
                cell_head: neighbor_list.head().to_vec(),
                next: neighbor_list.next().to_vec(),
                ncells: neighbor_list.ncells(),
                cell_size: neighbor_list.cell_size(),
            };
            persistent
                .state
                .refresh_neighbor_list(&self.device, cell_lengths, &params)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
        }

        let atom_types_dev = persistent.atom_types.as_ref().unwrap();
        let pair_params_dev = persistent.pair_params.as_ref().unwrap();
        let state = &mut persistent.state;

        if use_neighbor {
            if let (Some(cp), Some(ch), Some(cn)) = (
                state.neighbor_cell_params.as_ref(),
                state.neighbor_cell_head.as_ref(),
                state.neighbor_next.as_ref(),
            ) {
                kernels::launch_general_forces_neighbor(
                    &self.device,
                    &self.profile,
                    &state.positions,
                    atom_types_dev,
                    &mut state.forces,
                    pair_params_dev,
                    n_atoms,
                    compat.n_types,
                    cp,
                    ch,
                    cn,
                    state.neighbor_ncells_total,
                )?;
            }
        } else {
            kernels::launch_general_forces_tiled(
                &self.device,
                &self.profile,
                &state.positions,
                atom_types_dev,
                &mut state.forces,
                pair_params_dev,
                cell_lengths[0],
                cell_lengths[1],
                cell_lengths[2],
                n_atoms,
                compat.n_types,
            )?;
        }

        self.device.synchronize().map_err(|e| GpuError::Driver(e.to_string()))?;
        let forces = persistent
            .state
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
                // The GPU kernels compute raw pair forces for every pair
                // within the cutoff, ignoring the 1-2/1-3/1-4 exclusions and
                // scaling that the CPU path applies via pair restrictions.
                // Correct for that here so the GPU and CPU force fields match.
                correct_intramolecular_exclusions(system, &mut forces);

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

                // Apply the same force capping the CPU path applies, so a
                // capped system behaves identically on GPU.
                apply_force_capping(system, &mut forces);

                forces
            }
            _ => Forces.compute(system),
        }
    }
}

/// Correct GPU pair forces for intramolecular exclusions and scaling.
///
/// The GPU kernels treat every pair within the cutoff with the full,
/// unrestricted pair force. The CPU force field instead applies the pair
/// restriction (`info.scaling`, `info.excluded`) for intramolecular pairs
/// (1-2, 1-3, 1-4, ...). For each such pair we replace the GPU's full-force
/// contribution with the correctly restricted one.
fn correct_intramolecular_exclusions(system: &System, forces: &mut [Vector3D]) {
    for molecule in system.molecules() {
        let indexes: Vec<usize> = molecule.indexes().collect();
        for (a, &i) in indexes.iter().enumerate() {
            for &j in &indexes[(a + 1)..] {
                let path = system.bond_path(i, j);
                if let Some(potential) = system.pair_potential(i, j) {
                    let info = potential.restriction().information(path);
                    // No restriction => GPU already matches the CPU path
                    if !info.excluded && (info.scaling - 1.0).abs() < 1e-12 {
                        continue;
                    }
                    let d = system.nearest_image(i, j);
                    let r = d.norm();
                    if r < 1e-10 || r >= potential.cutoff() {
                        continue;
                    }
                    // Force the GPU applied (full, scaling = 1)
                    let full = potential.force(r) / r * d;
                    // Force the CPU path would apply
                    let corrected = if info.excluded {
                        Vector3D::zero()
                    } else {
                        info.scaling * full
                    };
                    let delta = corrected - full;
                    forces[i] += delta;
                    forces[j] -= delta;
                }
            }
        }
    }
}

/// Apply force capping consistent with the CPU `Forces` implementation.
fn apply_force_capping(system: &System, forces: &mut [Vector3D]) {
    let (enabled, max_force) = system.force_capping_config();
    if !enabled {
        return;
    }
    for force in forces.iter_mut() {
        let magnitude = force.norm();
        if magnitude > max_force {
            *force *= max_force / magnitude;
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
