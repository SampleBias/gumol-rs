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
//! pair potentials, plus Wolf and Ewald/PME real-space Coulomb (and optional
//! FP64 GPU SPME via `libcufft`) on orthorhombic, triclinic, and infinite cells.
//! Bonded terms, global potentials, and force capping stay on the CPU inside
//! [`GpuForceProvider`]. See [`dispatcher::check_gpu_compatibility`] for the
//! pair path and [`coulomb_gpu_compatible`] for the Coulomb path.
//!
//! ## Force capping
//!
//! Force capping is applied on the **host** after GPU pair forces are merged
//! with CPU bonded/electrostatic contributions ([`Forces::apply_force_capping`] in
//! [`GpuForceProvider::forces`]). In-kernel capping is not implemented: the
//! host path matches the CPU [`Forces`] compute kernel and keeps a single
//! capping implementation. Wrapping with `ForceProviderWithCap` from
//! `gumol-core` remains supported for custom providers.
//!
//! ## Performance
//!
//! Enable neighbor lists for nontrivial systems
//! (`system.enable_neighbor_list()`). Below the profile's
//! [`GpuProfile::min_atoms_for_gpu`] threshold the GPU path is skipped.

use gumol_core::{CellShape, ParticleKind};
use gumol_core::{System, Vector3D};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

use cudarc::driver::{CudaSlice, DeviceSlice};

mod bonded;
mod constraints;
pub mod coulomb;
pub mod dispatcher;
pub mod kernels;
pub mod memory;
mod neighbors;
mod pme_gpu;
pub mod profile;

pub use coulomb::{coulomb_gpu_compatible, CoulombDeviceOutput};
pub use dispatcher::{check_gpu_compatibility, GpuCompatibility};
pub use memory::{GpuSystemState, NeighborListParams};
pub use profile::{GpuProfile, GpuProfileBuilder};

use gumol_core::sys::{compute::Forces, NeighborList};

/// Persistent GPU buffers reused across force computations.
///
/// Keeping device allocations alive between MD steps avoids reallocating and
/// re-uploading the entire system state (positions, forces, static type and
/// parameter tables) every step. Only the data that actually changed (the
/// positions, and the cell list on a rebuild) is transferred each step.
struct PersistentState {
    /// Device-resident positions and forces.
    state: GpuSystemState,
    /// Cached per-atom type indices (constant for a given system).
    atom_types: Option<CudaSlice<i32>>,
    /// Cached pair parameter table (constant for a given system).
    pair_params: Option<CudaSlice<f64>>,
    host_types: Vec<i32>,
    host_params: Vec<f64>,
}

#[derive(Default)]
struct DeviceNeighbors {
    offsets: Option<CudaSlice<i32>>,
    atoms: Option<CudaSlice<i32>>,
    generation: u64,
}

impl DeviceNeighbors {
    fn for_list(
        &mut self,
        device: &Arc<cudarc::driver::CudaDevice>,
        list: &NeighborList,
    ) -> Result<(&CudaSlice<i32>, &CudaSlice<i32>), GpuError> {
        if list.generation() != self.generation {
            let (offsets, atoms) = list.adjacency();
            let checked = |values: &[usize]| -> Result<Vec<i32>, GpuError> {
                values
                    .iter()
                    .map(|&v| i32::try_from(v).map_err(|_| GpuError::MemoryAllocationFailed))
                    .collect()
            };
            let offsets = checked(offsets)?;
            let mut atoms = checked(atoms)?;
            // Empty rows read no indices, but CUDA still needs a valid allocation.
            if atoms.is_empty() {
                atoms.push(0);
            }
            // A failed second upload must invalidate the old offset/index pairing.
            self.generation = 0;
            upload_cached(device, &mut self.offsets, &offsets)?;
            upload_cached(device, &mut self.atoms, &atoms)?;
            self.generation = list.generation();
        }
        Ok((
            self.offsets.as_ref().expect("built neighbor offsets"),
            self.atoms.as_ref().expect("built neighbor indices"),
        ))
    }
}

struct DispatchCache {
    revision: u64,
    kinds: Vec<ParticleKind>,
    shape: CellShape,
    profile: GpuProfile,
    compatibility: Arc<GpuCompatibility>,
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
    dispatch: Mutex<Option<DispatchCache>>,
    neighbors: Mutex<DeviceNeighbors>,
    verlet: Mutex<neighbors::GpuVerletList>,
    constraints: Mutex<constraints::GpuConstraintState>,
    bonded: Mutex<bonded::GpuBondedState>,
    lj_exclusions: Mutex<bonded::GpuLjExclusionState>,
    coulomb_exclusions: Mutex<bonded::GpuCoulombExclusionState>,
    coulomb_neighbors: bool,
    gpu_neighbors: bool,
    gpu_constraints: bool,
    gpu_bonded: bool,
    gpu_exclusions: bool,
    gpu_pme: bool,
    coulomb: Mutex<Option<coulomb::CoulombBuffers>>,
    pme_gpu: Mutex<Option<pme_gpu::GpuPmeState>>,
}

fn open_cuda_device() -> Result<Arc<cudarc::driver::CudaDevice>, GpuError> {
    // cudarc 0.9 unwraps these two calls inside CudaDevice::new.
    cudarc::driver::result::init().map_err(GpuError::from_device_init)?;
    cudarc::driver::result::device::get(0).map_err(GpuError::from_device_init)?;
    cudarc::driver::CudaDevice::new(0).map_err(GpuError::from_device_init)
}

fn env_flag_default_true(name: &str) -> bool {
    match std::env::var(name) {
        Ok(val) => {
            let v = val.trim();
            !(v == "0" || v.eq_ignore_ascii_case("false") || v.eq_ignore_ascii_case("off"))
        }
        Err(_) => true,
    }
}

fn gpu_pme_default() -> bool {
    env_flag_default_true("GUMOL_GPU_PME")
}

fn gpu_neighbors_default() -> bool {
    env_flag_default_true("GUMOL_GPU_NEIGHBORS")
}

fn gpu_constraints_default() -> bool {
    env_flag_default_true("GUMOL_GPU_CONSTRAINTS")
}

fn gpu_bonded_default() -> bool {
    env_flag_default_true("GUMOL_GPU_BONDED")
}

fn gpu_exclusions_default() -> bool {
    env_flag_default_true("GUMOL_GPU_EXCLUSIONS")
}

impl GpuAccelerator {
    /// Create an accelerator using the actual device compute capability.
    pub fn new() -> Result<Self, GpuError> {
        let device = open_cuda_device()?;
        use cudarc::driver::sys::CUdevice_attribute::*;
        let major = device
            .attribute(CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let minor = device
            .attribute(CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        Ok(Self {
            device,
            profile: GpuProfile::from_compute_capability(major, minor),
            persistent: Mutex::new(None),
            dispatch: Mutex::new(None),
            neighbors: Mutex::default(),
            verlet: Mutex::default(),
            constraints: Mutex::default(),
            bonded: Mutex::default(),
            lj_exclusions: Mutex::default(),
            coulomb_exclusions: Mutex::default(),
            coulomb_neighbors: cfg!(feature = "coulomb-neighbors"),
            gpu_neighbors: gpu_neighbors_default(),
            gpu_constraints: gpu_constraints_default(),
            gpu_bonded: gpu_bonded_default(),
            gpu_exclusions: gpu_exclusions_default(),
            gpu_pme: gpu_pme_default(),
            coulomb: Mutex::new(None),
            pme_gpu: Mutex::new(None),
        })
    }

    /// Create a new GPU accelerator with the specified profile
    pub fn with_profile(profile: GpuProfile) -> Result<Self, GpuError> {
        if profile.block_size == 0 || profile.block_size > 1024 {
            return Err(GpuError::DeviceNotSupported);
        }
        let device = open_cuda_device()?;

        Ok(GpuAccelerator {
            device,
            profile,
            persistent: Mutex::new(None),
            dispatch: Mutex::new(None),
            neighbors: Mutex::default(),
            verlet: Mutex::default(),
            constraints: Mutex::default(),
            bonded: Mutex::default(),
            lj_exclusions: Mutex::default(),
            coulomb_exclusions: Mutex::default(),
            coulomb_neighbors: cfg!(feature = "coulomb-neighbors"),
            gpu_neighbors: gpu_neighbors_default(),
            gpu_constraints: gpu_constraints_default(),
            gpu_bonded: gpu_bonded_default(),
            gpu_exclusions: gpu_exclusions_default(),
            gpu_pme: gpu_pme_default(),
            coulomb: Mutex::new(None),
            pme_gpu: Mutex::new(None),
        })
    }

    /// Real-space Coulomb on the device, plus the CPU reciprocal remainder.
    ///
    /// `Ok(None)` means the solver stays on the CPU: no Coulomb potential or
    /// a solver without a device kernel.
    pub fn evaluate_coulomb(
        &self,
        system: &System,
    ) -> Result<Option<CoulombDeviceOutput>, GpuError> {
        let mut buffers = self.coulomb.lock().expect("GPU Coulomb buffer mutex poisoned");
        coulomb::evaluate(self, &mut buffers, system)
    }

    /// Force-only real-space Coulomb fast path adding into `forces`, reusing
    /// device positions from the persistent pair state when `reuse_pair_positions` is true.
    /// Returns `(coulomb_ran_on_gpu, pme_reciprocal_ran_on_gpu)`.
    pub fn evaluate_coulomb_forces_into(
        &self,
        system: &System,
        forces: &mut [Vector3D],
        reuse_pair_positions: bool,
    ) -> Result<(bool, bool), GpuError> {
        let persistent_guard = if reuse_pair_positions {
            Some(self.persistent.lock().expect("GPU state mutex poisoned"))
        } else {
            None
        };
        let shared_positions = persistent_guard
            .as_ref()
            .and_then(|g| g.as_ref())
            .filter(|p| p.state.matches_size(system.size()))
            .map(|p| &p.state.positions);
        let mut buffers = self.coulomb.lock().expect("GPU Coulomb buffer mutex poisoned");
        coulomb::evaluate_forces_into(self, &mut buffers, shared_positions, system, forces)
    }

    /// Enable or disable FP64 GPU PME reciprocal-space offloading via `libcufft` (enabled by default).
    pub fn set_gpu_pme(&mut self, enabled: bool) {
        self.gpu_pme = enabled;
    }

    /// Enable or disable CUDA-side Verlet CSR neighbor-list construction (enabled by default;
    /// disable via `GUMOL_GPU_NEIGHBORS=0` to upload the host `NeighborList` instead).
    pub fn set_gpu_neighbor_list(&mut self, enabled: bool) {
        self.gpu_neighbors = enabled;
    }

    /// Whether this accelerator builds and maintains its own CUDA Verlet CSR neighbor list.
    pub fn uses_gpu_neighbor_list(&self) -> bool {
        self.gpu_neighbors
    }

    /// Number of CUDA Verlet cell-list rebuilds performed by this accelerator.
    pub fn gpu_neighbor_rebuilds(&self) -> u64 {
        self.verlet.lock().expect("GPU Verlet mutex poisoned").rebuilds()
    }

    /// Enable or disable CUDA-side SETTLE/SHAKE/RATTLE/Monitor constraint offload
    /// (enabled by default; disable via `GUMOL_GPU_CONSTRAINTS=0` to run CPU constraints).
    pub fn set_gpu_constraints(&mut self, enabled: bool) {
        self.gpu_constraints = enabled;
    }

    /// Whether CUDA constraint offload is enabled on this accelerator.
    pub fn uses_gpu_constraints(&self) -> bool {
        self.gpu_constraints
    }

    /// Enable or disable CUDA bonded force offload (bonds, angles, dihedrals, impropers).
    /// Enabled by default; disable via `GUMOL_GPU_BONDED=0` to run bonded forces on CPU.
    pub fn set_gpu_bonded(&mut self, enabled: bool) {
        self.gpu_bonded = enabled;
    }

    /// Whether CUDA bonded force offload is enabled on this accelerator.
    pub fn uses_gpu_bonded(&self) -> bool {
        self.gpu_bonded
    }

    /// Enable or disable CUDA intramolecular LJ & Coulomb exclusion/1-4 scaling offload.
    /// Enabled by default; disable via `GUMOL_GPU_EXCLUSIONS=0` to run exclusions on CPU.
    pub fn set_gpu_exclusions(&mut self, enabled: bool) {
        self.gpu_exclusions = enabled;
    }

    /// Whether CUDA LJ/Coulomb exclusion and 1-4 scaling offload is enabled.
    pub fn uses_gpu_exclusions(&self) -> bool {
        self.gpu_exclusions
    }

    /// Project constrained positions (SETTLE waters + disjoint SHAKE clusters) on CUDA.
    #[allow(clippy::too_many_arguments)]
    pub fn constrain_positions(
        &self,
        topology: &gumol_core::sys::ConstraintTopologyDesc,
        cell: &gumol_core::UnitCell,
        previous_cell: &gumol_core::UnitCell,
        previous_positions: &[Vector3D],
        positions: &mut [Vector3D],
        shake_tol: f64,
        monitor_tol: f64,
    ) -> Result<Option<f64>, GpuError> {
        if !self.gpu_constraints || topology.natoms < self.profile.min_atoms_for_gpu {
            return Ok(None);
        }
        let mut state = self.constraints.lock().expect("GPU constraints mutex poisoned");
        state.constrain_positions(
            &self.device,
            &self.profile,
            topology,
            cell,
            previous_cell,
            previous_positions,
            positions,
            shake_tol,
            monitor_tol,
        )
    }

    /// Project constrained velocities (water + cluster RATTLE) on CUDA.
    pub fn constrain_velocities(
        &self,
        topology: &gumol_core::sys::ConstraintTopologyDesc,
        cell: &gumol_core::UnitCell,
        positions: &[Vector3D],
        velocities: &mut [Vector3D],
        radial_tol: f64,
    ) -> Result<Option<()>, GpuError> {
        if !self.gpu_constraints || topology.natoms < self.profile.min_atoms_for_gpu {
            return Ok(None);
        }
        let mut state = self.constraints.lock().expect("GPU constraints mutex poisoned");
        state.constrain_velocities(
            &self.device,
            &self.profile,
            topology,
            cell,
            positions,
            velocities,
            radial_tol,
        )
    }

    /// Audit constrained distances on CUDA.
    pub fn monitor_constraints(
        &self,
        topology: &gumol_core::sys::ConstraintTopologyDesc,
        cell: &gumol_core::UnitCell,
        positions: &[Vector3D],
        monitor_tol: f64,
    ) -> Result<Option<f64>, GpuError> {
        if !self.gpu_constraints || topology.natoms < self.profile.min_atoms_for_gpu {
            return Ok(None);
        }
        let mut state = self.constraints.lock().expect("GPU constraints mutex poisoned");
        state.monitor_constraints(
            &self.device,
            &self.profile,
            topology,
            cell,
            positions,
            monitor_tol,
        )
    }

    /// Use the cell's neighbor list for real-space Coulomb when it covers the current system.
    /// Disable this to select the all-pairs reference even when a list is present.
    pub fn set_coulomb_neighbor_list(&mut self, enabled: bool) {
        self.coulomb_neighbors = enabled;
    }

    /// Check if GPU acceleration is available on this system
    pub fn is_available() -> bool {
        open_cuda_device().is_ok()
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
        *self.dispatch.get_mut().expect("GPU dispatch mutex poisoned") = None;
    }

    /// Compute pair forces on GPU for a compatible system.
    ///
    /// Returns `Ok(Some(forces))` if GPU path was used, `Ok(None)` if system
    /// is not GPU-compatible (caller should use CPU), or `Err` on GPU failure.
    ///
    /// Uses CSR neighbor lists when enabled; otherwise selects a naive LJ or
    /// tiled generalized O(N²) kernel. Bonded/exclusion corrections are the
    /// responsibility of GpuForceProvider, not this pair-only method.
    pub fn compute_pair_forces(&self, system: &System) -> Result<Option<Vec<Vector3D>>, GpuError> {
        let mut forces = Vec::new();
        Ok(self.compute_pair_forces_into(system, &mut forces)?.then_some(forces))
    }

    /// Compute pair forces into reusable storage; false means CPU fallback is needed.
    /// Call System::update_neighbor_list after moving particles and before this method.
    pub fn compute_pair_forces_into(
        &self,
        system: &System,
        forces: &mut Vec<Vector3D>,
    ) -> Result<bool, GpuError> {
        let Some(_n_types) = self.compute_pair_forces_on_device(system)? else {
            return Ok(false);
        };
        let mut guard = self.persistent.lock().expect("GPU state mutex poisoned");
        let p = guard.as_mut().expect("persistent state populated");
        p.state
            .download_forces_into(&self.device, forces)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        Ok(true)
    }

    /// Compute pair forces into persistent device `state.forces` without downloading.
    /// Returns `Ok(Some(n_types))` on GPU execution or `Ok(None)` when CPU fallback is required.
    fn compute_pair_forces_on_device(&self, system: &System) -> Result<Option<usize>, GpuError> {
        let compat = {
            let mut cache = self.dispatch.lock().expect("GPU dispatch mutex poisoned");
            let kinds = system.particles().kind;
            let valid = cache.as_ref().is_some_and(|c| {
                c.revision == system.pair_revision()
                    && c.kinds == kinds
                    && c.shape == system.cell.shape()
                    && c.profile == self.profile
            });
            if !valid {
                let mut compatibility = check_gpu_compatibility(system, &self.profile);
                // The CSR kernel also handles homogeneous LJ using a single parameter row.
                if compatibility.compatible && !compatibility.use_generalized_kernel {
                    compatibility.atom_types = vec![0; system.size()];
                    compatibility.n_types = 1;
                    let mut params = vec![0.0; kernels::PAIR_PARAMS_SIZE];
                    params[1] = compatibility.cutoff;
                    params[2] = compatibility.sigma;
                    params[3] = compatibility.epsilon;
                    compatibility.pair_params_table = params;
                }
                *cache = Some(DispatchCache {
                    revision: system.pair_revision(),
                    kinds: kinds.to_vec(),
                    shape: system.cell.shape(),
                    profile: self.profile.clone(),
                    compatibility: Arc::new(compatibility),
                });
            }
            Arc::clone(&cache.as_ref().unwrap().compatibility)
        };
        if !compat.compatible {
            return Ok(None);
        }
        if self.profile.block_size == 0
            || self.profile.block_size > 1024
            || system.size() > (i32::MAX / 3) as usize
        {
            return Err(GpuError::DeviceNotSupported);
        }
        let positions = system.particles().position;
        let lengths = system.cell.lengths();
        let lengths = [lengths[0], lengths[1], lengths[2]];
        let mut guard = self.persistent.lock().expect("GPU state mutex poisoned");
        if guard.as_ref().is_none_or(|p| !p.state.matches_size(system.size())) {
            let mut state = GpuSystemState::upload(&self.device, positions, lengths)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            state
                .update_cell(&self.device, &system.cell)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            *guard = Some(PersistentState {
                state,
                atom_types: None,
                pair_params: None,
                host_types: Vec::new(),
                host_params: Vec::new(),
            });
        } else {
            let state = &mut guard.as_mut().unwrap().state;
            state
                .update_positions(&self.device, positions)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            state
                .update_cell(&self.device, &system.cell)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
        }
        let p = guard.as_mut().unwrap();
        if p.host_types != compat.atom_types || p.atom_types.is_none() {
            upload_cached(&self.device, &mut p.atom_types, &compat.atom_types)?;
            p.host_types.clone_from(&compat.atom_types);
        }
        if p.host_params != compat.pair_params_table || p.pair_params.is_none() {
            upload_cached(&self.device, &mut p.pair_params, &compat.pair_params_table)?;
            p.host_params.clone_from(&compat.pair_params_table);
        }

        if let Some(nl) = system.neighbor_list() {
            if nl.cutoff() < compat.cutoff {
                return Err(GpuError::Driver(
                    "neighbor list has an insufficient cutoff for pair interactions".into(),
                ));
            }
            if self.gpu_neighbors {
                let mut verlet = self.verlet.lock().expect("GPU Verlet mutex poisoned");
                let (offsets, atoms) = verlet.for_system(
                    &self.device,
                    &self.profile,
                    &p.state.positions,
                    system,
                    compat.cutoff,
                )?;
                kernels::launch_general_forces_csr_cell(
                    &self.device,
                    &self.profile,
                    &p.state.positions,
                    p.atom_types.as_ref().unwrap(),
                    &mut p.state.forces,
                    p.pair_params.as_ref().unwrap(),
                    system.size(),
                    compat.n_types,
                    &p.state.cell_matrix,
                    offsets,
                    atoms,
                )?;
            } else {
                if nl.generation() == 0 || nl.adjacency().0.len() != system.size() + 1 {
                    return Err(GpuError::Driver(
                        "neighbor list is unbuilt or has a stale size".into(),
                    ));
                }
                let mut cache = self.neighbors.lock().expect("GPU neighbor mutex poisoned");
                let (offsets, atoms) = cache.for_list(&self.device, nl)?;
                kernels::launch_general_forces_csr_cell(
                    &self.device,
                    &self.profile,
                    &p.state.positions,
                    p.atom_types.as_ref().unwrap(),
                    &mut p.state.forces,
                    p.pair_params.as_ref().unwrap(),
                    system.size(),
                    compat.n_types,
                    &p.state.cell_matrix,
                    offsets,
                    atoms,
                )?;
            }
        } else if compat.use_generalized_kernel {
            kernels::launch_general_forces_tiled_cell(
                &self.device,
                &self.profile,
                &p.state.positions,
                p.atom_types.as_ref().unwrap(),
                &mut p.state.forces,
                p.pair_params.as_ref().unwrap(),
                &p.state.cell_matrix,
                system.size(),
                compat.n_types,
            )?;
        } else {
            kernels::launch_lj_forces(
                &self.device,
                &self.profile,
                &p.state.positions,
                &mut p.state.forces,
                compat.sigma,
                compat.epsilon,
                compat.cutoff,
                lengths[0],
                lengths[1],
                lengths[2],
                system.size(),
            )?;
        }
        Ok(Some(compat.n_types))
    }
}

fn upload_cached<T: cudarc::driver::DeviceRepr + Clone>(
    device: &Arc<cudarc::driver::CudaDevice>,
    buffer: &mut Option<CudaSlice<T>>,
    values: &[T],
) -> Result<(), GpuError> {
    match buffer {
        Some(b) if b.len() == values.len() => device.htod_sync_copy_into(values, b),
        _ => device.htod_sync_copy(values).map(|b| {
            *buffer = Some(b);
        }),
    }
    .map_err(|e| GpuError::Driver(e.to_string()))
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
    strict: bool,
    stats: Arc<GpuExecutionStats>,
    exclusion_cache: Mutex<Option<ExclusionCache>>,
    eval_lock: Mutex<()>,
}

struct ExclusionCache {
    n_atoms: usize,
    pair_revision: u64,
    topology_revision: u64,
    candidates: Vec<(usize, usize, gumol_core::BondPath)>,
    has_molecular_exclusions: bool,
}

/// Counters of actual completed CUDA force evaluations and CPU fallbacks.
#[derive(Default)]
pub struct GpuExecutionStats {
    gpu_calls: AtomicU64,
    fallback_calls: AtomicU64,
    errors: AtomicU64,
    coulomb_calls: AtomicU64,
    coulomb_fallback_calls: AtomicU64,
    coulomb_errors: AtomicU64,
    pme_calls: AtomicU64,
    constraint_pos_calls: AtomicU64,
    constraint_vel_calls: AtomicU64,
    constraint_monitor_calls: AtomicU64,
    bonded_calls: AtomicU64,
    lj_exclusion_calls: AtomicU64,
    coulomb_exclusion_calls: AtomicU64,
}

impl GpuExecutionStats {
    /// Return (successful GPU pair-force calls, CPU pair fallbacks, CUDA pair errors).
    pub fn snapshot(&self) -> (u64, u64, u64) {
        (
            self.gpu_calls.load(Ordering::Relaxed),
            self.fallback_calls.load(Ordering::Relaxed),
            self.errors.load(Ordering::Relaxed),
        )
    }

    /// Return (Coulomb kernel calls, CPU Coulomb fallbacks, CUDA Coulomb errors).
    pub fn coulomb_snapshot(&self) -> (u64, u64, u64) {
        (
            self.coulomb_calls.load(Ordering::Relaxed),
            self.coulomb_fallback_calls.load(Ordering::Relaxed),
            self.coulomb_errors.load(Ordering::Relaxed),
        )
    }

    /// Return completed FP64 GPU PME reciprocal force calls.
    pub fn pme_calls(&self) -> u64 {
        self.pme_calls.load(Ordering::Relaxed)
    }

    /// Return completed CUDA `(position_projection, velocity_projection, monitor)` calls.
    pub fn constraint_snapshot(&self) -> (u64, u64, u64) {
        (
            self.constraint_pos_calls.load(Ordering::Relaxed),
            self.constraint_vel_calls.load(Ordering::Relaxed),
            self.constraint_monitor_calls.load(Ordering::Relaxed),
        )
    }

    /// Return completed CUDA `(bonded_forces, lj_exclusions, coulomb_exclusions)` calls.
    pub fn bonded_snapshot(&self) -> (u64, u64, u64) {
        (
            self.bonded_calls.load(Ordering::Relaxed),
            self.lj_exclusion_calls.load(Ordering::Relaxed),
            self.coulomb_exclusion_calls.load(Ordering::Relaxed),
        )
    }
}

impl GpuForceProvider {
    /// Create a new GPU force provider
    pub fn new(accelerator: GpuAccelerator) -> Self {
        Self {
            accelerator,
            strict: false,
            stats: Arc::new(GpuExecutionStats::default()),
            exclusion_cache: Mutex::new(None),
            eval_lock: Mutex::new(()),
        }
    }

    /// Require pair and configured Coulomb real-space work to use CUDA.
    /// Bonded terms, corrections and reciprocal work may still run on the CPU.
    /// Fallible callers (`try_forces_into`, `Simulation::try_run`) receive a
    /// typed [`gumol_core::ForceError`] instead of panicking.
    pub fn with_strict_mode(mut self, strict: bool) -> Self {
        self.strict = strict;
        self
    }

    /// Shared execution counters for observers such as the CLI.
    pub fn stats(&self) -> Arc<GpuExecutionStats> {
        Arc::clone(&self.stats)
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
        let mut forces = Vec::new();
        self.forces_into(system, &mut forces);
        forces
    }

    fn forces_into(&self, system: &System, forces: &mut Vec<Vector3D>) {
        self.try_forces_into(system, forces).unwrap_or_else(|error| panic!("{error}"));
    }

    fn manages_own_neighbor_list(&self) -> bool {
        self.accelerator.uses_gpu_neighbor_list()
    }

    fn constrain_positions(
        &self,
        topology: &gumol_core::sys::ConstraintTopologyDesc,
        cell: &gumol_core::UnitCell,
        previous_cell: &gumol_core::UnitCell,
        previous_positions: &[Vector3D],
        positions: &mut [Vector3D],
        shake_tol: f64,
        monitor_tol: f64,
    ) -> Result<Option<f64>, gumol_core::ForceError> {
        let out = self
            .accelerator
            .constrain_positions(
                topology,
                cell,
                previous_cell,
                previous_positions,
                positions,
                shake_tol,
                monitor_tol,
            )
            .map_err(|e| gumol_core::ForceError::Provider(e.to_string()))?;
        if out.is_some() {
            self.stats.constraint_pos_calls.fetch_add(1, Ordering::Relaxed);
        }
        Ok(out)
    }

    fn constrain_velocities(
        &self,
        topology: &gumol_core::sys::ConstraintTopologyDesc,
        cell: &gumol_core::UnitCell,
        positions: &[Vector3D],
        velocities: &mut [Vector3D],
        radial_tol: f64,
    ) -> Result<Option<()>, gumol_core::ForceError> {
        let out = self
            .accelerator
            .constrain_velocities(topology, cell, positions, velocities, radial_tol)
            .map_err(|e| gumol_core::ForceError::Provider(e.to_string()))?;
        if out.is_some() {
            self.stats.constraint_vel_calls.fetch_add(1, Ordering::Relaxed);
        }
        Ok(out)
    }

    fn monitor_constraints(
        &self,
        topology: &gumol_core::sys::ConstraintTopologyDesc,
        cell: &gumol_core::UnitCell,
        positions: &[Vector3D],
        monitor_tol: f64,
    ) -> Result<Option<f64>, gumol_core::ForceError> {
        let out = self
            .accelerator
            .monitor_constraints(topology, cell, positions, monitor_tol)
            .map_err(|e| gumol_core::ForceError::Provider(e.to_string()))?;
        if out.is_some() {
            self.stats.constraint_monitor_calls.fetch_add(1, Ordering::Relaxed);
        }
        Ok(out)
    }

    fn try_forces_into(
        &self,
        system: &System,
        forces: &mut Vec<Vector3D>,
    ) -> Result<(), gumol_core::ForceError> {
        // Serialize pair + bonded + exclusions + Coulomb+PME evaluation on this
        // provider so shared device positions and forces cannot be overwritten
        // by a concurrent thread before the single download completes.
        let _eval_guard = self.eval_lock.lock().expect("GPU evaluation mutex poisoned");
        let outcome = {
            let _timer = gumol_core::profiling::span("gpu_pair_path");
            self.accelerator.compute_pair_forces_on_device(system)
        };
        match outcome {
            Ok(Some(n_types)) => {
                self.stats.gpu_calls.fetch_add(1, Ordering::Relaxed);
                let mut lj_excl_on_gpu = false;
                let mut bonded_on_gpu = false;
                let mut coulomb_ran_on_gpu = false;
                let mut coulomb_used_gpu_pme = false;
                let mut coulomb_used_gpu_exclusions = false;

                {
                    let mut p_guard =
                        self.accelerator.persistent.lock().expect("GPU state mutex poisoned");
                    let p = p_guard.as_mut().expect("persistent state populated");

                    if self.accelerator.uses_gpu_exclusions() {
                        let mut cache_guard = self
                            .exclusion_cache
                            .lock()
                            .expect("GPU exclusion cache mutex poisoned");
                        let pair_rev = system.pair_revision();
                        let topo_rev = system.topology_revision();
                        let cache_valid = cache_guard.as_ref().is_some_and(|c| {
                            c.n_atoms == system.size()
                                && c.pair_revision == pair_rev
                                && c.topology_revision == topo_rev
                        });
                        if !cache_valid {
                            *cache_guard = Some(build_exclusion_cache(system, pair_rev, topo_rev));
                        }
                        let cache = cache_guard.as_ref().unwrap();
                        if !cache.has_molecular_exclusions {
                            let mut lj_excl = self
                                .accelerator
                                .lj_exclusions
                                .lock()
                                .expect("GPU LJ exclusions mutex poisoned");
                            match lj_excl.add_lj_exclusion_deltas_on_device(
                                &self.accelerator.device,
                                &self.accelerator.profile,
                                &p.state.positions,
                                p.atom_types.as_ref().unwrap(),
                                p.pair_params.as_ref().unwrap(),
                                &p.state.cell_matrix,
                                &mut p.state.forces,
                                n_types,
                                system,
                                &cache.candidates,
                            ) {
                                Ok(true) => {
                                    lj_excl_on_gpu = true;
                                    self.stats.lj_exclusion_calls.fetch_add(1, Ordering::Relaxed);
                                }
                                Ok(false) => {}
                                Err(err) => {
                                    return Err(gumol_core::ForceError::Provider(err.to_string()));
                                }
                            }
                        }
                    }

                    if self.accelerator.uses_gpu_bonded() {
                        let mut bonded_state =
                            self.accelerator.bonded.lock().expect("GPU bonded mutex poisoned");
                        match bonded_state.add_bonded_forces_on_device(
                            &self.accelerator.device,
                            &self.accelerator.profile,
                            &p.state.positions,
                            &p.state.cell_matrix,
                            &mut p.state.forces,
                            system,
                        ) {
                            Ok(true) => {
                                bonded_on_gpu = true;
                                self.stats.bonded_calls.fetch_add(1, Ordering::Relaxed);
                            }
                            Ok(false) => {}
                            Err(err) => {
                                return Err(gumol_core::ForceError::Provider(err.to_string()));
                            }
                        }
                    }

                    if system.coulomb_potential().is_some() {
                        let mut coul_buf = self
                            .accelerator
                            .coulomb
                            .lock()
                            .expect("GPU Coulomb buffer mutex poisoned");
                        match coulomb::evaluate_forces_fused_into_device(
                            &self.accelerator,
                            &mut coul_buf,
                            &p.state.positions,
                            &mut p.state.forces,
                            system,
                        ) {
                            Ok(out) if out.ran_on_gpu => {
                                coulomb_ran_on_gpu = true;
                                coulomb_used_gpu_pme = out.used_gpu_pme;
                                coulomb_used_gpu_exclusions = out.used_gpu_exclusions;
                                self.stats.coulomb_calls.fetch_add(1, Ordering::Relaxed);
                                if out.used_gpu_pme {
                                    self.stats.pme_calls.fetch_add(1, Ordering::Relaxed);
                                }
                                if out.used_gpu_exclusions {
                                    self.stats
                                        .coulomb_exclusion_calls
                                        .fetch_add(1, Ordering::Relaxed);
                                }
                            }
                            Ok(_) => {
                                self.stats.coulomb_fallback_calls.fetch_add(1, Ordering::Relaxed);
                                if self.strict {
                                    return Err(gumol_core::ForceError::GpuCoulombFallback {
                                        reason: "no supported device kernel".into(),
                                    });
                                }
                            }
                            Err(error) => {
                                self.stats.coulomb_errors.fetch_add(1, Ordering::Relaxed);
                                self.stats.coulomb_fallback_calls.fetch_add(1, Ordering::Relaxed);
                                if self.strict {
                                    return Err(gumol_core::ForceError::GpuCoulombFallback {
                                        reason: error.to_string(),
                                    });
                                }
                                log::warn!("GPU Coulomb fell back to CPU: {error}");
                            }
                        }
                    }

                    {
                        let _dl_timer = gumol_core::profiling::span("gpu_pair_path");
                        p.state
                            .download_forces_into(&self.accelerator.device, forces)
                            .map_err(|e| gumol_core::ForceError::Provider(e.to_string()))?;
                    }
                }

                if !lj_excl_on_gpu {
                    let correction_timer = gumol_core::profiling::span("cpu_gpu_pair_exclusions");
                    let mut cache =
                        self.exclusion_cache.lock().expect("GPU exclusion cache mutex poisoned");
                    correct_intramolecular_exclusions(system, forces, &mut cache);
                    drop(cache);
                    drop(correction_timer);
                }

                if bonded_on_gpu {
                    Forces.add_cmap_and_global_forces(system, forces);
                } else {
                    Forces.add_non_coulomb_forces(system, forces);
                }

                if let Some(coulomb) = system.coulomb_potential() {
                    if !coulomb_ran_on_gpu {
                        coulomb.forces(system, forces);
                    } else {
                        if !coulomb_used_gpu_exclusions {
                            let mut coul_buf = self
                                .accelerator
                                .coulomb
                                .lock()
                                .expect("GPU Coulomb buffer mutex poisoned");
                            coulomb::apply_host_coulomb_exclusions(&mut coul_buf, system, forces);
                        }
                        if !coulomb_used_gpu_pme {
                            coulomb.add_reciprocal_forces(system, forces);
                        }
                    }
                }
            }
            result => {
                self.stats.fallback_calls.fetch_add(1, Ordering::Relaxed);
                let reason = match result {
                    Err(error) => {
                        self.stats.errors.fetch_add(1, Ordering::Relaxed);
                        error.to_string()
                    }
                    _ => check_gpu_compatibility(system, self.accelerator.profile())
                        .reason
                        .unwrap_or_else(|| "GPU path unavailable".into()),
                };
                if self.strict {
                    return Err(gumol_core::ForceError::GpuFallback { reason });
                }
                if self.stats.fallback_calls.load(Ordering::Relaxed) == 1 {
                    log::warn!("GPU force computation fell back to CPU: {reason}");
                }
                Forces.compute_without_coulomb(system, forces);
                self.merge_coulomb(system, forces, false)?;
            }
        }
        Forces.apply_force_capping(system, forces);
        Ok(())
    }
}

impl GpuForceProvider {
    fn merge_coulomb(
        &self,
        system: &System,
        forces: &mut [Vector3D],
        reuse_pair_positions: bool,
    ) -> Result<(), gumol_core::ForceError> {
        if system.coulomb_potential().is_none() {
            return Ok(());
        }
        match self
            .accelerator
            .evaluate_coulomb_forces_into(system, forces, reuse_pair_positions)
        {
            Ok((true, used_gpu_pme)) => {
                self.stats.coulomb_calls.fetch_add(1, Ordering::Relaxed);
                if used_gpu_pme {
                    self.stats.pme_calls.fetch_add(1, Ordering::Relaxed);
                }
                Ok(())
            }
            Ok((false, _)) => {
                self.stats.coulomb_fallback_calls.fetch_add(1, Ordering::Relaxed);
                if self.strict {
                    return Err(gumol_core::ForceError::GpuCoulombFallback {
                        reason: "no supported device kernel".into(),
                    });
                }
                if let Some(coulomb) = system.coulomb_potential() {
                    coulomb.forces(system, forces);
                }
                Ok(())
            }
            Err(error) => {
                self.stats.coulomb_errors.fetch_add(1, Ordering::Relaxed);
                self.stats.coulomb_fallback_calls.fetch_add(1, Ordering::Relaxed);
                if self.strict {
                    return Err(gumol_core::ForceError::GpuCoulombFallback {
                        reason: error.to_string(),
                    });
                }
                log::warn!("GPU Coulomb fell back to CPU: {error}");
                if let Some(coulomb) = system.coulomb_potential() {
                    coulomb.forces(system, forces);
                }
                Ok(())
            }
        }
    }
}

fn build_exclusion_cache(
    system: &System,
    pair_revision: u64,
    topology_revision: u64,
) -> ExclusionCache {
    use gumol_core::PairRestriction;
    use std::collections::BTreeSet;

    let mut raw_pairs = BTreeSet::new();
    for molecule in system.molecules() {
        if molecule.size() < 2 {
            continue;
        }
        for bond in molecule.bonds() {
            let (i, j) = (bond.i(), bond.j());
            let _ = raw_pairs.insert((i.min(j), i.max(j)));
        }
        for angle in molecule.angles() {
            let (i, j) = (angle.i(), angle.k());
            let _ = raw_pairs.insert((i.min(j), i.max(j)));
        }
        for dihedral in molecule.dihedrals() {
            let (i, j) = (dihedral.i(), dihedral.m());
            let _ = raw_pairs.insert((i.min(j), i.max(j)));
        }
    }

    raw_pairs.extend(system.interactions().lj_scale_pairs());
    let candidates = raw_pairs.into_iter().map(|(i, j)| (i, j, system.bond_path(i, j))).collect();

    let kinds: BTreeSet<_> = system.particles().kind.iter().copied().collect();
    let has_molecular_exclusions = kinds.iter().any(|&a| {
        kinds.iter().any(|&b| {
            system
                .interactions()
                .pair((a, b))
                .is_some_and(|p| p.restriction() == PairRestriction::InterMolecular)
        })
    });

    ExclusionCache {
        n_atoms: system.size(),
        pair_revision,
        topology_revision,
        candidates,
        has_molecular_exclusions,
    }
}

/// Correct GPU pair forces for intramolecular exclusions and scaling.
///
/// The GPU kernels treat every pair within the cutoff with the full,
/// unrestricted pair force. The CPU force field instead applies the pair
/// restriction (`info.scaling`, `info.excluded`) for intramolecular pairs
/// (1-2, 1-3, 1-4, ...). For each such pair we replace the GPU's full-force
/// contribution with the correctly restricted one.
fn correct_intramolecular_exclusions(
    system: &System,
    forces: &mut [Vector3D],
    cache_slot: &mut Option<ExclusionCache>,
) {
    use gumol_core::PairRestriction;

    let pair_revision = system.pair_revision();
    let topology_revision = system.topology_revision();
    let cache_valid = cache_slot.as_ref().is_some_and(|c| {
        c.n_atoms == system.size()
            && c.pair_revision == pair_revision
            && c.topology_revision == topology_revision
    });
    if !cache_valid {
        *cache_slot = Some(build_exclusion_cache(system, pair_revision, topology_revision));
    }
    let cache = cache_slot.as_ref().expect("exclusion cache initialized");

    gumol_core::sys::compute::apply_pair_exclusion_deltas(system, &cache.candidates, forces);

    if !cache.has_molecular_exclusions {
        return;
    }

    let correct_with_path =
        |i: usize, j: usize, path: gumol_core::BondPath, forces: &mut [Vector3D]| {
            if let Some(potential) = system.pair_potential(i, j) {
                let scale = system.pair_scale(i, j, path).unwrap_or(0.0);
                if scale == 1.0 {
                    return;
                }
                let d = system.nearest_image(i, j);
                let r = d.norm();
                if r <= 1e-10 || r >= potential.cutoff() {
                    return;
                }
                let delta = (scale - 1.0) * potential.force(r) / r * d;
                forces[i] += delta;
                forces[j] -= delta;
            }
        };

    let mut visit = |i: usize, j: usize| {
        let pair = (i.min(j), i.max(j));
        let in_candidates =
            cache.candidates.binary_search_by_key(&pair, |&(a, b, _)| (a, b)).is_ok();
        if !in_candidates
            && system.are_in_same_molecule(i, j)
            && system
                .pair_potential(i, j)
                .is_some_and(|p| p.restriction() == PairRestriction::InterMolecular)
        {
            correct_with_path(pair.0, pair.1, system.bond_path(pair.0, pair.1), forces);
        }
    };
    if let Some(nl) = system.neighbor_list().filter(|nl| !nl.is_host_stale()) {
        for &(i, j) in nl.pairs_slice() {
            visit(i, j);
        }
    } else {
        for molecule in system.molecules() {
            for i in molecule.indexes() {
                for j in molecule.indexes().filter(|&j| j > i) {
                    visit(i, j);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gpu_availability() {
        if !GpuAccelerator::is_available() {
            assert!(GpuAccelerator::with_profile(GpuProfile::default()).is_err());
        }
        match GpuAccelerator::new() {
            Ok(accel) => assert!(!accel.device_info().is_empty()),
            Err(error) => {
                assert_ne!(
                    std::env::var("GUMOL_REQUIRE_GPU").as_deref(),
                    Ok("1"),
                    "CUDA required: {error}"
                );
                eprintln!("SKIPPED CUDA execution: {error}");
            }
        }
    }
}
