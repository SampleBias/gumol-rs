// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Real-space Coulomb on the device (orthorhombic, triclinic, and infinite cells).
//!
//! Wolf and the Ewald/PME erfc sum use all pairs or a cutoff-covering neighbor list.
//! For PME, reciprocal forces may also run in FP64 on the device via `pme_gpu`
//! (`libcufft`) when enabled; otherwise reciprocal Ewald/PME stays on the CPU solver.
//! Exclusions and 1–4 scales are applied on the host from the CPU pair formula, so
//! the device sums every pair at scale 1. Unknown solvers return [`None`].

use cudarc::driver::CudaSlice;
use gumol_core::consts::FOUR_PI_EPSILON_0;
use gumol_core::{Matrix3, RealSpaceKernel, System, Vector3D};

use crate::kernels;
use crate::{GpuAccelerator, GpuError};

/// Forces, energy, and atomic virial of one Coulomb evaluation.
///
/// The values include the host exclusion correction and, for Ewald and PME,
/// the CPU reciprocal contribution. They are comparable to the CPU solver.
#[derive(Clone, Debug)]
pub struct CoulombDeviceOutput {
    /// Coulomb force on each atom.
    pub forces: Vec<Vector3D>,
    /// Coulomb energy, including self energy and reciprocal space.
    pub energy: f64,
    /// Atomic virial of the same contribution.
    pub virial: Matrix3,
}

struct CoulombExceptionCache {
    n: usize,
    topology_revision: u64,
    coulomb_revision: u64,
    alpha_bits: u64,
    cutoff_bits: u64,
    mode: i32,
    /// Cached `(i, j, qiqj, scale)` exception tuples for O(1)-lookup host corrections.
    /// `None` means molecule-wide restriction requiring O(N²) pair scan.
    pairs: Option<Vec<(usize, usize, f64, f64)>>,
}

pub(crate) struct CoulombBuffers {
    n: usize,
    positions: CudaSlice<f64>,
    pub(crate) charges: CudaSlice<f64>,
    charges_topology_revision: Option<u64>,
    pub(crate) params_dev: CudaSlice<f64>,
    cached_params: Option<[f64; 6 + crate::memory::CELL_MATRIX_LEN]>,
    host_positions: Vec<f64>,
    forces: CudaSlice<f64>,
    energy: CudaSlice<f64>,
    virial: CudaSlice<f64>,
    virial_scratch: kernels::BlockVirialScratch,
    exception_cache: Option<CoulombExceptionCache>,
}

fn ensure_buffers<'a>(
    device: &std::sync::Arc<cudarc::driver::CudaDevice>,
    buffers: &'a mut Option<CoulombBuffers>,
    n: usize,
) -> Result<&'a mut CoulombBuffers, GpuError> {
    let needs_alloc = !matches!(buffers, Some(cached) if cached.n == n);
    if needs_alloc {
        *buffers = Some(CoulombBuffers {
            n,
            positions: device
                .alloc_zeros::<f64>(3 * n)
                .map_err(|error| GpuError::Driver(error.to_string()))?,
            charges: device
                .alloc_zeros::<f64>(n)
                .map_err(|error| GpuError::Driver(error.to_string()))?,
            charges_topology_revision: None,
            params_dev: device
                .alloc_zeros::<f64>(6 + crate::memory::CELL_MATRIX_LEN)
                .map_err(|error| GpuError::Driver(error.to_string()))?,
            cached_params: None,
            host_positions: Vec::with_capacity(3 * n),
            forces: device
                .alloc_zeros::<f64>(3 * n)
                .map_err(|error| GpuError::Driver(error.to_string()))?,
            energy: device
                .alloc_zeros::<f64>(n)
                .map_err(|error| GpuError::Driver(error.to_string()))?,
            virial: device
                .alloc_zeros::<f64>(9 * n)
                .map_err(|error| GpuError::Driver(error.to_string()))?,
            virial_scratch: kernels::BlockVirialScratch::default(),
            exception_cache: None,
        });
    }
    Ok(buffers.as_mut().expect("buffer just inserted"))
}

fn sync_coulomb_params(
    device: &std::sync::Arc<cudarc::driver::CudaDevice>,
    cached: &mut CoulombBuffers,
    params: &[f64; 6 + crate::memory::CELL_MATRIX_LEN],
) -> Result<(), GpuError> {
    let same = cached.cached_params.as_ref().is_some_and(|prev| {
        prev.iter().zip(params.iter()).all(|(a, b)| a.to_bits() == b.to_bits())
    });
    if !same {
        device
            .htod_sync_copy_into(params, &mut cached.params_dev)
            .map_err(|error| GpuError::Driver(error.to_string()))?;
        cached.cached_params = Some(*params);
    }
    Ok(())
}

fn sync_charges(
    device: &std::sync::Arc<cudarc::driver::CudaDevice>,
    cached: &mut CoulombBuffers,
    system: &System,
) -> Result<(), GpuError> {
    let rev = system.topology_revision();
    if cached.charges_topology_revision != Some(rev) {
        let charges = system.particles().charge;
        device
            .htod_sync_copy_into(charges, &mut cached.charges)
            .map_err(|error| GpuError::Driver(error.to_string()))?;
        cached.charges_topology_revision = Some(rev);
    }
    Ok(())
}

fn ensure_exception_cache<'a>(
    slot: &'a mut Option<CoulombExceptionCache>,
    system: &System,
    alpha: f64,
    cutoff: f64,
    mode: i32,
) -> &'a CoulombExceptionCache {
    let n = system.size();
    let rev = system.topology_revision();
    let coulomb_rev = system.coulomb_revision();
    let alpha_bits = alpha.to_bits();
    let cutoff_bits = cutoff.to_bits();
    let valid = slot.as_ref().is_some_and(|c| {
        c.n == n
            && c.topology_revision == rev
            && c.coulomb_revision == coulomb_rev
            && c.alpha_bits == alpha_bits
            && c.cutoff_bits == cutoff_bits
            && c.mode == mode
    });
    if !valid {
        let pairs = system.coulomb_potential().and_then(|coulomb| {
            let raw = coulomb.real_space_exception_pairs(system)?;
            let charges = system.particles().charge;
            let mut entries = Vec::with_capacity(raw.len());
            for (i, j) in raw {
                let qiqj = charges[i] * charges[j];
                if qiqj == 0.0 {
                    continue;
                }
                let scale = coulomb.coulomb_scale(system, i, j);
                if scale != 1.0 {
                    entries.push((i, j, qiqj, scale));
                }
            }
            Some(entries)
        });
        *slot = Some(CoulombExceptionCache {
            n,
            topology_revision: rev,
            coulomb_revision: coulomb_rev,
            alpha_bits,
            cutoff_bits,
            mode,
            pairs,
        });
    }
    slot.as_ref().expect("exception cache initialized")
}

fn build_coulomb_params(
    alpha: f64,
    cutoff: f64,
    energy_shift: f64,
    force_shift: f64,
    cell: &gumol_core::UnitCell,
) -> [f64; 6 + crate::memory::CELL_MATRIX_LEN] {
    let mut params = [0.0; 6 + crate::memory::CELL_MATRIX_LEN];
    params[0] = alpha;
    params[1] = cutoff;
    params[2] = energy_shift;
    params[3] = force_shift;
    params[4] = 1.0 / FOUR_PI_EPSILON_0;
    params[5] = std::f64::consts::FRAC_2_SQRT_PI;
    params[6..].copy_from_slice(&crate::memory::pack_cell_params(cell));
    params
}

/// Prepared Coulomb parameters and synced device buffers for the fused
/// LJ + real-space Coulomb CSR traversal.
#[derive(Clone, Copy)]
pub(crate) struct PreparedFusedCoulomb {
    pub alpha: f64,
    pub cutoff: f64,
    pub mode: i32,
}

/// Sync device charges and cached Coulomb parameters for a fused nonbonded
/// launch. Returns `Ok(None)` when no supported Coulomb real-space kernel is
/// present on `system`.
pub(crate) fn prepare_fused_coulomb(
    device: &std::sync::Arc<cudarc::driver::CudaDevice>,
    buffers: &mut Option<CoulombBuffers>,
    system: &System,
) -> Result<Option<PreparedFusedCoulomb>, GpuError> {
    let Some(coulomb) = system.coulomb_potential() else {
        return Ok(None);
    };
    let Some(kernel) = coulomb.real_space_kernel() else {
        return Ok(None);
    };
    let n = system.size();
    if n > (i32::MAX / 3) as usize {
        return Err(GpuError::DeviceNotSupported);
    }
    let (alpha, cutoff, energy_shift, force_shift, mode) = match kernel {
        RealSpaceKernel::Wolf {
            alpha,
            cutoff,
            energy_shift,
            force_shift,
        } => (alpha, cutoff, energy_shift, force_shift, 0),
        RealSpaceKernel::Ewald { alpha, cutoff } => (alpha, cutoff, 0.0, 0.0, 1),
    };
    let params = build_coulomb_params(alpha, cutoff, energy_shift, force_shift, &system.cell);
    let cached = ensure_buffers(device, buffers, n.max(1))?;
    if n > 0 {
        sync_charges(device, cached, system)?;
    }
    sync_coulomb_params(device, cached, &params)?;
    Ok(Some(PreparedFusedCoulomb {
        alpha,
        cutoff,
        mode,
    }))
}

/// Complete Coulomb terms after `fused_nonbonded_csr_cell` has already added
/// real-space Coulomb directly into `target_forces_dev`: runs FP64 GPU PME
/// reciprocal forces and GPU Coulomb exclusion/1-4 deltas directly into
/// `target_forces_dev` (zero `cached.forces` write or `add_forces_inplace`).
pub(crate) fn finish_fused_coulomb_on_device(
    accelerator: &GpuAccelerator,
    buffers: &mut Option<CoulombBuffers>,
    shared_positions: &CudaSlice<f64>,
    target_forces_dev: &mut CudaSlice<f64>,
    system: &System,
    prepared: PreparedFusedCoulomb,
) -> Result<(bool, bool), GpuError> {
    let device = &accelerator.device;
    let n = system.size();
    if n == 0 {
        return Ok((false, true));
    }
    let cached = buffers.as_mut().expect("fused Coulomb buffers prepared");

    let used_gpu_pme = if accelerator.gpu_pme && prepared.mode == 1 {
        let mut pme_slot = accelerator.pme_gpu.lock().expect("GPU PME mutex poisoned");
        crate::pme_gpu::add_reciprocal_forces_on_device(
            device,
            &accelerator.profile,
            &mut pme_slot,
            shared_positions,
            &cached.charges,
            target_forces_dev,
            system,
            accelerator.gpu_pme_deterministic,
        )?
    } else {
        false
    };

    let used_gpu_exclusions = if accelerator.gpu_exclusions {
        let cache = ensure_exception_cache(
            &mut cached.exception_cache,
            system,
            prepared.alpha,
            prepared.cutoff,
            prepared.mode,
        );
        if let Some(ref pairs) = cache.pairs {
            let mut excl_state = accelerator
                .coulomb_exclusions
                .lock()
                .expect("GPU Coulomb exclusions mutex poisoned");
            excl_state.add_coulomb_exclusion_deltas_on_device(
                device,
                &accelerator.profile,
                shared_positions,
                &cached.params_dev,
                target_forces_dev,
                n,
                cache.topology_revision,
                cache.coulomb_revision,
                cache.alpha_bits,
                cache.cutoff_bits,
                prepared.mode,
                pairs,
            )?
        } else {
            false
        }
    } else {
        false
    };

    Ok((used_gpu_pme, used_gpu_exclusions))
}

/// Outcome of the force-only device Coulomb evaluation.
pub(crate) struct CoulombForceOutcome {
    pub ran_on_gpu: bool,
    pub used_gpu_pme: bool,
    pub used_gpu_exclusions: bool,
}

/// Apply host-side Coulomb exclusion/1-4 scaling deltas after forces are on CPU.
pub(crate) fn apply_host_coulomb_exclusions(
    buffers: &mut Option<CoulombBuffers>,
    system: &System,
    forces_out: &mut [Vector3D],
) {
    let Some(coulomb) = system.coulomb_potential() else {
        return;
    };
    let Some(kernel) = coulomb.real_space_kernel() else {
        return;
    };
    let (alpha, cutoff, mode) = match kernel {
        RealSpaceKernel::Wolf { alpha, cutoff, .. } => (alpha, cutoff, 0),
        RealSpaceKernel::Ewald { alpha, cutoff } => (alpha, cutoff, 1),
    };
    let _timer = gumol_core::profiling::span("cpu_gpu_coulomb_scales");
    if let Some(cached) = buffers.as_mut() {
        let cache =
            ensure_exception_cache(&mut cached.exception_cache, system, alpha, cutoff, mode);
        if let Some(ref pairs) = cache.pairs {
            gumol_core::energy::apply_coulomb_scale_deltas_forces_only(
                system, kernel, pairs, forces_out,
            );
            return;
        }
    }
    let mut dummy_energy = 0.0;
    let mut dummy_virial = Matrix3::zero();
    correct_scales(system, cutoff, mode == 1, forces_out, &mut dummy_energy, &mut dummy_virial);
}

/// Apply host-side Coulomb exclusion/1-4 scaling force and atomic virial deltas.
pub(crate) fn apply_host_coulomb_exclusions_and_virial(
    buffers: &mut Option<CoulombBuffers>,
    system: &System,
    forces_out: &mut [Vector3D],
) -> Matrix3 {
    let Some(coulomb) = system.coulomb_potential() else {
        return Matrix3::zero();
    };
    let Some(kernel) = coulomb.real_space_kernel() else {
        return Matrix3::zero();
    };
    let (alpha, cutoff, mode) = match kernel {
        RealSpaceKernel::Wolf { alpha, cutoff, .. } => (alpha, cutoff, 0),
        RealSpaceKernel::Ewald { alpha, cutoff } => (alpha, cutoff, 1),
    };
    let _timer = gumol_core::profiling::span("cpu_gpu_coulomb_scales");
    if let Some(cached) = buffers.as_mut() {
        let cache =
            ensure_exception_cache(&mut cached.exception_cache, system, alpha, cutoff, mode);
        if let Some(ref pairs) = cache.pairs {
            return gumol_core::energy::apply_coulomb_scale_deltas_forces_and_virial(
                system, kernel, pairs, forces_out,
            );
        }
    }
    let mut dummy_energy = 0.0;
    let mut virial = Matrix3::zero();
    correct_scales(system, cutoff, mode == 1, forces_out, &mut dummy_energy, &mut virial);
    virial
}

/// Real-space Coulomb + optional FP64 GPU SPME + optional GPU Coulomb exclusions,
/// computing both device forces (added into `target_forces_dev`) and exact
/// deterministic block-reduced atomic virial contributions in a single pass.
pub(crate) fn evaluate_forces_and_virial_fused_into_device(
    accelerator: &GpuAccelerator,
    buffers: &mut Option<CoulombBuffers>,
    shared_positions: &CudaSlice<f64>,
    target_forces_dev: &mut CudaSlice<f64>,
    system: &System,
) -> Result<(CoulombForceOutcome, Matrix3), GpuError> {
    let device = &accelerator.device;
    let Some(coulomb) = system.coulomb_potential() else {
        return Ok((
            CoulombForceOutcome {
                ran_on_gpu: false,
                used_gpu_pme: false,
                used_gpu_exclusions: false,
            },
            Matrix3::zero(),
        ));
    };
    let Some(kernel) = coulomb.real_space_kernel() else {
        return Ok((
            CoulombForceOutcome {
                ran_on_gpu: false,
                used_gpu_pme: false,
                used_gpu_exclusions: false,
            },
            Matrix3::zero(),
        ));
    };

    let n = system.size();
    if n == 0 {
        return Ok((
            CoulombForceOutcome {
                ran_on_gpu: true,
                used_gpu_pme: false,
                used_gpu_exclusions: true,
            },
            Matrix3::zero(),
        ));
    }
    if n > (i32::MAX / 3) as usize {
        return Err(GpuError::DeviceNotSupported);
    }

    let device_timer = gumol_core::profiling::span("gpu_real_space_coulomb_path");
    let (alpha, cutoff, energy_shift, force_shift, mode) = match kernel {
        RealSpaceKernel::Wolf {
            alpha,
            cutoff,
            energy_shift,
            force_shift,
        } => (alpha, cutoff, energy_shift, force_shift, 0),
        RealSpaceKernel::Ewald { alpha, cutoff } => (alpha, cutoff, 0.0, 0.0, 1),
    };
    let params = build_coulomb_params(alpha, cutoff, energy_shift, force_shift, &system.cell);

    let cached = ensure_buffers(device, buffers, n)?;
    sync_charges(device, cached, system)?;
    sync_coulomb_params(device, cached, &params)?;

    let mut total_virial = {
        let mut adjacency_guard;
        let mut verlet_guard;
        let neighbors = if accelerator.coulomb_neighbors {
            if let Some(list) = system.neighbor_list() {
                if accelerator.gpu_neighbors && list.cutoff() >= cutoff {
                    verlet_guard = accelerator.verlet.lock().expect("GPU Verlet mutex poisoned");
                    Some(verlet_guard.for_system(
                        device,
                        &accelerator.profile,
                        shared_positions,
                        system,
                        cutoff,
                    )?)
                } else if list.covers(system, cutoff) {
                    adjacency_guard =
                        accelerator.neighbors.lock().expect("GPU neighbor mutex poisoned");
                    Some(adjacency_guard.for_list(device, list)?)
                } else {
                    None
                }
            } else {
                None
            }
        } else {
            None
        };
        kernels::launch_coulomb_forces_and_virial(
            device,
            &accelerator.profile,
            shared_positions,
            &cached.charges,
            &mut cached.forces,
            &cached.params_dev,
            n,
            mode,
            neighbors,
            &mut cached.virial_scratch,
        )?
    };

    let used_gpu_pme = if accelerator.gpu_pme && mode == 1 {
        let mut pme_slot = accelerator.pme_gpu.lock().expect("GPU PME mutex poisoned");
        match crate::pme_gpu::add_reciprocal_forces_and_virial_on_device(
            device,
            &accelerator.profile,
            &mut pme_slot,
            shared_positions,
            &cached.charges,
            &mut cached.forces,
            system,
            accelerator.gpu_pme_deterministic,
        )? {
            Some(v_recip) => {
                total_virial += v_recip;
                true
            }
            None => false,
        }
    } else {
        false
    };

    let used_gpu_exclusions = if accelerator.gpu_exclusions {
        let cache =
            ensure_exception_cache(&mut cached.exception_cache, system, alpha, cutoff, mode);
        if let Some(ref pairs) = cache.pairs {
            let mut excl_state = accelerator
                .coulomb_exclusions
                .lock()
                .expect("GPU Coulomb exclusions mutex poisoned");
            match excl_state.add_coulomb_exclusion_deltas_and_virial_on_device(
                device,
                &accelerator.profile,
                shared_positions,
                &cached.params_dev,
                &mut cached.forces,
                n,
                cache.topology_revision,
                cache.coulomb_revision,
                cache.alpha_bits,
                cache.cutoff_bits,
                mode,
                pairs,
            )? {
                Some(v_excl) => {
                    total_virial += v_excl;
                    true
                }
                None => false,
            }
        } else {
            false
        }
    } else {
        false
    };

    crate::bonded::add_forces_inplace(
        device,
        &accelerator.profile,
        target_forces_dev,
        &cached.forces,
        n,
    )?;
    drop(device_timer);

    Ok((
        CoulombForceOutcome {
            ran_on_gpu: true,
            used_gpu_pme,
            used_gpu_exclusions,
        },
        total_virial,
    ))
}

/// Force-only real-space Coulomb + optional FP64 GPU PME + optional GPU Coulomb exclusions,
/// fused directly onto `target_forces_dev` on device without a separate DtoH copy.
///
/// When `used_gpu_exclusions` is false, the caller must invoke
/// [`apply_host_coulomb_exclusions`] after downloading `target_forces_dev`.
/// When `used_gpu_pme` is false, the caller must invoke `coulomb.add_reciprocal_forces`.
pub(crate) fn evaluate_forces_fused_into_device(
    accelerator: &GpuAccelerator,
    buffers: &mut Option<CoulombBuffers>,
    shared_positions: &CudaSlice<f64>,
    target_forces_dev: &mut CudaSlice<f64>,
    system: &System,
) -> Result<CoulombForceOutcome, GpuError> {
    let device = &accelerator.device;
    let Some(coulomb) = system.coulomb_potential() else {
        return Ok(CoulombForceOutcome {
            ran_on_gpu: false,
            used_gpu_pme: false,
            used_gpu_exclusions: false,
        });
    };
    let Some(kernel) = coulomb.real_space_kernel() else {
        return Ok(CoulombForceOutcome {
            ran_on_gpu: false,
            used_gpu_pme: false,
            used_gpu_exclusions: false,
        });
    };

    let n = system.size();
    if n == 0 {
        return Ok(CoulombForceOutcome {
            ran_on_gpu: true,
            used_gpu_pme: false,
            used_gpu_exclusions: true,
        });
    }
    if n > (i32::MAX / 3) as usize {
        return Err(GpuError::DeviceNotSupported);
    }

    let device_timer = gumol_core::profiling::span("gpu_real_space_coulomb_path");
    let (alpha, cutoff, energy_shift, force_shift, mode) = match kernel {
        RealSpaceKernel::Wolf {
            alpha,
            cutoff,
            energy_shift,
            force_shift,
        } => (alpha, cutoff, energy_shift, force_shift, 0),
        RealSpaceKernel::Ewald { alpha, cutoff } => (alpha, cutoff, 0.0, 0.0, 1),
    };
    let params = build_coulomb_params(alpha, cutoff, energy_shift, force_shift, &system.cell);

    let cached = ensure_buffers(device, buffers, n)?;
    sync_charges(device, cached, system)?;
    sync_coulomb_params(device, cached, &params)?;

    {
        let mut adjacency_guard;
        let mut verlet_guard;
        let neighbors = if accelerator.coulomb_neighbors {
            if let Some(list) = system.neighbor_list() {
                if accelerator.gpu_neighbors && list.cutoff() >= cutoff {
                    verlet_guard = accelerator.verlet.lock().expect("GPU Verlet mutex poisoned");
                    Some(verlet_guard.for_system(
                        device,
                        &accelerator.profile,
                        shared_positions,
                        system,
                        cutoff,
                    )?)
                } else if list.covers(system, cutoff) {
                    adjacency_guard =
                        accelerator.neighbors.lock().expect("GPU neighbor mutex poisoned");
                    Some(adjacency_guard.for_list(device, list)?)
                } else {
                    None
                }
            } else {
                None
            }
        } else {
            None
        };
        kernels::launch_coulomb_forces_only(
            device,
            &accelerator.profile,
            shared_positions,
            &cached.charges,
            &mut cached.forces,
            &cached.params_dev,
            n,
            mode,
            neighbors,
        )?;
    }

    let used_gpu_pme = if accelerator.gpu_pme && mode == 1 {
        let mut pme_slot = accelerator.pme_gpu.lock().expect("GPU PME mutex poisoned");
        crate::pme_gpu::add_reciprocal_forces_on_device(
            device,
            &accelerator.profile,
            &mut pme_slot,
            shared_positions,
            &cached.charges,
            &mut cached.forces,
            system,
            accelerator.gpu_pme_deterministic,
        )?
    } else {
        false
    };

    let used_gpu_exclusions = if accelerator.gpu_exclusions {
        let cache =
            ensure_exception_cache(&mut cached.exception_cache, system, alpha, cutoff, mode);
        if let Some(ref pairs) = cache.pairs {
            let mut excl_state = accelerator
                .coulomb_exclusions
                .lock()
                .expect("GPU Coulomb exclusions mutex poisoned");
            excl_state.add_coulomb_exclusion_deltas_on_device(
                device,
                &accelerator.profile,
                shared_positions,
                &cached.params_dev,
                &mut cached.forces,
                n,
                cache.topology_revision,
                cache.coulomb_revision,
                cache.alpha_bits,
                cache.cutoff_bits,
                mode,
                pairs,
            )?
        } else {
            false
        }
    } else {
        false
    };

    crate::bonded::add_forces_inplace(
        device,
        &accelerator.profile,
        target_forces_dev,
        &cached.forces,
        n,
    )?;
    drop(device_timer);

    Ok(CoulombForceOutcome {
        ran_on_gpu: true,
        used_gpu_pme,
        used_gpu_exclusions,
    })
}

/// Force-only real-space Coulomb fast path for MD integration.
///
/// Reuses device positions uploaded by the pair kernel when supplied, caches
/// static device charges and host exception tuples by `topology_revision`,
/// launches the force-only CUDA kernel (skipping energy/virial writes and DtoH
/// copies), and omits reciprocal energy/virial calls. Supports both orthorhombic
/// and triclinic unit cells.
pub(crate) fn evaluate_forces_into(
    accelerator: &GpuAccelerator,
    buffers: &mut Option<CoulombBuffers>,
    shared_positions: Option<&CudaSlice<f64>>,
    system: &System,
    forces_out: &mut [Vector3D],
) -> Result<(bool, bool), GpuError> {
    let device = &accelerator.device;
    let Some(coulomb) = system.coulomb_potential() else {
        return Ok((false, false));
    };
    let Some(kernel) = coulomb.real_space_kernel() else {
        return Ok((false, false));
    };

    let n = system.size();
    assert_eq!(forces_out.len(), n);
    if n == 0 {
        return Ok((true, false));
    }
    if n > (i32::MAX / 3) as usize {
        return Err(GpuError::DeviceNotSupported);
    }

    let device_timer = gumol_core::profiling::span("gpu_real_space_coulomb_path");
    let (alpha, cutoff, energy_shift, force_shift, mode) = match kernel {
        RealSpaceKernel::Wolf {
            alpha,
            cutoff,
            energy_shift,
            force_shift,
        } => (alpha, cutoff, energy_shift, force_shift, 0),
        RealSpaceKernel::Ewald { alpha, cutoff } => (alpha, cutoff, 0.0, 0.0, 1),
    };
    let params = build_coulomb_params(alpha, cutoff, energy_shift, force_shift, &system.cell);

    let cached = ensure_buffers(device, buffers, n)?;
    if shared_positions.is_none() {
        cached.host_positions.clear();
        for pos in system.particles().position {
            cached.host_positions.push(pos[0]);
            cached.host_positions.push(pos[1]);
            cached.host_positions.push(pos[2]);
        }
        device
            .htod_sync_copy_into(&cached.host_positions, &mut cached.positions)
            .map_err(|error| GpuError::Driver(error.to_string()))?;
    }
    sync_charges(device, cached, system)?;
    sync_coulomb_params(device, cached, &params)?;
    let positions_dev: &CudaSlice<f64> = shared_positions.unwrap_or(&cached.positions);

    let (force_flat, used_gpu_pme, used_gpu_exclusions) = {
        let mut adjacency_guard;
        let mut verlet_guard;
        let neighbors = if accelerator.coulomb_neighbors {
            if let Some(list) = system.neighbor_list() {
                if accelerator.gpu_neighbors && list.cutoff() >= cutoff {
                    verlet_guard = accelerator.verlet.lock().expect("GPU Verlet mutex poisoned");
                    Some(verlet_guard.for_system(
                        device,
                        &accelerator.profile,
                        positions_dev,
                        system,
                        cutoff,
                    )?)
                } else if list.covers(system, cutoff) {
                    adjacency_guard =
                        accelerator.neighbors.lock().expect("GPU neighbor mutex poisoned");
                    Some(adjacency_guard.for_list(device, list)?)
                } else {
                    None
                }
            } else {
                None
            }
        } else {
            None
        };
        kernels::launch_coulomb_forces_only(
            device,
            &accelerator.profile,
            positions_dev,
            &cached.charges,
            &mut cached.forces,
            &cached.params_dev,
            n,
            mode,
            neighbors,
        )?;

        let used_gpu_pme = if accelerator.gpu_pme && mode == 1 {
            let mut pme_slot = accelerator.pme_gpu.lock().expect("GPU PME mutex poisoned");
            crate::pme_gpu::add_reciprocal_forces_on_device(
                device,
                &accelerator.profile,
                &mut pme_slot,
                positions_dev,
                &cached.charges,
                &mut cached.forces,
                system,
                accelerator.gpu_pme_deterministic,
            )?
        } else {
            false
        };

        let used_gpu_exclusions = if accelerator.gpu_exclusions {
            let cache =
                ensure_exception_cache(&mut cached.exception_cache, system, alpha, cutoff, mode);
            if let Some(ref pairs) = cache.pairs {
                let mut excl_state = accelerator
                    .coulomb_exclusions
                    .lock()
                    .expect("GPU Coulomb exclusions mutex poisoned");
                excl_state.add_coulomb_exclusion_deltas_on_device(
                    device,
                    &accelerator.profile,
                    positions_dev,
                    &cached.params_dev,
                    &mut cached.forces,
                    n,
                    cache.topology_revision,
                    cache.coulomb_revision,
                    cache.alpha_bits,
                    cache.cutoff_bits,
                    mode,
                    pairs,
                )?
            } else {
                false
            }
        } else {
            false
        };

        let forces = device
            .dtoh_sync_copy(&cached.forces)
            .map_err(|error| GpuError::Driver(error.to_string()))?;
        (forces, used_gpu_pme, used_gpu_exclusions)
    };
    drop(device_timer);

    for (dst, chunk) in forces_out.iter_mut().zip(force_flat.chunks_exact(3)) {
        *dst += Vector3D::new(chunk[0], chunk[1], chunk[2]);
    }

    if !used_gpu_exclusions {
        let _timer = gumol_core::profiling::span("cpu_gpu_coulomb_scales");
        let cache =
            ensure_exception_cache(&mut cached.exception_cache, system, alpha, cutoff, mode);
        if let Some(ref pairs) = cache.pairs {
            gumol_core::energy::apply_coulomb_scale_deltas_forces_only(
                system, kernel, pairs, forces_out,
            );
        } else {
            let mut dummy_energy = 0.0;
            let mut dummy_virial = Matrix3::zero();
            correct_scales(
                system,
                cutoff,
                mode == 1,
                forces_out,
                &mut dummy_energy,
                &mut dummy_virial,
            );
        }
    }
    if !used_gpu_pme {
        coulomb.add_reciprocal_forces(system, forces_out);
    }
    Ok((true, used_gpu_pme))
}

/// `None` means this configuration stays on the CPU solver.
pub(crate) fn evaluate(
    accelerator: &GpuAccelerator,
    buffers: &mut Option<CoulombBuffers>,
    system: &System,
) -> Result<Option<CoulombDeviceOutput>, GpuError> {
    let device = &accelerator.device;
    let Some(coulomb) = system.coulomb_potential() else {
        return Ok(None);
    };
    let Some(kernel) = coulomb.real_space_kernel() else {
        return Ok(None);
    };

    let n = system.size();
    if n == 0 {
        return Ok(Some(CoulombDeviceOutput {
            forces: Vec::new(),
            energy: 0.0,
            virial: Matrix3::zero(),
        }));
    }

    let device_timer = gumol_core::profiling::span("gpu_real_space_coulomb_path");
    let (alpha, cutoff, energy_shift, force_shift, mode) = match kernel {
        RealSpaceKernel::Wolf {
            alpha,
            cutoff,
            energy_shift,
            force_shift,
        } => (alpha, cutoff, energy_shift, force_shift, 0),
        RealSpaceKernel::Ewald { alpha, cutoff } => (alpha, cutoff, 0.0, 0.0, 1),
    };
    let params = build_coulomb_params(alpha, cutoff, energy_shift, force_shift, &system.cell);

    let cached = ensure_buffers(device, buffers, n)?;
    cached.host_positions.clear();
    for pos in system.particles().position {
        cached.host_positions.push(pos[0]);
        cached.host_positions.push(pos[1]);
        cached.host_positions.push(pos[2]);
    }
    device
        .htod_sync_copy_into(&cached.host_positions, &mut cached.positions)
        .map_err(|error| GpuError::Driver(error.to_string()))?;
    sync_charges(device, cached, system)?;
    sync_coulomb_params(device, cached, &params)?;

    let force_flat = {
        let mut adjacency_guard;
        let mut verlet_guard;
        let neighbors = if accelerator.coulomb_neighbors {
            if let Some(list) = system.neighbor_list() {
                if list.covers(system, cutoff) {
                    adjacency_guard =
                        accelerator.neighbors.lock().expect("GPU neighbor mutex poisoned");
                    Some(adjacency_guard.for_list(device, list)?)
                } else if list.is_host_stale()
                    && accelerator.gpu_neighbors
                    && list.cutoff() >= cutoff
                {
                    verlet_guard = accelerator.verlet.lock().expect("GPU Verlet mutex poisoned");
                    Some(verlet_guard.for_system(
                        device,
                        &accelerator.profile,
                        &cached.positions,
                        system,
                        cutoff,
                    )?)
                } else {
                    None
                }
            } else {
                None
            }
        } else {
            None
        };
        kernels::launch_coulomb(
            device,
            &accelerator.profile,
            &cached.positions,
            &cached.charges,
            &mut cached.forces,
            &mut cached.energy,
            &mut cached.virial,
            &cached.params_dev,
            n,
            mode,
            neighbors,
        )?;

        device
            .dtoh_sync_copy(&cached.forces)
            .map_err(|error| GpuError::Driver(error.to_string()))?
    };
    let energy_flat = device
        .dtoh_sync_copy(&cached.energy)
        .map_err(|error| GpuError::Driver(error.to_string()))?;
    let virial_flat = device
        .dtoh_sync_copy(&cached.virial)
        .map_err(|error| GpuError::Driver(error.to_string()))?;

    drop(device_timer);
    let mut forces: Vec<Vector3D> = force_flat
        .chunks_exact(3)
        .map(|chunk| Vector3D::new(chunk[0], chunk[1], chunk[2]))
        .collect();
    let mut energy: f64 = energy_flat.iter().sum();
    let mut virial = Matrix3::zero();
    for atom in virial_flat.chunks_exact(9) {
        virial += Matrix3::new([
            [atom[0], atom[1], atom[2]],
            [atom[3], atom[4], atom[5]],
            [atom[6], atom[7], atom[8]],
        ]);
    }

    {
        let _timer = gumol_core::profiling::span("cpu_gpu_coulomb_scales");
        correct_scales(system, cutoff, mode == 1, &mut forces, &mut energy, &mut virial);
    }
    let mut reciprocal = vec![Vector3D::zero(); n];
    coulomb.add_reciprocal_forces(system, &mut reciprocal);
    for (force, extra) in forces.iter_mut().zip(reciprocal) {
        *force += extra;
    }
    energy += coulomb.reciprocal_energy(system);
    virial += coulomb.reciprocal_atomic_virial(system);

    Ok(Some(CoulombDeviceOutput {
        forces,
        energy,
        virial,
    }))
}

/// Replace scale-1 device pairs with the CPU solver's scale.
#[allow(clippy::float_cmp)]
fn correct_scales(
    system: &System,
    cutoff: f64,
    ewald_exceptions: bool,
    forces: &mut [Vector3D],
    energy: &mut f64,
    virial: &mut Matrix3,
) {
    let Some(coulomb) = system.coulomb_potential() else {
        return;
    };
    let charges = &system.particles().charge;
    let mut correct_pair = |i: usize, j: usize| {
        let qi = charges[i];
        let qj = charges[j];
        if qi == 0.0 || qj == 0.0 {
            return;
        }
        let scale = coulomb.coulomb_scale(system, i, j);
        if scale == 1.0 {
            return;
        }
        let rij = system.nearest_image(i, j);
        let distance = rij.norm();
        if (!ewald_exceptions && distance > cutoff) || distance < 1e-12 {
            return;
        }
        let (energy_delta, force_scalar) = coulomb.real_space_scale_delta(qi * qj, distance, scale);
        *energy += energy_delta;
        let force = force_scalar * rij;
        forces[i] += force;
        forces[j] -= force;
        *virial += force.tensorial(&rij);
    };
    if let Some(pairs) = coulomb.real_space_exception_pairs(system) {
        for (i, j) in pairs {
            correct_pair(i, j);
        }
    } else {
        for i in 0..system.size() {
            for j in (i + 1)..system.size() {
                correct_pair(i, j);
            }
        }
    }
}

/// Whether a real-space Coulomb kernel can run for this system.
pub fn coulomb_gpu_compatible(system: &System) -> bool {
    system
        .coulomb_potential()
        .and_then(|coulomb| coulomb.real_space_kernel())
        .is_some()
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use super::*;
    use gumol_core::{Ewald, Molecule, Particle, SharedEwald, UnitCell};

    #[test]
    fn device_neighbors_follow_periodic_motion_and_rebuilds() {
        let mut gpu = match GpuAccelerator::new() {
            Ok(gpu) => gpu,
            Err(error) => {
                assert_ne!(
                    std::env::var("GUMOL_REQUIRE_GPU").as_deref(),
                    Ok("1"),
                    "CUDA required: {error}"
                );
                eprintln!("SKIPPED CUDA execution: {error}");
                return;
            }
        };
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        for (x, charge) in [(0.0, 1.0), (20.0, -1.0)] {
            let mut ion = Particle::new("ion");
            ion.position[0] = x;
            ion.charge = charge;
            system.add_molecule(Molecule::new(ion));
        }
        system.set_coulomb_potential(Box::new(gumol_core::Wolf::new(8.0)));
        system.enable_neighbor_list();
        let mut compare = |s: &System, expected_generation| {
            gpu.set_coulomb_neighbor_list(false);
            let dense = gpu.evaluate_coulomb(s).unwrap().unwrap();
            gpu.set_coulomb_neighbor_list(true);
            let sparse = gpu.evaluate_coulomb(s).unwrap().unwrap();
            assert_eq!(gpu.neighbors.lock().unwrap().generation, expected_generation);
            assert_eq!(sparse.forces, dense.forces);
            assert_eq!(sparse.energy, dense.energy);
            assert_eq!(sparse.virial, dense.virial);
            sparse.forces[0][0]
        };
        let generation = system.neighbor_list().unwrap().generation();
        assert_eq!(system.neighbor_list().unwrap().npairs(), 0);
        assert_eq!(compare(&system, generation), 0.0);
        // Move into range across the periodic face without first updating the list.
        system.particles_mut().position[1][0] = 37.0;
        assert_ne!(compare(&system, generation), 0.0);
        system.update_neighbor_list();
        let rebuilt = system.neighbor_list().unwrap().generation();
        assert_ne!(rebuilt, generation);
        assert_ne!(compare(&system, rebuilt), 0.0);
        system.particles_mut().position[1][0] = 37.5;
        assert_ne!(compare(&system, rebuilt), 0.0);
        // A different system with the same size must replace the cached adjacency.
        let mut other = system.clone();
        other.particles_mut().position[1][0] = 16.0;
        other.update_neighbor_list();
        assert_eq!(compare(&other, other.neighbor_list().unwrap().generation()), 0.0);
        assert_ne!(compare(&system, rebuilt), 0.0);
    }

    #[test]
    fn host_sparse_corrections_match_dense_energy_forces_and_virial() {
        use gumol_core::PairRestriction;
        let mut system = System::with_cell(UnitCell::cubic(50.0));
        for group in 0..2 {
            let mut molecule = Molecule::new(Particle::new("C"));
            for i in 0..4 {
                molecule.add_particle_bonded_to(i, Particle::new("C"));
            }
            system.add_molecule(molecule);
            for i in 0..5 {
                let atom = group * 5 + i;
                system.particles_mut().position[atom] =
                    Vector3D::new(2.0 * i as f64 + 16.0 * group as f64, i as f64 * 0.2, 1.0);
                system.particles_mut().charge[atom] = if atom == 9 {
                    0.0
                } else if atom % 2 == 0 {
                    0.6
                } else {
                    -0.4
                };
            }
        }
        let _ = system.add_bond(0, 4);
        for restriction in [
            PairRestriction::None,
            PairRestriction::InterMolecular,
            PairRestriction::IntraMolecular,
            PairRestriction::Exclude12,
            PairRestriction::Exclude13,
            PairRestriction::Exclude14,
            PairRestriction::Scale14(0.5),
        ] {
            let mut ewald = Ewald::new(10.0, 12, 0.3);
            ewald.set_restriction(restriction);
            ewald.set_coulomb_pair_scales(HashMap::from([
                ((0, 1), 0.9),
                ((8, 0), 0.4),
                ((5, 8), 0.7),
                ((5, 9), 0.2),
                ((1, 7), 1.0),
            ]));
            system.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));
            for outside in [false, true] {
                let (mut force, mut energy, mut virial) =
                    (vec![Vector3D::zero(); 10], 0.0, Matrix3::zero());
                correct_scales(&system, 10.0, outside, &mut force, &mut energy, &mut virial);
                let (mut expected_force, mut expected_energy, mut expected_virial) =
                    (vec![Vector3D::zero(); 10], 0.0, Matrix3::zero());
                let solver = system.coulomb_potential().unwrap();
                for i in 0..10 {
                    for j in (i + 1)..10 {
                        let qi = system.particles().charge[i];
                        let qj = system.particles().charge[j];
                        let scale = solver.coulomb_scale(&system, i, j);
                        if qi == 0.0 || qj == 0.0 || scale == 1.0 {
                            continue;
                        }
                        let rij = system.nearest_image(i, j);
                        let distance = rij.norm();
                        if (!outside && distance > 10.0) || distance < 1e-12 {
                            continue;
                        }
                        let (e, f) = solver.real_space_scale_delta(qi * qj, distance, scale);
                        expected_energy += e;
                        let f = f * rij;
                        expected_force[i] += f;
                        expected_force[j] -= f;
                        expected_virial += f.tensorial(&rij);
                    }
                }
                assert_eq!(force, expected_force, "{restriction:?}");
                assert_eq!(energy, expected_energy, "{restriction:?}");
                assert_eq!(virial, expected_virial, "{restriction:?}");
            }
        }
    }

    #[test]
    fn host_ewald_exception_is_corrected_beyond_device_cutoff() {
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        let mut a = Particle::new("A");
        a.position = Vector3D::new(15.0, 1.0, 1.0);
        a.charge = 0.6;
        let mut b = Particle::new("B");
        b.charge = -0.4;
        system.add_molecule(Molecule::new(a));
        system.add_molecule(Molecule::new(b));
        let mut ewald = Ewald::new(10.0, 12, 0.3);
        ewald.set_coulomb_pair_scales(HashMap::from([((0, 1), 0.4)]));
        system.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));
        let mut forces = vec![Vector3D::zero(); 2];
        let mut energy = 0.0;
        let mut virial = Matrix3::zero();
        correct_scales(&system, 10.0, true, &mut forces, &mut energy, &mut virial);
        assert!((energy - 0.0013278911286200602).abs() < 1e-12);
        let expected = [
            0.00008774610882064069,
            0.000005849740588042712,
            0.000005849740588042712,
        ];
        let vector = [15.0, 1.0, 1.0];
        for axis in 0..3 {
            assert!((forces[0][axis] - expected[axis]).abs() < 1e-12);
            assert!((forces[0][axis] + forces[1][axis]).abs() < 1e-12);
            for other in 0..3 {
                assert!((virial[axis][other] - expected[axis] * vector[other]).abs() < 1e-10);
            }
        }
        // The cutoff-limited mode must not apply an out-of-cutoff correction.
        let mut cutoff_forces = vec![Vector3D::zero(); 2];
        let mut cutoff_energy = 0.0;
        let mut cutoff_virial = Matrix3::zero();
        correct_scales(
            &system,
            10.0,
            false,
            &mut cutoff_forces,
            &mut cutoff_energy,
            &mut cutoff_virial,
        );
        assert_eq!(cutoff_energy, 0.0);
        assert_eq!(cutoff_forces, vec![Vector3D::zero(); 2]);
        assert_eq!(cutoff_virial, Matrix3::zero());
    }
}
