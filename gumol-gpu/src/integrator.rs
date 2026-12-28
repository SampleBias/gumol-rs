// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Deterministic FP64 GPU-resident Velocity-Verlet integrator and CSVR
//! velocity-rescaling helpers.
//!
//! Keeps `positions`, `velocities`, `accelerations`, and `forces` on the device
//! across fixed-cell NVT steps so non-frame steps transfer only ~11 KB over
//! PCIe (constraint status/max error and block kinetic-energy partial sums)
//! instead of ~45 MB/step of full-system coordinate/velocity/force copies.
//!
//! Every kernel avoids floating-point atomics and sums kinetic-energy blocks
//! in canonical block index order on the host, preserving bit-exact
//! deterministic restarts under CPU PME.

use std::sync::Arc;

use cudarc::driver::{CudaDevice, CudaSlice, DeviceSlice, LaunchAsync, LaunchConfig};
use gumol_core::{UnitCell, Vector3D};

use crate::kernels;
use crate::profile::GpuProfile;
use crate::GpuError;

const MODULE_NAME: &str = "gumol_integrator";

const INTEGRATOR_KERNEL_SRC: &str = r#"
// First half of Velocity-Verlet:
//   prev_pos = pos;
//   prev_vel = vel;
//   vel += 0.5 * dt * accel;
//   pos += vel * dt;
//   unconstrained_pos = pos;
extern "C" __global__ void gpu_vv_first_half(
    double* __restrict__ pos,
    double* __restrict__ prev_pos,
    double* __restrict__ prev_vel,
    double* __restrict__ unconstrained_pos,
    double* __restrict__ vel,
    const double* __restrict__ accel,
    const double dt,
    const int n
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    long long base = (long long)i * 3LL;
    double half_dt = 0.5 * dt;

    double px = pos[base];
    double py = pos[base + 1];
    double pz = pos[base + 2];
    prev_pos[base]     = px;
    prev_pos[base + 1] = py;
    prev_pos[base + 2] = pz;

    double vx = vel[base];
    double vy = vel[base + 1];
    double vz = vel[base + 2];
    prev_vel[base]     = vx;
    prev_vel[base + 1] = vy;
    prev_vel[base + 2] = vz;

    vx += half_dt * accel[base];
    vy += half_dt * accel[base + 1];
    vz += half_dt * accel[base + 2];
    vel[base]     = vx;
    vel[base + 1] = vy;
    vel[base + 2] = vz;

    px += vx * dt;
    py += vy * dt;
    pz += vz * dt;
    pos[base]     = px;
    pos[base + 1] = py;
    pos[base + 2] = pz;

    unconstrained_pos[base]     = px;
    unconstrained_pos[base + 1] = py;
    unconstrained_pos[base + 2] = pz;
}

// Half-step velocity correction after position constraint projection:
//   vel += (pos - unconstrained_pos) / dt;
extern "C" __global__ void gpu_vv_correct_half_step_vel(
    const double* __restrict__ pos,
    const double* __restrict__ unconstrained_pos,
    double* __restrict__ vel,
    const double dt,
    const int n
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    long long base = (long long)i * 3LL;
    vel[base]     += (pos[base]     - unconstrained_pos[base])     / dt;
    vel[base + 1] += (pos[base + 1] - unconstrained_pos[base + 1]) / dt;
    vel[base + 2] += (pos[base + 2] - unconstrained_pos[base + 2]) / dt;
}

// Second half of Velocity-Verlet:
//   prev_accel = accel;
//   accel = (mass > 0) ? (forces / mass) : 0;
//   vel += 0.5 * dt * accel;
extern "C" __global__ void gpu_vv_second_half(
    const double* __restrict__ forces,
    const double* __restrict__ masses,
    double* __restrict__ accel,
    double* __restrict__ prev_accel,
    double* __restrict__ vel,
    const double dt,
    const int n
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    long long base = (long long)i * 3LL;
    prev_accel[base]     = accel[base];
    prev_accel[base + 1] = accel[base + 1];
    prev_accel[base + 2] = accel[base + 2];

    double m = masses[i];
    double ax = 0.0, ay = 0.0, az = 0.0;
    if (m > 0.0) {
        ax = forces[base]     / m;
        ay = forces[base + 1] / m;
        az = forces[base + 2] / m;
    }
    accel[base]     = ax;
    accel[base + 1] = ay;
    accel[base + 2] = az;

    double half_dt = 0.5 * dt;
    vel[base]     += half_dt * ax;
    vel[base + 1] += half_dt * ay;
    vel[base + 2] += half_dt * az;
}

// Deterministic per-block binary-tree reduction for kinetic energy:
//   0.5 * sum_i mass[i] * (vx^2 + vy^2 + vz^2)
// Zero FP atomics; host sums `block_sums[0..gridDim.x]` in canonical order.
extern "C" __global__ void gpu_kinetic_energy_blocks(
    const double* __restrict__ vel,
    const double* __restrict__ masses,
    double* __restrict__ block_sums,
    const int n
) {
    extern __shared__ double sdata[];
    int tid = threadIdx.x;
    int i = blockIdx.x * blockDim.x + tid;
    double ke = 0.0;
    if (i < n) {
        long long base = (long long)i * 3LL;
        double vx = vel[base];
        double vy = vel[base + 1];
        double vz = vel[base + 2];
        ke = 0.5 * masses[i] * (vx * vx + vy * vy + vz * vz);
    }
    sdata[tid] = ke;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (tid < s) {
            sdata[tid] += sdata[tid + s];
        }
        __syncthreads();
    }
    if (tid == 0) {
        block_sums[blockIdx.x] = sdata[0];
    }
}

// Uniform velocity rescaling for CSVR / Berendsen thermostat:
//   vel *= alpha;
extern "C" __global__ void gpu_scale_velocities(
    double* __restrict__ vel,
    const double alpha,
    const int n
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    long long base = (long long)i * 3LL;
    vel[base]     *= alpha;
    vel[base + 1] *= alpha;
    vel[base + 2] *= alpha;
}
"#;

fn load_integrator_kernels(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func(MODULE_NAME, "gpu_vv_first_half")
        && device.has_func(MODULE_NAME, "gpu_vv_correct_half_step_vel")
        && device.has_func(MODULE_NAME, "gpu_vv_second_half")
        && device.has_func(MODULE_NAME, "gpu_kinetic_energy_blocks")
        && device.has_func(MODULE_NAME, "gpu_scale_velocities")
    {
        return Ok(());
    }
    let ptx = kernels::compile_kernel(INTEGRATOR_KERNEL_SRC, profile)?;
    device
        .load_ptx(
            ptx,
            MODULE_NAME,
            &[
                "gpu_vv_first_half",
                "gpu_vv_correct_half_step_vel",
                "gpu_vv_second_half",
                "gpu_kinetic_energy_blocks",
                "gpu_scale_velocities",
            ],
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

fn reduction_block_size(profile: &GpuProfile) -> u32 {
    let clamped = profile.block_size.clamp(32, 256);
    clamped.next_power_of_two().min(256)
}

fn pack_vectors(src: &[Vector3D], dst: &mut Vec<f64>) {
    dst.clear();
    dst.reserve(src.len() * 3);
    for v in src {
        dst.push(v[0]);
        dst.push(v[1]);
        dst.push(v[2]);
    }
}

fn unpack_vectors(src: &[f64], dst: &mut [Vector3D]) {
    for (v, &[x, y, z]) in dst.iter_mut().zip(src.as_chunks::<3>().0) {
        *v = Vector3D::new(x, y, z);
    }
}

fn ensure_zeros(
    device: &Arc<CudaDevice>,
    slot: &mut Option<CudaSlice<f64>>,
    len: usize,
) -> Result<(), GpuError> {
    if slot.as_ref().is_none_or(|b| b.len() != len) {
        *slot = Some(device.alloc_zeros::<f64>(len).map_err(|e| GpuError::Driver(e.to_string()))?);
    }
    Ok(())
}

fn upload_exact(
    device: &Arc<CudaDevice>,
    slot: &mut Option<CudaSlice<f64>>,
    data: &[f64],
) -> Result<(), GpuError> {
    match slot {
        Some(buf) if buf.len() == data.len() => device
            .htod_sync_copy_into(data, buf)
            .map_err(|e| GpuError::Driver(e.to_string())),
        _ => {
            *slot = Some(device.htod_sync_copy(data).map_err(|e| GpuError::Driver(e.to_string()))?);
            Ok(())
        }
    }
}

/// Persistent GPU-resident phase-space state for fixed-cell NVT Velocity-Verlet.
#[derive(Default)]
pub(crate) struct GpuResidentState {
    active: bool,
    owner_id: u64,
    n_atoms: usize,
    topology_revision: u64,
    cell: Option<UnitCell>,

    host_scratch: Vec<f64>,
    host_ke_blocks: Vec<f64>,
    pub(crate) host_extra_forces: Vec<Vector3D>,

    pub(crate) d_prev_pos: Option<CudaSlice<f64>>,
    pub(crate) d_prev_vel: Option<CudaSlice<f64>>,
    pub(crate) d_unconstrained_pos: Option<CudaSlice<f64>>,
    pub(crate) d_vel: Option<CudaSlice<f64>>,
    pub(crate) d_accel: Option<CudaSlice<f64>>,
    pub(crate) d_prev_accel: Option<CudaSlice<f64>>,
    d_masses: Option<CudaSlice<f64>>,
    d_ke_block_sums: Option<CudaSlice<f64>>,
    d_extra_forces: Option<CudaSlice<f64>>,
}

impl GpuResidentState {
    /// Mark resident buffers stale so the next resident step re-uploads from host.
    pub(crate) fn invalidate(&mut self) {
        self.active = false;
    }

    /// Ensure device buffers (`positions_dev`, `d_vel`, `d_accel`, `d_masses`)
    /// are initialized and coherent with `(owner_id, n_atoms, topology_revision, cell)`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn ensure_synced_from_host(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        owner_id: u64,
        topology_revision: u64,
        cell: &UnitCell,
        positions_host: &[Vector3D],
        velocities_host: &[Vector3D],
        accelerations_host: &[Vector3D],
        masses_host: &[f64],
        positions_dev: &mut CudaSlice<f64>,
    ) -> Result<(), GpuError> {
        load_integrator_kernels(device, profile)?;
        let n = positions_host.len();
        debug_assert_eq!(positions_dev.len(), 3 * n);

        let cache_valid = self.active
            && self.owner_id == owner_id
            && self.n_atoms == n
            && self.topology_revision == topology_revision
            && self.cell.as_ref() == Some(cell);
        if cache_valid {
            return Ok(());
        }

        ensure_zeros(device, &mut self.d_prev_pos, 3 * n)?;
        ensure_zeros(device, &mut self.d_prev_vel, 3 * n)?;
        ensure_zeros(device, &mut self.d_unconstrained_pos, 3 * n)?;
        ensure_zeros(device, &mut self.d_prev_accel, 3 * n)?;

        pack_vectors(positions_host, &mut self.host_scratch);
        device
            .htod_sync_copy_into(&self.host_scratch, positions_dev)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        pack_vectors(velocities_host, &mut self.host_scratch);
        upload_exact(device, &mut self.d_vel, &self.host_scratch)?;

        pack_vectors(accelerations_host, &mut self.host_scratch);
        upload_exact(device, &mut self.d_accel, &self.host_scratch)?;

        upload_exact(device, &mut self.d_masses, masses_host)?;

        self.active = true;
        self.owner_id = owner_id;
        self.n_atoms = n;
        self.topology_revision = topology_revision;
        self.cell = Some(*cell);
        Ok(())
    }

    pub(crate) fn launch_first_half(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &mut CudaSlice<f64>,
        dt: f64,
    ) -> Result<(), GpuError> {
        let n = self.n_atoms;
        let block = profile.block_size.clamp(64, 512);
        let cfg = LaunchConfig {
            grid_dim: ((n as u32).div_ceil(block).max(1), 1, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: 0,
        };
        let func = device
            .get_func(MODULE_NAME, "gpu_vv_first_half")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            func.launch(
                cfg,
                (
                    positions_dev,
                    self.d_prev_pos.as_mut().unwrap(),
                    self.d_prev_vel.as_mut().unwrap(),
                    self.d_unconstrained_pos.as_mut().unwrap(),
                    self.d_vel.as_mut().unwrap(),
                    self.d_accel.as_ref().unwrap(),
                    dt,
                    n as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))
    }

    pub(crate) fn launch_correct_half_step_vel(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        dt: f64,
    ) -> Result<(), GpuError> {
        let n = self.n_atoms;
        let block = profile.block_size.clamp(64, 512);
        let cfg = LaunchConfig {
            grid_dim: ((n as u32).div_ceil(block).max(1), 1, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: 0,
        };
        let func = device
            .get_func(MODULE_NAME, "gpu_vv_correct_half_step_vel")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            func.launch(
                cfg,
                (
                    positions_dev,
                    self.d_unconstrained_pos.as_ref().unwrap(),
                    self.d_vel.as_mut().unwrap(),
                    dt,
                    n as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))
    }

    pub(crate) fn launch_second_half(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        forces_dev: &CudaSlice<f64>,
        dt: f64,
    ) -> Result<(), GpuError> {
        let n = self.n_atoms;
        let block = profile.block_size.clamp(64, 512);
        let cfg = LaunchConfig {
            grid_dim: ((n as u32).div_ceil(block).max(1), 1, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: 0,
        };
        let func = device
            .get_func(MODULE_NAME, "gpu_vv_second_half")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            func.launch(
                cfg,
                (
                    forces_dev,
                    self.d_masses.as_ref().unwrap(),
                    self.d_accel.as_mut().unwrap(),
                    self.d_prev_accel.as_mut().unwrap(),
                    self.d_vel.as_mut().unwrap(),
                    dt,
                    n as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))
    }

    pub(crate) fn reduce_kinetic_energy(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
    ) -> Result<f64, GpuError> {
        let n = self.n_atoms;
        if n == 0 {
            return Ok(0.0);
        }
        let block = reduction_block_size(profile);
        let grid = (n as u32).div_ceil(block).max(1);
        let shared_bytes = block * std::mem::size_of::<f64>() as u32;
        ensure_zeros(device, &mut self.d_ke_block_sums, grid as usize)?;

        let func = device
            .get_func(MODULE_NAME, "gpu_kinetic_energy_blocks")
            .ok_or(GpuError::KernelLaunchFailed)?;
        let cfg = LaunchConfig {
            grid_dim: (grid, 1, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: shared_bytes,
        };
        unsafe {
            func.launch(
                cfg,
                (
                    self.d_vel.as_ref().unwrap(),
                    self.d_masses.as_ref().unwrap(),
                    self.d_ke_block_sums.as_mut().unwrap(),
                    n as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        self.host_ke_blocks.resize(grid as usize, 0.0);
        device
            .dtoh_sync_copy_into(self.d_ke_block_sums.as_ref().unwrap(), &mut self.host_ke_blocks)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        let mut total = 0.0_f64;
        for &v in &self.host_ke_blocks {
            total += v;
        }
        Ok(total)
    }

    pub(crate) fn launch_scale_velocities(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        alpha: f64,
    ) -> Result<(), GpuError> {
        if alpha.to_bits() == 1.0_f64.to_bits() {
            return Ok(());
        }
        let n = self.n_atoms;
        let block = profile.block_size.clamp(64, 512);
        let cfg = LaunchConfig {
            grid_dim: ((n as u32).div_ceil(block).max(1), 1, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: 0,
        };
        let func = device
            .get_func(MODULE_NAME, "gpu_scale_velocities")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe { func.launch(cfg, (self.d_vel.as_mut().unwrap(), alpha, n as i32)) }
            .map_err(|e| GpuError::Driver(e.to_string()))
    }

    /// Download current device positions into `host_positions`.
    pub(crate) fn download_positions(
        &mut self,
        device: &Arc<CudaDevice>,
        positions_dev: &CudaSlice<f64>,
        host_positions: &mut [Vector3D],
    ) -> Result<(), GpuError> {
        self.host_scratch.resize(3 * self.n_atoms, 0.0);
        device
            .dtoh_sync_copy_into(positions_dev, &mut self.host_scratch)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        unpack_vectors(&self.host_scratch, host_positions);
        Ok(())
    }

    /// Download current device velocities into `host_velocities`.
    pub(crate) fn download_velocities(
        &mut self,
        device: &Arc<CudaDevice>,
        host_velocities: &mut [Vector3D],
    ) -> Result<(), GpuError> {
        self.host_scratch.resize(3 * self.n_atoms, 0.0);
        device
            .dtoh_sync_copy_into(self.d_vel.as_ref().unwrap(), &mut self.host_scratch)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        unpack_vectors(&self.host_scratch, host_velocities);
        Ok(())
    }

    /// Download current device accelerations into `host_accelerations`.
    pub(crate) fn download_accelerations(
        &mut self,
        device: &Arc<CudaDevice>,
        host_accelerations: &mut [Vector3D],
    ) -> Result<(), GpuError> {
        self.host_scratch.resize(3 * self.n_atoms, 0.0);
        device
            .dtoh_sync_copy_into(self.d_accel.as_ref().unwrap(), &mut self.host_scratch)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        unpack_vectors(&self.host_scratch, host_accelerations);
        Ok(())
    }

    /// Upload host-computed remainder forces (such as CPU PME reciprocal forces
    /// under `--no-gpu-pme` or CMAP/global terms) and add them into `forces_dev`.
    pub(crate) fn upload_and_add_extra_forces(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        forces_dev: &mut CudaSlice<f64>,
    ) -> Result<(), GpuError> {
        pack_vectors(&self.host_extra_forces, &mut self.host_scratch);
        upload_exact(device, &mut self.d_extra_forces, &self.host_scratch)?;
        crate::bonded::add_forces_inplace(
            device,
            profile,
            forces_dev,
            self.d_extra_forces.as_ref().unwrap(),
            self.n_atoms,
        )
    }

    /// Restore host state to the exact start-of-step snapshot saved by
    /// `gpu_vv_first_half` (and `gpu_vv_second_half` when `second_half_ran`)
    /// so a mid-step fallback can safely re-execute the step on CPU/legacy path.
    pub(crate) fn rollback_to_host(
        &mut self,
        device: &Arc<CudaDevice>,
        host_positions: &mut [Vector3D],
        host_velocities: &mut [Vector3D],
        host_accelerations: &mut [Vector3D],
        second_half_ran: bool,
    ) -> Result<(), GpuError> {
        self.host_scratch.resize(3 * self.n_atoms, 0.0);
        device
            .dtoh_sync_copy_into(self.d_prev_pos.as_ref().unwrap(), &mut self.host_scratch)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        unpack_vectors(&self.host_scratch, host_positions);

        device
            .dtoh_sync_copy_into(self.d_prev_vel.as_ref().unwrap(), &mut self.host_scratch)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        unpack_vectors(&self.host_scratch, host_velocities);

        let accel_src = if second_half_ran {
            self.d_prev_accel.as_ref().unwrap()
        } else {
            self.d_accel.as_ref().unwrap()
        };
        device
            .dtoh_sync_copy_into(accel_src, &mut self.host_scratch)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        unpack_vectors(&self.host_scratch, host_accelerations);

        self.active = false;
        Ok(())
    }
}
