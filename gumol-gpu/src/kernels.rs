// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! CUDA kernels for pair force computation.
//!
//! Lennard-Jones force kernel with periodic boundary conditions.

use cudarc::driver::{CudaDevice, CudaFunction, CudaSlice, LaunchAsync, LaunchConfig};
use cudarc::nvrtc::{compile_ptx_with_opts, CompileOptions, Ptx};
use std::sync::Arc;

use crate::GpuError;
use super::profile::GpuProfile;

const LJ_KERNEL_SRC: &str = r#"
extern "C" __global__ void lj_forces(
    const double* __restrict__ positions,
    double* __restrict__ forces,
    const double sigma,
    const double epsilon,
    const double cutoff,
    const double cell_a,
    const double cell_b,
    const double cell_c,
    const int n_atoms
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    double xi = positions[3*i];
    double yi = positions[3*i+1];
    double zi = positions[3*i+2];

    double fxi = 0.0, fyi = 0.0, fzi = 0.0;

    for (int j = 0; j < n_atoms; j++) {
        if (i == j) continue;

        double dx = xi - positions[3*j];
        double dy = yi - positions[3*j+1];
        double dz = zi - positions[3*j+2];

        // Minimum image convention (orthorhombic)
        // Use floor(x+0.5) instead of rint to avoid potential SIGFPE on some systems
        if (cell_a > 1e-10) {
            dx -= floor(dx / cell_a + 0.5) * cell_a;
        }
        if (cell_b > 1e-10) {
            dy -= floor(dy / cell_b + 0.5) * cell_b;
        }
        if (cell_c > 1e-10) {
            dz -= floor(dz / cell_c + 0.5) * cell_c;
        }

        double r2 = dx*dx + dy*dy + dz*dz;
        if (r2 >= cutoff*cutoff || r2 < 1e-20) continue;

        double r = sqrt(r2);
        if (r < 1e-10) continue;  // Avoid division by zero for overlapping particles
        double inv_r = 1.0 / r;
        double s_over_r = sigma * inv_r;
        double s6 = s_over_r * s_over_r * s_over_r * s_over_r * s_over_r * s_over_r;

        // LJ force: f = -24*eps*(s6 - 2*s12) / r, where s12 = s6*s6
        double s12 = s6 * s6;
        double force_mag = -24.0 * epsilon * (s6 - 2.0 * s12) * inv_r;

        fxi += force_mag * dx * inv_r;
        fyi += force_mag * dy * inv_r;
        fzi += force_mag * dz * inv_r;
    }

    forces[3*i]   = fxi;
    forces[3*i+1] = fyi;
    forces[3*i+2] = fzi;
}

// Neighbor list LJ forces kernel using cell-linked list
extern "C" __global__ void lj_forces_neighbor(
    const double* __restrict__ positions,
    double* __restrict__ forces,
    const double sigma,
    const double epsilon,
    const double cutoff,
    const int n_atoms,
    const double* __restrict__ cell_params,
    const int* __restrict__ cell_head,
    const int* __restrict__ cell_next,
    const int ncells_total
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    // Extract cell parameters
    double cell_a = cell_params[0];
    double cell_b = cell_params[1];
    double cell_c = cell_params[2];
    double cell_size = cell_params[3];
    int ncells_dim = (int)cell_params[4];

    double xi = positions[3*i];
    double yi = positions[3*i+1];
    double zi = positions[3*i+2];

    double fxi = 0.0, fyi = 0.0, fzi = 0.0;

    // Get cell indices for particle i
    int cell_x = (int)floor(xi / cell_size);
    int cell_y = (int)floor(yi / cell_size);
    int cell_z = (int)floor(zi / cell_size);

    // Check adjacent cells (including self)
    for (int dz = -1; dz <= 1; dz++) {
        for (int dy = -1; dy <= 1; dy++) {
            for (int dx = -1; dx <= 1; dx++) {
                // Get adjacent cell index with PBC
                int nx = ((cell_x + dx) % ncells_dim + ncells_dim) % ncells_dim;
                int ny = ((cell_y + dy) % ncells_dim + ncells_dim) % ncells_dim;
                int nz = ((cell_z + dz) % ncells_dim + ncells_dim) % ncells_dim;

                int cell_idx = nz * ncells_dim * ncells_dim + ny * ncells_dim + nx;

                // Iterate over particles in this cell
                int j = cell_head[cell_idx];
                while (j >= 0) {
                    if (i != j) {
                        double xj = positions[3*j];
                        double yj = positions[3*j+1];
                        double zj = positions[3*j+2];

                        double rx = xi - xj;
                        double ry = yi - yj;
                        double rz = zi - zj;

                        // Minimum image convention
                        if (cell_a > 1e-10) {
                            rx -= floor(rx / cell_a + 0.5) * cell_a;
                        }
                        if (cell_b > 1e-10) {
                            ry -= floor(ry / cell_b + 0.5) * cell_b;
                        }
                        if (cell_c > 1e-10) {
                            rz -= floor(rz / cell_c + 0.5) * cell_c;
                        }

                        double r2 = rx*rx + ry*ry + rz*rz;
                        if (r2 < cutoff*cutoff && r2 > 1e-20) {
                            double r = sqrt(r2);
                            if (r > 1e-10) {
                                double inv_r = 1.0 / r;
                                double s_over_r = sigma * inv_r;
                                double s6 = s_over_r * s_over_r * s_over_r * s_over_r * s_over_r * s_over_r;

                                // LJ force: f = -24*eps*(s6 - 2*s12) / r, where s12 = s6*s6
                                double s12 = s6 * s6;
                                double force_mag = -24.0 * epsilon * (s6 - 2.0 * s12) * inv_r;

                                fxi += force_mag * rx * inv_r;
                                fyi += force_mag * ry * inv_r;
                                fzi += force_mag * rz * inv_r;
                            }
                        }
                    }
                    j = cell_next[j];
                }
            }
        }
    }

    forces[3*i]   = fxi;
    forces[3*i+1] = fyi;
    forces[3*i+2] = fzi;
}
"#;

/// Compile the LJ kernel PTX for the given profile.
fn compile_lj_kernel(profile: &GpuProfile) -> Result<Ptx, GpuError> {
    let arch = profile.arch_string();
    let arch_static: &'static str = Box::leak(arch.into_boxed_str());
    let opts = CompileOptions {
        arch: Some(arch_static),
        ..Default::default()
    };
    compile_ptx_with_opts(LJ_KERNEL_SRC, opts).map_err(|e| GpuError::KernelCompilationFailed(e.to_string()))
}

/// Load the LJ kernel into the device.
fn load_lj_kernel(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func("gumol_lj", "lj_forces")
        && device.has_func("gumol_lj", "lj_forces_neighbor")
    {
        return Ok(());
    }
    let ptx = compile_lj_kernel(profile)?;
    device
        .load_ptx(ptx, "gumol_lj", &["lj_forces", "lj_forces_neighbor"])
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Launch the LJ forces kernel (O(N²) naive version).
pub fn launch_lj_forces(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    forces: &mut CudaSlice<f64>,
    sigma: f64,
    epsilon: f64,
    cutoff: f64,
    cell_a: f64,
    cell_b: f64,
    cell_c: f64,
    n_atoms: usize,
) -> Result<(), GpuError> {
    load_lj_kernel(device, profile)?;

    let func: CudaFunction = device
        .get_func("gumol_lj", "lj_forces")
        .ok_or(GpuError::KernelLaunchFailed)?;

    let block_size = profile.block_size;
    let grid_size = ((n_atoms as u32 + block_size - 1) / block_size).max(1);

    let cfg = LaunchConfig {
        grid_dim: (grid_size, 1, 1),
        block_dim: (block_size, 1, 1),
        shared_mem_bytes: 0,
    };

    unsafe {
        func.launch(
            cfg,
            (
                positions,
                forces,
                sigma,
                epsilon,
                cutoff,
                cell_a,
                cell_b,
                cell_c,
                n_atoms as i32,
            ),
        )
    }
    .map_err(|_| GpuError::KernelLaunchFailed)?;

    Ok(())
}

/// Launch the LJ forces kernel using neighbor lists (O(N) version).
pub fn launch_lj_forces_neighbor(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    forces: &mut CudaSlice<f64>,
    cell_params: &CudaSlice<f64>,
    cell_head: &CudaSlice<i32>,
    cell_next: &CudaSlice<i32>,
    sigma: f64,
    epsilon: f64,
    cutoff: f64,
    n_atoms: usize,
    ncells_total: usize,
) -> Result<(), GpuError> {
    load_lj_kernel(device, profile)?;

    let func: CudaFunction = device
        .get_func("gumol_lj", "lj_forces_neighbor")
        .ok_or(GpuError::KernelLaunchFailed)?;

    let block_size = profile.block_size;
    let grid_size = ((n_atoms as u32 + block_size - 1) / block_size).max(1);

    let cfg = LaunchConfig {
        grid_dim: (grid_size, 1, 1),
        block_dim: (block_size, 1, 1),
        shared_mem_bytes: 0,
    };

    unsafe {
        func.launch(
            cfg,
            (
                positions,
                forces,
                sigma,
                epsilon,
                cutoff,
                n_atoms as i32,
                cell_params,
                cell_head,
                cell_next,
                ncells_total as i32,
            ),
        )
    }
    .map_err(|_| GpuError::KernelLaunchFailed)?;

    Ok(())
}
