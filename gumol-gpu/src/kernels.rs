// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! CUDA kernels for pair force computation.
//!
//! Provides both legacy homogeneous-LJ kernels and generalized multi-potential
//! kernels with shared memory tiling for optimal GPU throughput.

use cudarc::driver::{CudaDevice, CudaFunction, CudaSlice, LaunchAsync, LaunchConfig};
use cudarc::nvrtc::{compile_ptx_with_opts, CompileOptions, Ptx};
use std::sync::Arc;

use super::profile::GpuProfile;
use crate::GpuError;

/// Number of doubles per pair-type parameter block in the GPU parameter table.
pub const PAIR_PARAMS_SIZE: usize = 24;

/// Potential type identifiers (must match CUDA kernel constants).
pub const POT_LJ: i32 = 0;
pub const POT_ZBL: i32 = 1;
pub const POT_SPLINE_ZBL_LJ: i32 = 2;

// ============================================================================
// Generalized multi-potential kernel with shared memory tiling
// ============================================================================

const GENERALIZED_KERNEL_SRC: &str = r#"
#define POT_LJ 0
#define POT_ZBL 1
#define POT_SPLINE 2
#define PAIR_PARAMS_SIZE 24
#define TILE_SIZE 128

// ---- ZBL screening function and derivative ----

__device__ double zbl_phi(double x) {
    return 0.1818 * exp(-3.2 * x)
         + 0.5099 * exp(-0.9423 * x)
         + 0.2802 * exp(-0.4029 * x)
         + 0.02817 * exp(-0.2016 * x);
}

__device__ double zbl_dphi(double x) {
    return -0.1818 * 3.2    * exp(-3.2    * x)
           -0.5099 * 0.9423 * exp(-0.9423 * x)
           -0.2802 * 0.4029 * exp(-0.4029 * x)
           -0.02817* 0.2016 * exp(-0.2016 * x);
}

// ---- Per-potential force evaluation (returns scalar force = -dV/dr) ----

__device__ double lj_force(double r, double sigma, double epsilon) {
    double inv_r = 1.0 / r;
    double s_over_r = sigma * inv_r;
    double s2 = s_over_r * s_over_r;
    double s6 = s2 * s2 * s2;
    double s12 = s6 * s6;
    return -24.0 * epsilon * (s6 - 2.0 * s12) * inv_r;
}

__device__ double zbl_force(double r, double coulomb_pre, double screen_len) {
    double x = r / screen_len;
    double phi = zbl_phi(x);
    double dphi_val = zbl_dphi(x);
    return coulomb_pre * (phi / (r * r) - dphi_val / (screen_len * r));
}

__device__ double spline_force(double r, const double* p) {
    double r_inner = p[2];
    double r_outer = p[3];
    double dr_inv  = p[4];

    if (r <= r_inner) {
        return zbl_force(r, p[5], p[6]);
    } else if (r >= r_outer) {
        return lj_force(r, p[7], p[8]);
    } else {
        double t = (r - r_inner) * dr_inv;
        // Force coeffs at p[15..19]
        double dedt = p[15] + t * (p[16] + t * (p[17] + t * (p[18] + t * p[19])));
        return -dedt * dr_inv;
    }
}

// Dispatch force computation based on potential type
__device__ double compute_pair_force(double r, const double* params) {
    int pot_type = (int)params[0];
    switch (pot_type) {
        case POT_LJ:
            return lj_force(r, params[2], params[3]);
        case POT_ZBL:
            return zbl_force(r, params[2], params[3]);
        case POT_SPLINE:
            return spline_force(r, params);
        default:
            return 0.0;
    }
}

// ============================================================================
// Shared-memory tiled O(N^2) kernel
// ============================================================================

extern "C" __global__ void general_forces_tiled(
    const double* __restrict__ positions,
    const int*    __restrict__ atom_types,
    double*       __restrict__ forces,
    const double* __restrict__ pair_params,
    const double  cell_a,
    const double  cell_b,
    const double  cell_c,
    const int     n_atoms,
    const int     n_types
) {
    __shared__ double s_pos[TILE_SIZE * 3];
    __shared__ int    s_type[TILE_SIZE];

    int i = blockIdx.x * blockDim.x + threadIdx.x;

    double xi, yi, zi;
    int type_i;
    if (i < n_atoms) {
        xi = positions[3 * i];
        yi = positions[3 * i + 1];
        zi = positions[3 * i + 2];
        type_i = atom_types[i];
    }

    double fxi = 0.0, fyi = 0.0, fzi = 0.0;

    int n_tiles = (n_atoms + TILE_SIZE - 1) / TILE_SIZE;

    for (int tile = 0; tile < n_tiles; tile++) {
        int j_load = tile * TILE_SIZE + threadIdx.x;
        if (j_load < n_atoms) {
            s_pos[threadIdx.x * 3]     = positions[3 * j_load];
            s_pos[threadIdx.x * 3 + 1] = positions[3 * j_load + 1];
            s_pos[threadIdx.x * 3 + 2] = positions[3 * j_load + 2];
            s_type[threadIdx.x]        = atom_types[j_load];
        }
        __syncthreads();

        if (i < n_atoms) {
            int tile_end = min(TILE_SIZE, n_atoms - tile * TILE_SIZE);
            for (int s = 0; s < tile_end; s++) {
                int j = tile * TILE_SIZE + s;
                if (j == i) continue;

                double dx = xi - s_pos[s * 3];
                double dy = yi - s_pos[s * 3 + 1];
                double dz = zi - s_pos[s * 3 + 2];

                if (cell_a > 1e-10 && isfinite(cell_a)) dx -= round(dx / cell_a) * cell_a;
                if (cell_b > 1e-10 && isfinite(cell_b)) dy -= round(dy / cell_b) * cell_b;
                if (cell_c > 1e-10 && isfinite(cell_c)) dz -= round(dz / cell_c) * cell_c;

                double r2 = dx * dx + dy * dy + dz * dz;

                // Look up pair parameters
                int type_j = s_type[s];
                const double* pp = &pair_params[(type_i * n_types + type_j) * PAIR_PARAMS_SIZE];
                double cutoff = pp[1];

                if (r2 >= cutoff * cutoff || r2 <= 1e-20) continue;

                double r = sqrt(r2);
                if (r <= 1e-10) continue;

                double force_mag = compute_pair_force(r, pp);
                double inv_r = 1.0 / r;

                fxi += force_mag * dx * inv_r;
                fyi += force_mag * dy * inv_r;
                fzi += force_mag * dz * inv_r;
            }
        }
        __syncthreads();
    }

    if (i < n_atoms) {
        forces[3 * i]     = fxi;
        forces[3 * i + 1] = fyi;
        forces[3 * i + 2] = fzi;
    }
}

// ============================================================================
// O(N) neighbor list kernel with multi-potential support
// ============================================================================

extern "C" __global__ void general_forces_neighbor(
    const double* __restrict__ positions,
    const int*    __restrict__ atom_types,
    double*       __restrict__ forces,
    const double* __restrict__ pair_params,
    const int     n_atoms,
    const int     n_types,
    const double* __restrict__ cell_params,
    const int*    __restrict__ cell_head,
    const int*    __restrict__ cell_next,
    const int     ncells_total
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    double cell_a    = cell_params[0];
    double cell_b    = cell_params[1];
    double cell_c    = cell_params[2];
    double cell_size = cell_params[3];
    int ncells_x     = (int)cell_params[4];
    int ncells_y     = (int)cell_params[5];
    int ncells_z     = (int)cell_params[6];

    double xi = positions[3 * i];
    double yi = positions[3 * i + 1];
    double zi = positions[3 * i + 2];
    int type_i = atom_types[i];

    double fxi = 0.0, fyi = 0.0, fzi = 0.0;

    int cell_ix = (int)floor(xi / cell_size);
    int cell_iy = (int)floor(yi / cell_size);
    int cell_iz = (int)floor(zi / cell_size);

    for (int dz = -1; dz <= 1; dz++) {
        for (int dy = -1; dy <= 1; dy++) {
            for (int dx = -1; dx <= 1; dx++) {
                int nx = ((cell_ix + dx) % ncells_x + ncells_x) % ncells_x;
                int ny = ((cell_iy + dy) % ncells_y + ncells_y) % ncells_y;
                int nz = ((cell_iz + dz) % ncells_z + ncells_z) % ncells_z;

                int cell_idx = nz * ncells_x * ncells_y + ny * ncells_x + nx;

                int j = cell_head[cell_idx];
                while (j >= 0) {
                    if (i != j) {
                        double dx_ij = xi - positions[3 * j];
                        double dy_ij = yi - positions[3 * j + 1];
                        double dz_ij = zi - positions[3 * j + 2];

                        if (cell_a > 1e-10 && isfinite(cell_a)) dx_ij -= round(dx_ij / cell_a) * cell_a;
                        if (cell_b > 1e-10 && isfinite(cell_b)) dy_ij -= round(dy_ij / cell_b) * cell_b;
                        if (cell_c > 1e-10 && isfinite(cell_c)) dz_ij -= round(dz_ij / cell_c) * cell_c;

                        double r2 = dx_ij * dx_ij + dy_ij * dy_ij + dz_ij * dz_ij;

                        int type_j = atom_types[j];
                        const double* pp = &pair_params[(type_i * n_types + type_j) * PAIR_PARAMS_SIZE];
                        double cutoff = pp[1];

                        if (r2 < cutoff * cutoff && r2 > 1e-20) {
                            double r = sqrt(r2);
                            if (r > 1e-10) {
                                double force_mag = compute_pair_force(r, pp);
                                double inv_r = 1.0 / r;
                                fxi += force_mag * dx_ij * inv_r;
                                fyi += force_mag * dy_ij * inv_r;
                                fzi += force_mag * dz_ij * inv_r;
                            }
                        }
                    }
                    j = cell_next[j];
                }
            }
        }
    }

    forces[3 * i]     = fxi;
    forces[3 * i + 1] = fyi;
    forces[3 * i + 2] = fzi;
}
"#;

// ============================================================================
// Legacy LJ-only kernel (kept for backward compatibility)
// ============================================================================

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

        if (cell_a > 1e-10 && isfinite(cell_a)) dx -= round(dx / cell_a) * cell_a;
        if (cell_b > 1e-10 && isfinite(cell_b)) dy -= round(dy / cell_b) * cell_b;
        if (cell_c > 1e-10 && isfinite(cell_c)) dz -= round(dz / cell_c) * cell_c;

        double r2 = dx*dx + dy*dy + dz*dz;
        if (r2 >= cutoff*cutoff || r2 <= 1e-20) continue;

        double r = sqrt(r2);
        if (r <= 1e-10) continue;
        double inv_r = 1.0 / r;
        double s_over_r = sigma * inv_r;
        double s6 = s_over_r * s_over_r * s_over_r * s_over_r * s_over_r * s_over_r;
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

    double cell_a = cell_params[0];
    double cell_b = cell_params[1];
    double cell_c = cell_params[2];
    double cell_size = cell_params[3];
    // Per-dimension cell counts, matching the CPU NeighborList layout
    // [a, b, c, cell_size, ncells_x, ncells_y, ncells_z].
    int ncells_x = (int)cell_params[4];
    int ncells_y = (int)cell_params[5];
    int ncells_z = (int)cell_params[6];

    double xi = positions[3*i];
    double yi = positions[3*i+1];
    double zi = positions[3*i+2];

    double fxi = 0.0, fyi = 0.0, fzi = 0.0;

    int cell_x = (int)floor(xi / cell_size);
    int cell_y = (int)floor(yi / cell_size);
    int cell_z = (int)floor(zi / cell_size);

    for (int dz = -1; dz <= 1; dz++) {
        for (int dy = -1; dy <= 1; dy++) {
            for (int dx = -1; dx <= 1; dx++) {
                int nx = ((cell_x + dx) % ncells_x + ncells_x) % ncells_x;
                int ny = ((cell_y + dy) % ncells_y + ncells_y) % ncells_y;
                int nz = ((cell_z + dz) % ncells_z + ncells_z) % ncells_z;

                // Must match CPU flatten_cell_index: iz*nx*ny + iy*nx + ix
                int cell_idx = nz * ncells_x * ncells_y + ny * ncells_x + nx;

                int j = cell_head[cell_idx];
                while (j >= 0) {
                    if (i != j) {
                        double rx = xi - positions[3*j];
                        double ry = yi - positions[3*j+1];
                        double rz = zi - positions[3*j+2];

                        if (cell_a > 1e-10 && isfinite(cell_a)) rx -= round(rx / cell_a) * cell_a;
                        if (cell_b > 1e-10 && isfinite(cell_b)) ry -= round(ry / cell_b) * cell_b;
                        if (cell_c > 1e-10 && isfinite(cell_c)) rz -= round(rz / cell_c) * cell_c;

                        double r2 = rx*rx + ry*ry + rz*rz;
                        if (r2 < cutoff*cutoff && r2 > 1e-20) {
                            double r = sqrt(r2);
                            if (r > 1e-10) {
                                double inv_r = 1.0 / r;
                                double s_over_r = sigma * inv_r;
                                double s6 = s_over_r * s_over_r * s_over_r * s_over_r * s_over_r * s_over_r;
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

// A Verlet adjacency list includes the skin and remains valid between rebuilds.
// Each atom owns its force, so the kernel needs no floating-point atomics.
const CSR_KERNEL_SRC: &str = r#"
extern "C" __global__ void general_forces_csr(
    const double* __restrict__ positions,
    const int* __restrict__ atom_types,
    double* __restrict__ forces,
    const double* __restrict__ pair_params,
    const int n_atoms, const int n_types,
    const double cell_a, const double cell_b, const double cell_c,
    const int* __restrict__ offsets, const int* __restrict__ neighbors
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;
    double fx = 0.0, fy = 0.0, fz = 0.0;
    for (int k = offsets[i]; k < offsets[i + 1]; ++k) {
        int j = neighbors[k];
        double dx = positions[3*i] - positions[3*j];
        double dy = positions[3*i+1] - positions[3*j+1];
        double dz = positions[3*i+2] - positions[3*j+2];
        if (cell_a > 1e-10 && isfinite(cell_a)) dx -= round(dx/cell_a)*cell_a;
        if (cell_b > 1e-10 && isfinite(cell_b)) dy -= round(dy/cell_b)*cell_b;
        if (cell_c > 1e-10 && isfinite(cell_c)) dz -= round(dz/cell_c)*cell_c;
        const double* pp = &pair_params[(atom_types[i]*n_types + atom_types[j])*PAIR_PARAMS_SIZE];
        double r2 = dx*dx + dy*dy + dz*dz;
        if (r2 >= pp[1]*pp[1] || r2 <= 1e-20) continue;
        double scale;
        if ((int)pp[0] == POT_LJ) {
            double inv_r2 = 1.0/r2;
            double s2 = pp[2]*pp[2]*inv_r2;
            double s6 = s2*s2*s2;
            scale = 24.0*pp[3]*(2.0*s6*s6 - s6)*inv_r2;
        } else {
            double r = sqrt(r2);
            scale = compute_pair_force(r, pp)/r;
        }
        fx += scale*dx; fy += scale*dy; fz += scale*dz;
    }
    forces[3*i] = fx; forces[3*i+1] = fy; forces[3*i+2] = fz;
}
"#;

// ============================================================================
// Kernel compilation (with memory leak fix)
// ============================================================================

/// Compile a kernel PTX for the given profile, without leaking memory.
fn compile_kernel(source: &str, profile: &GpuProfile) -> Result<Ptx, GpuError> {
    let arch = profile.arch_string();
    let arch_for_error = arch.clone();
    // Use a CString-like approach: create the arch string as a local
    // and pass it to compile_ptx_with_opts. The Ptx owns the compiled result,
    // so the arch string only needs to live for the duration of compilation.
    //
    // The cudarc CompileOptions::arch expects &'static str, so we use
    // a pinned allocation that we free after compilation.
    let arch_boxed = arch.into_boxed_str();
    // SAFETY: We keep arch_boxed alive for the duration of the compile call.
    // The compile function copies the arch string internally, so this is safe.
    let arch_ref: &str = &arch_boxed;
    let arch_static: &'static str = unsafe { std::mem::transmute(arch_ref) };
    let opts = CompileOptions {
        arch: Some(arch_static),
        ..Default::default()
    };
    let result =
        compile_ptx_with_opts(source, opts).map_err(|e| GpuError::KernelCompilationFailed {
            arch: arch_for_error,
            detail: e.to_string(),
        });
    // arch_boxed is dropped here, which is fine since compilation is complete
    drop(arch_boxed);
    result
}

// ============================================================================
// Legacy LJ kernel loading and launch
// ============================================================================

fn load_lj_kernel(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func("gumol_lj", "lj_forces") && device.has_func("gumol_lj", "lj_forces_neighbor")
    {
        return Ok(());
    }
    let ptx = compile_kernel(LJ_KERNEL_SRC, profile)?;
    device
        .load_ptx(ptx, "gumol_lj", &["lj_forces", "lj_forces_neighbor"])
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Launch the legacy LJ forces kernel (O(N^2) naive version).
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

    let func: CudaFunction =
        device.get_func("gumol_lj", "lj_forces").ok_or(GpuError::KernelLaunchFailed)?;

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

/// Deprecated cell-linked API; uses an O(N²) fallback for correctness.
#[deprecated(note = "Cell-linked lists cannot validate motion; use GpuAccelerator's CSR path")]
pub fn launch_lj_forces_neighbor(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    forces: &mut CudaSlice<f64>,
    cell_params: &CudaSlice<f64>,
    _cell_head: &CudaSlice<i32>,
    _cell_next: &CudaSlice<i32>,
    sigma: f64,
    epsilon: f64,
    cutoff: f64,
    n_atoms: usize,
    _ncells_total: usize,
) -> Result<(), GpuError> {
    // A cell-linked list without reference positions cannot guarantee safety
    // between rebuilds. Preserve the API, but route it through a correct all-pairs
    // kernel. GpuAccelerator uses the faster skin-protected CSR implementation.
    let lengths = device
        .dtoh_sync_copy(cell_params)
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    if lengths.len() < 3 {
        return Err(GpuError::Driver("cell parameters need three lengths".into()));
    }
    launch_lj_forces(
        device, profile, positions, forces, sigma, epsilon, cutoff, lengths[0], lengths[1],
        lengths[2], n_atoms,
    )
}

// ============================================================================
// Generalized multi-potential kernel loading and launch
// ============================================================================

fn load_generalized_kernel(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func("gumol_general", "general_forces_tiled")
        && device.has_func("gumol_general", "general_forces_neighbor")
        && device.has_func("gumol_general", "general_forces_csr")
    {
        return Ok(());
    }
    let source = format!("{GENERALIZED_KERNEL_SRC}\n{CSR_KERNEL_SRC}");
    let ptx = compile_kernel(&source, profile)?;
    device
        .load_ptx(
            ptx,
            "gumol_general",
            &[
                "general_forces_tiled",
                "general_forces_neighbor",
                "general_forces_csr",
            ],
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Launch pair forces over a contiguous, skin-padded Verlet adjacency list.
#[allow(clippy::too_many_arguments)]
pub fn launch_general_forces_csr(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    atom_types: &CudaSlice<i32>,
    forces: &mut CudaSlice<f64>,
    pair_params: &CudaSlice<f64>,
    n_atoms: usize,
    n_types: usize,
    lengths: [f64; 3],
    offsets: &CudaSlice<i32>,
    neighbors: &CudaSlice<i32>,
) -> Result<(), GpuError> {
    load_generalized_kernel(device, profile)?;
    let func = device
        .get_func("gumol_general", "general_forces_csr")
        .ok_or(GpuError::KernelLaunchFailed)?;
    let block = profile.block_size;
    let cfg = LaunchConfig {
        grid_dim: ((n_atoms as u32).div_ceil(block).max(1), 1, 1),
        block_dim: (block, 1, 1),
        shared_mem_bytes: 0,
    };
    unsafe {
        func.launch(
            cfg,
            (
                positions,
                atom_types,
                forces,
                pair_params,
                n_atoms as i32,
                n_types as i32,
                lengths[0],
                lengths[1],
                lengths[2],
                offsets,
                neighbors,
            ),
        )
    }
    .map_err(|e| GpuError::Driver(e.to_string()))
}

/// Launch the generalized tiled force kernel (O(N^2) with shared memory).
///
/// Supports LJ, ZBL, and spline potentials with per-pair-type parameters.
/// Uses shared memory tiling to reuse positions within each block.
pub fn launch_general_forces_tiled(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    atom_types: &CudaSlice<i32>,
    forces: &mut CudaSlice<f64>,
    pair_params: &CudaSlice<f64>,
    cell_a: f64,
    cell_b: f64,
    cell_c: f64,
    n_atoms: usize,
    n_types: usize,
) -> Result<(), GpuError> {
    load_generalized_kernel(device, profile)?;

    let func: CudaFunction = device
        .get_func("gumol_general", "general_forces_tiled")
        .ok_or(GpuError::KernelLaunchFailed)?;

    // Tile size must match TILE_SIZE in kernel (128)
    let block_size = 128_u32;
    let grid_size = ((n_atoms as u32 + block_size - 1) / block_size).max(1);

    // Shared memory: 128 * 3 * 8 (positions) + 128 * 4 (types) = 3584 bytes
    let shared_mem = (block_size as u32) * 3 * 8 + (block_size as u32) * 4;

    let cfg = LaunchConfig {
        grid_dim: (grid_size, 1, 1),
        block_dim: (block_size, 1, 1),
        shared_mem_bytes: shared_mem,
    };

    unsafe {
        func.launch(
            cfg,
            (
                positions,
                atom_types,
                forces,
                pair_params,
                cell_a,
                cell_b,
                cell_c,
                n_atoms as i32,
                n_types as i32,
            ),
        )
    }
    .map_err(|_| GpuError::KernelLaunchFailed)?;

    Ok(())
}

/// Deprecated cell-linked API; uses an O(N²) fallback for correctness.
///
/// Supports LJ, ZBL, and spline potentials with per-pair-type parameters.
#[deprecated(note = "Cell-linked lists cannot validate motion; use GpuAccelerator's CSR path")]
pub fn launch_general_forces_neighbor(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    atom_types: &CudaSlice<i32>,
    forces: &mut CudaSlice<f64>,
    pair_params: &CudaSlice<f64>,
    n_atoms: usize,
    n_types: usize,
    cell_params: &CudaSlice<f64>,
    _cell_head: &CudaSlice<i32>,
    _cell_next: &CudaSlice<i32>,
    _ncells_total: usize,
) -> Result<(), GpuError> {
    // A cell-linked list without reference positions cannot guarantee safety
    // between rebuilds. Preserve the API, but route it through a correct all-pairs
    // kernel. GpuAccelerator uses the faster skin-protected CSR implementation.
    let lengths = device
        .dtoh_sync_copy(cell_params)
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    if lengths.len() < 3 {
        return Err(GpuError::Driver("cell parameters need three lengths".into()));
    }
    launch_general_forces_tiled(
        device,
        profile,
        positions,
        atom_types,
        forces,
        pair_params,
        lengths[0],
        lengths[1],
        lengths[2],
        n_atoms,
        n_types,
    )
}

// ============================================================================
// GPU parameter table builder
// ============================================================================

/// Build a flat parameter block for a single pair type.
///
/// Returns a `[f64; PAIR_PARAMS_SIZE]` array to be placed in the GPU
/// parameter table at index `(type_i * n_types + type_j) * PAIR_PARAMS_SIZE`.
pub struct GpuPairParams {
    data: [f64; PAIR_PARAMS_SIZE],
}

impl GpuPairParams {
    /// Create LJ pair parameters.
    pub fn lj(sigma: f64, epsilon: f64, cutoff: f64) -> Self {
        let mut data = [0.0; PAIR_PARAMS_SIZE];
        data[0] = POT_LJ as f64;
        data[1] = cutoff;
        data[2] = sigma;
        data[3] = epsilon;
        GpuPairParams { data }
    }

    /// Create ZBL pair parameters.
    pub fn zbl(coulomb_prefactor: f64, screening_length: f64, cutoff: f64) -> Self {
        let mut data = [0.0; PAIR_PARAMS_SIZE];
        data[0] = POT_ZBL as f64;
        data[1] = cutoff;
        data[2] = coulomb_prefactor;
        data[3] = screening_length;
        GpuPairParams { data }
    }

    /// Create spline (ZBL -> LJ) pair parameters.
    pub fn spline_zbl_lj(
        r_inner: f64,
        r_outer: f64,
        zbl_coulomb: f64,
        zbl_screen: f64,
        lj_sigma: f64,
        lj_epsilon: f64,
        energy_coeffs: &[f64; 6],
        force_coeffs: &[f64; 5],
        cutoff: f64,
    ) -> Self {
        let mut data = [0.0; PAIR_PARAMS_SIZE];
        data[0] = POT_SPLINE_ZBL_LJ as f64;
        data[1] = cutoff;
        data[2] = r_inner;
        data[3] = r_outer;
        data[4] = 1.0 / (r_outer - r_inner); // dr_inv
        data[5] = zbl_coulomb;
        data[6] = zbl_screen;
        data[7] = lj_sigma;
        data[8] = lj_epsilon;
        // Energy coefficients at [9..14]
        data[9..15].copy_from_slice(energy_coeffs);
        // Force coefficients at [15..19]
        data[15..20].copy_from_slice(force_coeffs);
        GpuPairParams { data }
    }

    /// Get the raw parameter array.
    pub fn as_slice(&self) -> &[f64; PAIR_PARAMS_SIZE] {
        &self.data
    }
}

/// Build the complete GPU parameter table for all pair types.
///
/// Returns a flat Vec<f64> of size `n_types * n_types * PAIR_PARAMS_SIZE`.
pub fn build_pair_params_table(
    n_types: usize,
    params: &[(usize, usize, GpuPairParams)],
) -> Vec<f64> {
    let table_size = n_types * n_types * PAIR_PARAMS_SIZE;
    let mut table = vec![0.0; table_size];

    for (type_i, type_j, pp) in params {
        let offset = (type_i * n_types + type_j) * PAIR_PARAMS_SIZE;
        table[offset..offset + PAIR_PARAMS_SIZE].copy_from_slice(pp.as_slice());
    }

    table
}
