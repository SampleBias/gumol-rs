// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! CUDA kernels for pair force computation.
//!
//! Provides both legacy homogeneous-LJ kernels and generalized multi-potential
//! kernels with shared memory tiling for optimal GPU throughput.

use cudarc::driver::{CudaDevice, CudaFunction, CudaSlice, DeviceSlice, LaunchAsync, LaunchConfig};
use cudarc::nvrtc::{compile_ptx_with_opts, CompileOptions, Ptx};
use gumol_core::Matrix3;
use std::sync::Arc;

use super::profile::GpuProfile;
use crate::GpuError;

/// Reusable device + host scratch buffers for deterministic block-reduced 3×3
/// atomic virial accumulation (`grid_dim * 9` FP64 partials, zero FP atomics).
#[derive(Default)]
pub(crate) struct BlockVirialScratch {
    device_buf: Option<CudaSlice<f64>>,
    host_buf: Vec<f64>,
}

impl BlockVirialScratch {
    pub(crate) fn ensure_device(
        &mut self,
        device: &Arc<CudaDevice>,
        n_blocks: u32,
    ) -> Result<&mut CudaSlice<f64>, GpuError> {
        let needed = (n_blocks as usize) * 9;
        if self.device_buf.as_ref().is_none_or(|b| b.len() < needed) {
            self.device_buf = Some(
                device
                    .alloc_zeros::<f64>(needed.max(9))
                    .map_err(|_| GpuError::MemoryAllocationFailed)?,
            );
        }
        Ok(self.device_buf.as_mut().unwrap())
    }

    pub(crate) fn download_sum(
        &mut self,
        device: &Arc<CudaDevice>,
        n_blocks: u32,
    ) -> Result<Matrix3, GpuError> {
        let needed = (n_blocks as usize) * 9;
        if needed == 0 {
            return Ok(Matrix3::zero());
        }
        self.host_buf.resize(needed, 0.0);
        let buf = self.device_buf.as_ref().expect("block virials allocated");
        device
            .dtoh_sync_copy_into(&buf.slice(0..needed), &mut self.host_buf)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let mut sum = [0.0_f64; 9];
        for chunk in self.host_buf.chunks_exact(9) {
            for c in 0..9 {
                sum[c] += chunk[c];
            }
        }
        Ok(Matrix3::new([
            [sum[0], sum[1], sum[2]],
            [sum[3], sum[4], sum[5]],
            [sum[6], sum[7], sum[8]],
        ]))
    }
}

/// Number of doubles per pair-type parameter block in the GPU parameter table.
pub const PAIR_PARAMS_SIZE: usize = 24;

/// Potential type identifiers (must match CUDA kernel constants).
pub const POT_LJ: i32 = 0;
pub const POT_ZBL: i32 = 1;
pub const POT_SPLINE_ZBL_LJ: i32 = 2;
pub const POT_LJ_AB: i32 = 3;

// ============================================================================
// Generalized multi-potential kernel with shared memory tiling
// ============================================================================

const GENERALIZED_KERNEL_SRC: &str = r#"
#define POT_LJ 0
#define POT_ZBL 1
#define POT_SPLINE 2
#define POT_LJ_AB 3
#define PAIR_PARAMS_SIZE 24
#define TILE_SIZE 128

// Precomputed minimum-image helper hoisted once per thread before neighbor loops
// to eliminate inner-loop FP64 divisions and repeated global cell loads.
struct FastCell {
    int triclinic;
    double a, b, c;
    double inv_a, inv_b, inv_c;
    double h00, h01, h02, h10, h11, h12, h20, h21, h22;
    double i00, i01, i02, i10, i11, i12, i20, i21, i22;
};

__device__ __forceinline__ FastCell load_fast_cell(const double* __restrict__ cell) {
    FastCell fc;
    fc.triclinic = (cell[3] > 0.5) ? 1 : 0;
    if (fc.triclinic) {
        fc.a = fc.b = fc.c = 0.0;
        fc.inv_a = fc.inv_b = fc.inv_c = 0.0;
        fc.h00 = cell[4];  fc.h01 = cell[5];  fc.h02 = cell[6];
        fc.h10 = cell[7];  fc.h11 = cell[8];  fc.h12 = cell[9];
        fc.h20 = cell[10]; fc.h21 = cell[11]; fc.h22 = cell[12];
        fc.i00 = cell[13]; fc.i01 = cell[14]; fc.i02 = cell[15];
        fc.i10 = cell[16]; fc.i11 = cell[17]; fc.i12 = cell[18];
        fc.i20 = cell[19]; fc.i21 = cell[20]; fc.i22 = cell[21];
    } else {
        fc.a = cell[0];
        fc.b = cell[1];
        fc.c = cell[2];
        fc.inv_a = (fc.a > 1e-10 && isfinite(fc.a)) ? (1.0 / fc.a) : 0.0;
        fc.inv_b = (fc.b > 1e-10 && isfinite(fc.b)) ? (1.0 / fc.b) : 0.0;
        fc.inv_c = (fc.c > 1e-10 && isfinite(fc.c)) ? (1.0 / fc.c) : 0.0;
        fc.h00 = fc.h01 = fc.h02 = fc.h10 = fc.h11 = fc.h12 = fc.h20 = fc.h21 = fc.h22 = 0.0;
        fc.i00 = fc.i01 = fc.i02 = fc.i10 = fc.i11 = fc.i12 = fc.i20 = fc.i21 = fc.i22 = 0.0;
    }
    return fc;
}

__device__ __forceinline__ void apply_fast_pbc(
    double& dx,
    double& dy,
    double& dz,
    const FastCell& fc
) {
    if (fc.triclinic) {
        double s0 = fc.i00 * dx + fc.i01 * dy + fc.i02 * dz;
        double s1 = fc.i10 * dx + fc.i11 * dy + fc.i12 * dz;
        double s2 = fc.i20 * dx + fc.i21 * dy + fc.i22 * dz;
        s0 -= round(s0);
        s1 -= round(s1);
        s2 -= round(s2);
        dx = fc.h00 * s0 + fc.h01 * s1 + fc.h02 * s2;
        dy = fc.h10 * s0 + fc.h11 * s1 + fc.h12 * s2;
        dz = fc.h20 * s0 + fc.h21 * s1 + fc.h22 * s2;
    } else {
        if (fc.inv_a != 0.0) dx -= round(dx * fc.inv_a) * fc.a;
        if (fc.inv_b != 0.0) dy -= round(dy * fc.inv_b) * fc.b;
        if (fc.inv_c != 0.0) dz -= round(dz * fc.inv_c) * fc.c;
    }
}

// Exact orthorhombic and triclinic minimum-image PBC matching UnitCell::vector_image.
__device__ __forceinline__ void apply_cell_pbc(
    double& dx,
    double& dy,
    double& dz,
    const double* __restrict__ cell
) {
    if (cell[3] > 0.5) {
        double s0 = cell[13] * dx + cell[14] * dy + cell[15] * dz;
        double s1 = cell[16] * dx + cell[17] * dy + cell[18] * dz;
        double s2 = cell[19] * dx + cell[20] * dy + cell[21] * dz;
        s0 -= round(s0);
        s1 -= round(s1);
        s2 -= round(s2);
        dx = cell[4] * s0 + cell[5] * s1 + cell[6] * s2;
        dy = cell[7] * s0 + cell[8] * s1 + cell[9] * s2;
        dz = cell[10] * s0 + cell[11] * s1 + cell[12] * s2;
    } else {
        double cell_a = cell[0];
        double cell_b = cell[1];
        double cell_c = cell[2];
        if (cell_a > 1e-10 && isfinite(cell_a)) dx -= round(dx / cell_a) * cell_a;
        if (cell_b > 1e-10 && isfinite(cell_b)) dy -= round(dy / cell_b) * cell_b;
        if (cell_c > 1e-10 && isfinite(cell_c)) dz -= round(dz / cell_c) * cell_c;
    }
}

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

__device__ double lj_ab_force(double r, double a, double b) {
    double r2 = r * r;
    double r6 = r2 * r2 * r2;
    double r7 = r6 * r;
    return 12.0 * a / (r6 * r7) - 6.0 * b / r7;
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
    double raw_force = 0.0;
    switch (pot_type) {
        case POT_LJ:
            raw_force = lj_force(r, params[2], params[3]);
            break;
        case POT_ZBL:
            raw_force = zbl_force(r, params[2], params[3]);
            break;
        case POT_SPLINE:
            raw_force = spline_force(r, params);
            break;
        case POT_LJ_AB:
            raw_force = lj_ab_force(r, params[2], params[3]);
            break;
        default:
            return 0.0;
    }
    return raw_force - params[20];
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

extern "C" __global__ void general_forces_tiled_cell(
    const double* __restrict__ positions,
    const int*    __restrict__ atom_types,
    double*       __restrict__ forces,
    const double* __restrict__ pair_params,
    const double* __restrict__ cell_matrix,
    const int     n_atoms,
    const int     n_types
) {
    __shared__ double s_pos[TILE_SIZE * 3];
    __shared__ int    s_type[TILE_SIZE];

    int i = blockIdx.x * blockDim.x + threadIdx.x;
    double xi = 0.0, yi = 0.0, zi = 0.0;
    int type_i = 0;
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
                apply_cell_pbc(dx, dy, dz, cell_matrix);

                double r2 = dx * dx + dy * dy + dz * dz;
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
        if ((int)pp[0] == POT_LJ && pp[20] == 0.0) {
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

extern "C" __global__ void general_forces_csr_cell(
    const double* __restrict__ positions,
    const int* __restrict__ atom_types,
    double* __restrict__ forces,
    const double* __restrict__ pair_params,
    const int n_atoms, const int n_types,
    const double* __restrict__ cell_matrix,
    const int* __restrict__ offsets, const int* __restrict__ neighbors
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;
    const FastCell fc = load_fast_cell(cell_matrix);
    const double xi = positions[3*i];
    const double yi = positions[3*i+1];
    const double zi = positions[3*i+2];
    const int ti_row = atom_types[i] * n_types;
    double fx = 0.0, fy = 0.0, fz = 0.0;
    const int begin = offsets[i];
    const int end = offsets[i + 1];
    for (int k = begin; k < end; ++k) {
        int j = neighbors[k];
        double dx = xi - positions[3*j];
        double dy = yi - positions[3*j+1];
        double dz = zi - positions[3*j+2];
        apply_fast_pbc(dx, dy, dz, fc);
        const double* pp = &pair_params[(ti_row + atom_types[j])*PAIR_PARAMS_SIZE];
        double r2 = dx*dx + dy*dy + dz*dz;
        if (r2 >= pp[1]*pp[1] || r2 <= 1e-20) continue;
        double scale;
        int pot = (int)pp[0];
        if (pot == POT_LJ && pp[20] == 0.0) {
            double inv_r = rsqrt(r2);
            double inv_r2 = inv_r * inv_r;
            double s2 = pp[2]*pp[2]*inv_r2;
            double s6 = s2*s2*s2;
            scale = 24.0*pp[3]*(2.0*s6*s6 - s6)*inv_r2;
        } else if (pot == POT_LJ_AB && pp[20] == 0.0) {
            if (pp[2] == 0.0 && pp[3] == 0.0) {
                scale = 0.0;
            } else {
                double inv_r = rsqrt(r2);
                double inv_r2 = inv_r * inv_r;
                double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                scale = (12.0*pp[2]*inv_r6 - 6.0*pp[3])*inv_r6*inv_r2;
            }
        } else {
            double r = sqrt(r2);
            scale = compute_pair_force(r, pp)/r;
        }
        fx += scale*dx; fy += scale*dy; fz += scale*dz;
    }
    forces[3*i] = fx; forces[3*i+1] = fy; forces[3*i+2] = fz;
}

// Fused LJ/general-pair + real-space Coulomb (Wolf mode=0, Ewald/PME mode=1)
// in a single CSR neighbor traversal. Writes combined forces directly into
// `forces`, eliminating the second 107M-neighbor pass and device add copy.
// Uses `&coulomb_params[6]` for the 22-double cell descriptor (12 kernel args).
extern "C" __global__ void fused_nonbonded_csr_cell(
    const double* __restrict__ positions,
    const int* __restrict__ atom_types,
    const double* __restrict__ charges,
    double* __restrict__ forces,
    const double* __restrict__ pair_params,
    const double* __restrict__ coulomb_params,
    const int n_atoms,
    const int n_types,
    const int coulomb_mode,
    const double max_pair_cut2,
    const int* __restrict__ offsets,
    const int* __restrict__ neighbors
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    const FastCell fc = load_fast_cell(&coulomb_params[6]);
    const double alpha = coulomb_params[0];
    const double coul_cut = coulomb_params[1];
    const double force_shift = coulomb_params[3];
    const double prefactor = coulomb_params[4];
    const double alpha_two_over_sqrt_pi = alpha * coulomb_params[5];
    const double alpha2 = alpha * alpha;
    const double coul_cut2 = coul_cut * coul_cut;
    const double max_cut2 = (max_pair_cut2 > coul_cut2) ? max_pair_cut2 : coul_cut2;

    const double xi = positions[3 * i];
    const double yi = positions[3 * i + 1];
    const double zi = positions[3 * i + 2];
    const double qi = charges[i];
    const int ti_row = atom_types[i] * n_types;

    double fx = 0.0, fy = 0.0, fz = 0.0;
    const int begin = offsets[i];
    const int end = offsets[i + 1];

    for (int k = begin; k < end; ++k) {
        const int j = neighbors[k];
        if (j == i) continue;

        double dx = xi - positions[3 * j];
        double dy = yi - positions[3 * j + 1];
        double dz = zi - positions[3 * j + 2];
        apply_fast_pbc(dx, dy, dz, fc);

        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 > max_cut2 || r2 < 1e-24) continue;

        const double inv_r = rsqrt(r2);
        const double inv_r2 = inv_r * inv_r;
        double scale = 0.0;

        if (r2 <= max_pair_cut2 && r2 > 1e-20) {
            const double* pp = &pair_params[(ti_row + atom_types[j]) * PAIR_PARAMS_SIZE];
            const double pcut = pp[1];
            if (r2 < pcut * pcut) {
                const int pot = (int)pp[0];
                if (pot == POT_LJ && pp[20] == 0.0) {
                    const double s2 = pp[2] * pp[2] * inv_r2;
                    const double s6 = s2 * s2 * s2;
                    scale += 24.0 * pp[3] * (2.0 * s6 * s6 - s6) * inv_r2;
                } else if (pot == POT_LJ_AB && pp[20] == 0.0) {
                    if (pp[2] != 0.0 || pp[3] != 0.0) {
                        const double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                        scale += (12.0 * pp[2] * inv_r6 - 6.0 * pp[3]) * inv_r6 * inv_r2;
                    }
                } else {
                    const double r = r2 * inv_r;
                    scale += compute_pair_force(r, pp) * inv_r;
                }
            }
        }

        if (qi != 0.0 && r2 <= coul_cut2) {
            const double qj = charges[j];
            const double qiqj = qi * qj;
            if (qiqj != 0.0) {
                const double r = r2 * inv_r;
                const double erfc_ar = erfc(alpha * r);
                const double exp_term = exp(-alpha2 * r2);
                if (coulomb_mode == 0) {
                    const double factor = erfc_ar * inv_r2 + alpha_two_over_sqrt_pi * exp_term * inv_r;
                    scale += qiqj * (factor - force_shift) * prefactor * inv_r;
                } else {
                    const double damping = alpha_two_over_sqrt_pi * exp_term;
                    scale += qiqj * prefactor * (damping + erfc_ar * inv_r) * inv_r2;
                }
            }
        }

        if (scale != 0.0) {
            fx += scale * dx;
            fy += scale * dy;
            fz += scale * dz;
        }
    }

    forces[3 * i] = fx;
    forces[3 * i + 1] = fy;
    forces[3 * i + 2] = fz;
}

__device__ __forceinline__ void block_reduce_virial9(
    const double v[9],
    double* __restrict__ block_virials
) {
    __shared__ double s_red[1024];
    int tid = threadIdx.x;
    int p2 = 1;
    while (p2 < blockDim.x) p2 <<= 1;
    for (int c = 0; c < 9; ++c) {
        s_red[tid] = v[c];
        __syncthreads();
        for (int s = p2 >> 1; s > 0; s >>= 1) {
            if (tid < s && tid + s < blockDim.x) {
                s_red[tid] += s_red[tid + s];
            }
            __syncthreads();
        }
        if (tid == 0) {
            block_virials[(long long)blockIdx.x * 9LL + c] = s_red[0];
        }
        __syncthreads();
    }
}

extern "C" __global__ void general_forces_csr_cell_virial(
    const double* __restrict__ positions,
    const int* __restrict__ atom_types,
    double* __restrict__ forces,
    const double* __restrict__ pair_params,
    const int n_atoms, const int n_types,
    const double* __restrict__ cell_matrix,
    const int* __restrict__ offsets, const int* __restrict__ neighbors,
    double* __restrict__ block_virials
) {
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n_atoms) {
        const FastCell fc = load_fast_cell(cell_matrix);
        const double xi = positions[3*i];
        const double yi = positions[3*i+1];
        const double zi = positions[3*i+2];
        const int ti_row = atom_types[i] * n_types;
        double fx = 0.0, fy = 0.0, fz = 0.0;
        const int begin = offsets[i];
        const int end = offsets[i + 1];
        for (int k = begin; k < end; ++k) {
            int j = neighbors[k];
            double dx = xi - positions[3*j];
            double dy = yi - positions[3*j+1];
            double dz = zi - positions[3*j+2];
            apply_fast_pbc(dx, dy, dz, fc);
            const double* pp = &pair_params[(ti_row + atom_types[j])*PAIR_PARAMS_SIZE];
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 >= pp[1]*pp[1] || r2 <= 1e-20) continue;
            double scale;
            int pot = (int)pp[0];
            if (pot == POT_LJ && pp[20] == 0.0) {
                double inv_r = rsqrt(r2);
                double inv_r2 = inv_r * inv_r;
                double s2 = pp[2]*pp[2]*inv_r2;
                double s6 = s2*s2*s2;
                scale = 24.0*pp[3]*(2.0*s6*s6 - s6)*inv_r2;
            } else if (pot == POT_LJ_AB && pp[20] == 0.0) {
                if (pp[2] == 0.0 && pp[3] == 0.0) {
                    scale = 0.0;
                } else {
                    double inv_r = rsqrt(r2);
                    double inv_r2 = inv_r * inv_r;
                    double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                    scale = (12.0*pp[2]*inv_r6 - 6.0*pp[3])*inv_r6*inv_r2;
                }
            } else {
                double r = sqrt(r2);
                scale = compute_pair_force(r, pp)/r;
            }
            double fix = scale * dx;
            double fiy = scale * dy;
            double fiz = scale * dz;
            fx += fix; fy += fiy; fz += fiz;
            double h = 0.5;
            v[0] += h * fix * dx; v[1] += h * fix * dy; v[2] += h * fix * dz;
            v[3] += h * fiy * dx; v[4] += h * fiy * dy; v[5] += h * fiy * dz;
            v[6] += h * fiz * dx; v[7] += h * fiz * dy; v[8] += h * fiz * dz;
        }
        forces[3*i] = fx; forces[3*i+1] = fy; forces[3*i+2] = fz;
    }
    block_reduce_virial9(v, block_virials);
}

extern "C" __global__ void general_forces_tiled_cell_virial(
    const double* __restrict__ positions,
    const int*    __restrict__ atom_types,
    double*       __restrict__ forces,
    const double* __restrict__ pair_params,
    const double* __restrict__ cell_matrix,
    const int     n_atoms,
    const int     n_types,
    double*       __restrict__ block_virials
) {
    __shared__ double s_pos[TILE_SIZE * 3];
    __shared__ int    s_type[TILE_SIZE];

    int i = blockIdx.x * blockDim.x + threadIdx.x;
    double xi = 0.0, yi = 0.0, zi = 0.0;
    int type_i = 0;
    if (i < n_atoms) {
        xi = positions[3 * i];
        yi = positions[3 * i + 1];
        zi = positions[3 * i + 2];
        type_i = atom_types[i];
    }

    double fxi = 0.0, fyi = 0.0, fzi = 0.0;
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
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
                apply_cell_pbc(dx, dy, dz, cell_matrix);

                double r2 = dx * dx + dy * dy + dz * dz;
                int type_j = s_type[s];
                const double* pp = &pair_params[(type_i * n_types + type_j) * PAIR_PARAMS_SIZE];
                double cutoff = pp[1];
                if (r2 >= cutoff * cutoff || r2 <= 1e-20) continue;

                double r = sqrt(r2);
                if (r <= 1e-10) continue;
                double scale = compute_pair_force(r, pp) / r;
                double fix = scale * dx;
                double fiy = scale * dy;
                double fiz = scale * dz;
                fxi += fix; fyi += fiy; fzi += fiz;
                v[0] += 0.5 * fix * dx; v[1] += 0.5 * fix * dy; v[2] += 0.5 * fix * dz;
                v[3] += 0.5 * fiy * dx; v[4] += 0.5 * fiy * dy; v[5] += 0.5 * fiy * dz;
                v[6] += 0.5 * fiz * dx; v[7] += 0.5 * fiz * dy; v[8] += 0.5 * fiz * dz;
            }
        }
        __syncthreads();
    }

    if (i < n_atoms) {
        forces[3 * i]     = fxi;
        forces[3 * i + 1] = fyi;
        forces[3 * i + 2] = fzi;
    }
    block_reduce_virial9(v, block_virials);
}
"#;

// ============================================================================
// Kernel compilation (safe static arch interning)
// ============================================================================

/// Intern an NVRTC architecture string (e.g. `"compute_86"`) as `'static` without
/// `unsafe` lifetime transmutation or unbounded leaks.
fn intern_arch_string(arch: &str) -> &'static str {
    match arch {
        "compute_50" => "compute_50",
        "compute_52" => "compute_52",
        "compute_60" => "compute_60",
        "compute_61" => "compute_61",
        "compute_70" => "compute_70",
        "compute_75" => "compute_75",
        "compute_80" => "compute_80",
        "compute_86" => "compute_86",
        "compute_89" => "compute_89",
        "compute_90" => "compute_90",
        other => {
            use std::sync::{Mutex, OnceLock};
            static INTERNED: OnceLock<Mutex<Vec<&'static str>>> = OnceLock::new();
            let mut cache = INTERNED
                .get_or_init(|| Mutex::new(Vec::new()))
                .lock()
                .expect("NVRTC arch intern mutex poisoned");
            if let Some(&existing) = cache.iter().find(|&&s| s == other) {
                existing
            } else {
                let leaked: &'static str = Box::leak(other.to_owned().into_boxed_str());
                cache.push(leaked);
                leaked
            }
        }
    }
}

/// Compile a kernel PTX for the given profile using safe static arch strings.
pub(crate) fn compile_kernel_for_profile(
    source: &str,
    profile: &GpuProfile,
) -> Result<Ptx, GpuError> {
    compile_kernel(source, profile)
}

/// Compile a kernel PTX for the given profile using safe static arch strings.
pub(crate) fn compile_kernel(source: &str, profile: &GpuProfile) -> Result<Ptx, GpuError> {
    let arch = profile.arch_string();
    let arch_static = intern_arch_string(&arch);
    let opts = CompileOptions {
        arch: Some(arch_static),
        ..Default::default()
    };
    compile_ptx_with_opts(source, opts).map_err(|e| GpuError::KernelCompilationFailed {
        arch,
        detail: e.to_string(),
    })
}

// ============================================================================
// Legacy LJ kernel loading and launch
// ============================================================================

fn load_lj_kernel(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func("gumol_lj", "lj_forces") {
        return Ok(());
    }
    let ptx = compile_kernel(LJ_KERNEL_SRC, profile)?;
    device
        .load_ptx(ptx, "gumol_lj", &["lj_forces"])
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Launch the legacy LJ forces kernel (O(N^2) naive version).
#[expect(
    clippy::too_many_arguments,
    reason = "preserve the existing public GPU interface"
)]
#[expect(
    clippy::manual_div_ceil,
    reason = "preserve existing GPU launch overflow behavior until device qualification"
)]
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
#[expect(
    clippy::too_many_arguments,
    reason = "preserve the existing public GPU interface"
)]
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
        && device.has_func("gumol_general", "general_forces_csr")
        && device.has_func("gumol_general", "general_forces_tiled_cell")
        && device.has_func("gumol_general", "general_forces_csr_cell")
        && device.has_func("gumol_general", "general_forces_csr_cell_virial")
        && device.has_func("gumol_general", "general_forces_tiled_cell_virial")
        && device.has_func("gumol_general", "fused_nonbonded_csr_cell")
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
                "general_forces_csr",
                "general_forces_tiled_cell",
                "general_forces_csr_cell",
                "general_forces_csr_cell_virial",
                "general_forces_tiled_cell_virial",
                "fused_nonbonded_csr_cell",
            ],
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Launch fused LJ/general-pair + real-space Coulomb (Wolf/Ewald/PME) forces
/// over a single CSR neighbor traversal, writing combined forces into `forces`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn launch_fused_nonbonded_csr_cell(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    atom_types: &CudaSlice<i32>,
    charges: &CudaSlice<f64>,
    forces: &mut CudaSlice<f64>,
    pair_params: &CudaSlice<f64>,
    coulomb_params: &CudaSlice<f64>,
    n_atoms: usize,
    n_types: usize,
    coulomb_mode: i32,
    max_pair_cutoff: f64,
    offsets: &CudaSlice<i32>,
    neighbors: &CudaSlice<i32>,
) -> Result<(), GpuError> {
    assert!(positions.len() >= 3 * n_atoms, "positions buffer too small");
    assert!(atom_types.len() >= n_atoms, "atom_types buffer too small");
    assert!(charges.len() >= n_atoms, "charges buffer too small");
    assert!(forces.len() >= 3 * n_atoms, "forces buffer too small");
    assert!(
        pair_params.len() >= n_types * n_types * PAIR_PARAMS_SIZE,
        "pair_params buffer too small"
    );
    assert!(coulomb_params.len() >= 28, "coulomb_params buffer too small");
    assert!(offsets.len() > n_atoms, "CSR offsets buffer too small");
    load_generalized_kernel(device, profile)?;
    let func = device
        .get_func("gumol_general", "fused_nonbonded_csr_cell")
        .ok_or(GpuError::KernelLaunchFailed)?;
    let block = profile.block_size;
    let cfg = LaunchConfig {
        grid_dim: ((n_atoms as u32).div_ceil(block).max(1), 1, 1),
        block_dim: (block, 1, 1),
        shared_mem_bytes: 0,
    };
    let max_pair_cut2 = max_pair_cutoff * max_pair_cutoff;
    unsafe {
        func.launch(
            cfg,
            (
                positions,
                atom_types,
                charges,
                forces,
                pair_params,
                coulomb_params,
                n_atoms as i32,
                n_types as i32,
                coulomb_mode,
                max_pair_cut2,
                offsets,
                neighbors,
            ),
        )
    }
    .map_err(|e| GpuError::Driver(e.to_string()))
}

/// Launch pair forces over a Verlet adjacency list supporting orthorhombic and triclinic cells.
#[allow(clippy::too_many_arguments)]
pub(crate) fn launch_general_forces_csr_cell(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    atom_types: &CudaSlice<i32>,
    forces: &mut CudaSlice<f64>,
    pair_params: &CudaSlice<f64>,
    n_atoms: usize,
    n_types: usize,
    cell_matrix: &CudaSlice<f64>,
    offsets: &CudaSlice<i32>,
    neighbors: &CudaSlice<i32>,
) -> Result<(), GpuError> {
    assert!(positions.len() >= 3 * n_atoms, "positions buffer too small");
    assert!(atom_types.len() >= n_atoms, "atom_types buffer too small");
    assert!(forces.len() >= 3 * n_atoms, "forces buffer too small");
    assert!(
        pair_params.len() >= n_types * n_types * PAIR_PARAMS_SIZE,
        "pair_params buffer too small"
    );
    assert!(
        cell_matrix.len() >= crate::memory::CELL_MATRIX_LEN,
        "cell_matrix buffer too small"
    );
    assert!(offsets.len() > n_atoms, "CSR offsets buffer too small");
    load_generalized_kernel(device, profile)?;
    let func = device
        .get_func("gumol_general", "general_forces_csr_cell")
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
                cell_matrix,
                offsets,
                neighbors,
            ),
        )
    }
    .map_err(|e| GpuError::Driver(e.to_string()))
}

/// Launch the generalized tiled force kernel supporting both orthorhombic and triclinic cells.
#[allow(clippy::too_many_arguments)]
pub(crate) fn launch_general_forces_tiled_cell(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    atom_types: &CudaSlice<i32>,
    forces: &mut CudaSlice<f64>,
    pair_params: &CudaSlice<f64>,
    cell_matrix: &CudaSlice<f64>,
    n_atoms: usize,
    n_types: usize,
) -> Result<(), GpuError> {
    assert!(positions.len() >= 3 * n_atoms, "positions buffer too small");
    assert!(atom_types.len() >= n_atoms, "atom_types buffer too small");
    assert!(forces.len() >= 3 * n_atoms, "forces buffer too small");
    assert!(
        pair_params.len() >= n_types * n_types * PAIR_PARAMS_SIZE,
        "pair_params buffer too small"
    );
    assert!(
        cell_matrix.len() >= crate::memory::CELL_MATRIX_LEN,
        "cell_matrix buffer too small"
    );
    load_generalized_kernel(device, profile)?;
    let func: CudaFunction = device
        .get_func("gumol_general", "general_forces_tiled_cell")
        .ok_or(GpuError::KernelLaunchFailed)?;
    let block_size = 128_u32;
    let grid_size = (n_atoms as u32).div_ceil(block_size).max(1);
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
                atom_types,
                forces,
                pair_params,
                cell_matrix,
                n_atoms as i32,
                n_types as i32,
            ),
        )
    }
    .map_err(|_| GpuError::KernelLaunchFailed)?;
    Ok(())
}

/// Launch pair forces and deterministic block-reduced atomic virial over a CSR neighbor list.
#[allow(clippy::too_many_arguments)]
pub(crate) fn launch_general_forces_csr_cell_virial(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    atom_types: &CudaSlice<i32>,
    forces: &mut CudaSlice<f64>,
    pair_params: &CudaSlice<f64>,
    n_atoms: usize,
    n_types: usize,
    cell_matrix: &CudaSlice<f64>,
    offsets: &CudaSlice<i32>,
    neighbors: &CudaSlice<i32>,
    scratch: &mut BlockVirialScratch,
) -> Result<Matrix3, GpuError> {
    if n_atoms == 0 {
        return Ok(Matrix3::zero());
    }
    assert!(positions.len() >= 3 * n_atoms, "positions buffer too small");
    assert!(atom_types.len() >= n_atoms, "atom_types buffer too small");
    assert!(forces.len() >= 3 * n_atoms, "forces buffer too small");
    assert!(
        pair_params.len() >= n_types * n_types * PAIR_PARAMS_SIZE,
        "pair_params buffer too small"
    );
    assert!(
        cell_matrix.len() >= crate::memory::CELL_MATRIX_LEN,
        "cell_matrix buffer too small"
    );
    assert!(offsets.len() > n_atoms, "CSR offsets buffer too small");
    load_generalized_kernel(device, profile)?;
    let func = device
        .get_func("gumol_general", "general_forces_csr_cell_virial")
        .ok_or(GpuError::KernelLaunchFailed)?;
    let block = profile.block_size.clamp(1, 1024);
    let grid = (n_atoms as u32).div_ceil(block).max(1);
    let block_virials = scratch.ensure_device(device, grid)?;
    let cfg = LaunchConfig {
        grid_dim: (grid, 1, 1),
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
                cell_matrix,
                offsets,
                neighbors,
                block_virials,
            ),
        )
    }
    .map_err(|e| GpuError::Driver(e.to_string()))?;
    scratch.download_sum(device, grid)
}

/// Launch tiled O(N²) pair forces and deterministic block-reduced atomic virial.
#[allow(clippy::too_many_arguments)]
pub(crate) fn launch_general_forces_tiled_cell_virial(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    atom_types: &CudaSlice<i32>,
    forces: &mut CudaSlice<f64>,
    pair_params: &CudaSlice<f64>,
    cell_matrix: &CudaSlice<f64>,
    n_atoms: usize,
    n_types: usize,
    scratch: &mut BlockVirialScratch,
) -> Result<Matrix3, GpuError> {
    if n_atoms == 0 {
        return Ok(Matrix3::zero());
    }
    assert!(positions.len() >= 3 * n_atoms, "positions buffer too small");
    assert!(atom_types.len() >= n_atoms, "atom_types buffer too small");
    assert!(forces.len() >= 3 * n_atoms, "forces buffer too small");
    assert!(
        pair_params.len() >= n_types * n_types * PAIR_PARAMS_SIZE,
        "pair_params buffer too small"
    );
    assert!(
        cell_matrix.len() >= crate::memory::CELL_MATRIX_LEN,
        "cell_matrix buffer too small"
    );
    load_generalized_kernel(device, profile)?;
    let func: CudaFunction = device
        .get_func("gumol_general", "general_forces_tiled_cell_virial")
        .ok_or(GpuError::KernelLaunchFailed)?;
    let block_size = 128_u32;
    let grid_size = (n_atoms as u32).div_ceil(block_size).max(1);
    let block_virials = scratch.ensure_device(device, grid_size)?;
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
                atom_types,
                forces,
                pair_params,
                cell_matrix,
                n_atoms as i32,
                n_types as i32,
                block_virials,
            ),
        )
    }
    .map_err(|e| GpuError::Driver(e.to_string()))?;
    scratch.download_sum(device, grid_size)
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
#[expect(
    clippy::too_many_arguments,
    reason = "preserve the existing public GPU interface"
)]
#[expect(
    clippy::manual_div_ceil,
    reason = "preserve existing GPU launch overflow behavior until device qualification"
)]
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
    let shared_mem = block_size * 3 * 8 + block_size * 4;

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
#[expect(
    clippy::too_many_arguments,
    reason = "preserve the existing public GPU interface"
)]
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
    #[expect(
        clippy::too_many_arguments,
        reason = "preserve the existing public GPU interface"
    )]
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

// ============================================================================
// Real-space Coulomb (Wolf and Ewald/PME erfc)
// ============================================================================

const COULOMB_KERNEL_SRC: &str = r#"
struct FastCoulombCell {
    int triclinic;
    double a, b, c;
    double inv_a, inv_b, inv_c;
    double h00, h01, h02, h10, h11, h12, h20, h21, h22;
    double i00, i01, i02, i10, i11, i12, i20, i21, i22;
};

__device__ __forceinline__ FastCoulombCell load_coulomb_cell(const double* __restrict__ cell) {
    FastCoulombCell fc;
    fc.triclinic = (cell[3] > 0.5) ? 1 : 0;
    if (fc.triclinic) {
        fc.a = fc.b = fc.c = 0.0;
        fc.inv_a = fc.inv_b = fc.inv_c = 0.0;
        fc.h00 = cell[4];  fc.h01 = cell[5];  fc.h02 = cell[6];
        fc.h10 = cell[7];  fc.h11 = cell[8];  fc.h12 = cell[9];
        fc.h20 = cell[10]; fc.h21 = cell[11]; fc.h22 = cell[12];
        fc.i00 = cell[13]; fc.i01 = cell[14]; fc.i02 = cell[15];
        fc.i10 = cell[16]; fc.i11 = cell[17]; fc.i12 = cell[18];
        fc.i20 = cell[19]; fc.i21 = cell[20]; fc.i22 = cell[21];
    } else {
        fc.a = cell[0];
        fc.b = cell[1];
        fc.c = cell[2];
        fc.inv_a = (fc.a > 1e-10 && isfinite(fc.a)) ? (1.0 / fc.a) : 0.0;
        fc.inv_b = (fc.b > 1e-10 && isfinite(fc.b)) ? (1.0 / fc.b) : 0.0;
        fc.inv_c = (fc.c > 1e-10 && isfinite(fc.c)) ? (1.0 / fc.c) : 0.0;
        fc.h00 = fc.h01 = fc.h02 = fc.h10 = fc.h11 = fc.h12 = fc.h20 = fc.h21 = fc.h22 = 0.0;
        fc.i00 = fc.i01 = fc.i02 = fc.i10 = fc.i11 = fc.i12 = fc.i20 = fc.i21 = fc.i22 = 0.0;
    }
    return fc;
}

__device__ __forceinline__ void apply_coulomb_pbc(
    double& dx,
    double& dy,
    double& dz,
    const FastCoulombCell& fc
) {
    if (fc.triclinic) {
        double s0 = fc.i00 * dx + fc.i01 * dy + fc.i02 * dz;
        double s1 = fc.i10 * dx + fc.i11 * dy + fc.i12 * dz;
        double s2 = fc.i20 * dx + fc.i21 * dy + fc.i22 * dz;
        s0 -= round(s0);
        s1 -= round(s1);
        s2 -= round(s2);
        dx = fc.h00 * s0 + fc.h01 * s1 + fc.h02 * s2;
        dy = fc.h10 * s0 + fc.h11 * s1 + fc.h12 * s2;
        dz = fc.h20 * s0 + fc.h21 * s1 + fc.h22 * s2;
    } else {
        if (fc.inv_a != 0.0) dx -= round(dx * fc.inv_a) * fc.a;
        if (fc.inv_b != 0.0) dy -= round(dy * fc.inv_b) * fc.b;
        if (fc.inv_c != 0.0) dz -= round(dz * fc.inv_c) * fc.c;
    }
}

template<bool use_neighbors, bool compute_ev>
__device__ void coulomb_sum(
    const double* __restrict__ positions,
    const double* __restrict__ charges,
    double* __restrict__ forces,
    double* __restrict__ energy,
    double* __restrict__ virial,
    const double* __restrict__ params,
    int n,
    int mode, const int* offsets, const int* neighbors
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;

    const double alpha = params[0];
    const double cutoff = params[1];
    const double energy_shift = params[2];
    const double force_shift = params[3];
    const double prefactor = params[4];
    const double two_over_sqrt_pi = params[5];
    const double alpha_two_over_sqrt_pi = alpha * two_over_sqrt_pi;
    const double alpha2 = alpha * alpha;
    const FastCoulombCell fc = load_coulomb_cell(&params[6]);
    const double cutoff2 = cutoff * cutoff;

    const double qi = charges[i];
    const double xi = positions[3 * i];
    const double yi = positions[3 * i + 1];
    const double zi = positions[3 * i + 2];

    double fx = 0.0, fy = 0.0, fz = 0.0;
    double e = 0.0;
    double v00 = 0.0, v01 = 0.0, v02 = 0.0;
    double v10 = 0.0, v11 = 0.0, v12 = 0.0;
    double v20 = 0.0, v21 = 0.0, v22 = 0.0;

    if (compute_ev && mode == 0) {
        // Match Wolf::self_energy_sum, which contributes the negative of this term.
        e = -qi * qi * 0.5 * (energy_shift + alpha_two_over_sqrt_pi) * prefactor;
    }

    const int begin = use_neighbors ? offsets[i] : 0;
    const int end = use_neighbors ? offsets[i + 1] : n;
    for (int k = begin; k < end; ++k) {
        const int j = use_neighbors ? neighbors[k] : k;
        if (j == i) continue;
        const double qj = charges[j];
        const double qiqj = qi * qj;
        if (qiqj == 0.0) continue;

        double dx = xi - positions[3 * j];
        double dy = yi - positions[3 * j + 1];
        double dz = zi - positions[3 * j + 2];
        apply_coulomb_pbc(dx, dy, dz, fc);

        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 > cutoff2 || r2 < 1e-24) continue;
        const double inv_r = rsqrt(r2);
        const double inv_r2 = inv_r * inv_r;
        const double r = r2 * inv_r;
        const double erfc_ar = erfc(alpha * r);
        const double exp_term = exp(-alpha2 * r2);

        double fix, fiy, fiz;
        if (mode == 0) {
            if (compute_ev) e += 0.5 * qiqj * (erfc_ar * inv_r - energy_shift) * prefactor;
            const double factor = erfc_ar * inv_r2 + alpha_two_over_sqrt_pi * exp_term * inv_r;
            const double scale = qiqj * (factor - force_shift) * prefactor * inv_r;
            fix = scale * dx;
            fiy = scale * dy;
            fiz = scale * dz;
        } else {
            if (compute_ev) e += 0.5 * qiqj * prefactor * erfc_ar * inv_r;
            const double damping = alpha_two_over_sqrt_pi * exp_term;
            const double scale = qiqj * prefactor * (damping + erfc_ar * inv_r) * inv_r2;
            fix = scale * dx;
            fiy = scale * dy;
            fiz = scale * dz;
        }
        fx += fix;
        fy += fiy;
        fz += fiz;
        if (compute_ev) {
            v00 += 0.5 * fix * dx;
            v01 += 0.5 * fix * dy;
            v02 += 0.5 * fix * dz;
            v10 += 0.5 * fiy * dx;
            v11 += 0.5 * fiy * dy;
            v12 += 0.5 * fiy * dz;
            v20 += 0.5 * fiz * dx;
            v21 += 0.5 * fiz * dy;
            v22 += 0.5 * fiz * dz;
        }
    }

    forces[3 * i] = fx;
    forces[3 * i + 1] = fy;
    forces[3 * i + 2] = fz;
    if (compute_ev) {
        energy[i] = e;
        virial[9 * i] = v00;
        virial[9 * i + 1] = v01;
        virial[9 * i + 2] = v02;
        virial[9 * i + 3] = v10;
        virial[9 * i + 4] = v11;
        virial[9 * i + 5] = v12;
        virial[9 * i + 6] = v20;
        virial[9 * i + 7] = v21;
        virial[9 * i + 8] = v22;
    }
}

extern "C" __global__ void coulomb_real_space(
    const double* positions, const double* charges, double* forces,
    double* energy, double* virial, const double* params, int n, int mode
) {
    coulomb_sum<false, true>(positions, charges, forces, energy, virial, params, n, mode, nullptr, nullptr);
}

extern "C" __global__ void coulomb_real_space_csr(
    const double* positions, const double* charges, double* forces,
    double* energy, double* virial, const double* params, int n, int mode,
    const int* offsets, const int* neighbors
) {
    coulomb_sum<true, true>(positions, charges, forces, energy, virial, params, n, mode, offsets, neighbors);
}

extern "C" __global__ void coulomb_real_space_forces_only(
    const double* positions, const double* charges, double* forces,
    const double* params, int n, int mode
) {
    coulomb_sum<false, false>(positions, charges, forces, nullptr, nullptr, params, n, mode, nullptr, nullptr);
}

extern "C" __global__ void coulomb_real_space_csr_forces_only(
    const double* positions, const double* charges, double* forces,
    const double* params, int n, int mode,
    const int* offsets, const int* neighbors
) {
    coulomb_sum<true, false>(positions, charges, forces, nullptr, nullptr, params, n, mode, offsets, neighbors);
}

template<bool use_neighbors>
__device__ void coulomb_sum_virial_blocks(
    const double* __restrict__ positions,
    const double* __restrict__ charges,
    double* __restrict__ forces,
    double* __restrict__ block_virials,
    const double* __restrict__ params,
    int n,
    int mode, const int* offsets, const int* neighbors
) {
    __shared__ double s_red[1024];
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const double alpha = params[0];
        const double cutoff = params[1];
        const double force_shift = params[3];
        const double prefactor = params[4];
        const double two_over_sqrt_pi = params[5];
        const double alpha_two_over_sqrt_pi = alpha * two_over_sqrt_pi;
        const double alpha2 = alpha * alpha;
        const FastCoulombCell fc = load_coulomb_cell(&params[6]);
        const double cutoff2 = cutoff * cutoff;

        const double qi = charges[i];
        const double xi = positions[3 * i];
        const double yi = positions[3 * i + 1];
        const double zi = positions[3 * i + 2];

        double fx = 0.0, fy = 0.0, fz = 0.0;
        const int begin = use_neighbors ? offsets[i] : 0;
        const int end = use_neighbors ? offsets[i + 1] : n;
        for (int k = begin; k < end; ++k) {
            const int j = use_neighbors ? neighbors[k] : k;
            if (j == i) continue;
            const double qj = charges[j];
            const double qiqj = qi * qj;
            if (qiqj == 0.0) continue;

            double dx = xi - positions[3 * j];
            double dy = yi - positions[3 * j + 1];
            double dz = zi - positions[3 * j + 2];
            apply_coulomb_pbc(dx, dy, dz, fc);

            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 > cutoff2 || r2 < 1e-24) continue;
            const double inv_r = rsqrt(r2);
            const double inv_r2 = inv_r * inv_r;
            const double r = r2 * inv_r;
            const double erfc_ar = erfc(alpha * r);
            const double exp_term = exp(-alpha2 * r2);

            double scale;
            if (mode == 0) {
                const double factor = erfc_ar * inv_r2 + alpha_two_over_sqrt_pi * exp_term * inv_r;
                scale = qiqj * (factor - force_shift) * prefactor * inv_r;
            } else {
                const double damping = alpha_two_over_sqrt_pi * exp_term;
                scale = qiqj * prefactor * (damping + erfc_ar * inv_r) * inv_r2;
            }
            const double fix = scale * dx;
            const double fiy = scale * dy;
            const double fiz = scale * dz;
            fx += fix; fy += fiy; fz += fiz;
            v[0] += 0.5 * fix * dx; v[1] += 0.5 * fix * dy; v[2] += 0.5 * fix * dz;
            v[3] += 0.5 * fiy * dx; v[4] += 0.5 * fiy * dy; v[5] += 0.5 * fiy * dz;
            v[6] += 0.5 * fiz * dx; v[7] += 0.5 * fiz * dy; v[8] += 0.5 * fiz * dz;
        }
        forces[3 * i] = fx;
        forces[3 * i + 1] = fy;
        forces[3 * i + 2] = fz;
    }

    int tid = threadIdx.x;
    int p2 = 1;
    while (p2 < blockDim.x) p2 <<= 1;
    for (int c = 0; c < 9; ++c) {
        s_red[tid] = v[c];
        __syncthreads();
        for (int s = p2 >> 1; s > 0; s >>= 1) {
            if (tid < s && tid + s < blockDim.x) {
                s_red[tid] += s_red[tid + s];
            }
            __syncthreads();
        }
        if (tid == 0) {
            block_virials[(long long)blockIdx.x * 9LL + c] = s_red[0];
        }
        __syncthreads();
    }
}

extern "C" __global__ void coulomb_real_space_virial_blocks(
    const double* positions, const double* charges, double* forces,
    double* block_virials, const double* params, int n, int mode
) {
    coulomb_sum_virial_blocks<false>(positions, charges, forces, block_virials, params, n, mode, nullptr, nullptr);
}

extern "C" __global__ void coulomb_real_space_csr_virial_blocks(
    const double* positions, const double* charges, double* forces,
    double* block_virials, const double* params, int n, int mode,
    const int* offsets, const int* neighbors
) {
    coulomb_sum_virial_blocks<true>(positions, charges, forces, block_virials, params, n, mode, offsets, neighbors);
}
"#;

fn load_coulomb_kernel(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func("gumol_coulomb", "coulomb_real_space")
        && device.has_func("gumol_coulomb", "coulomb_real_space_csr_forces_only")
        && device.has_func("gumol_coulomb", "coulomb_real_space_csr_virial_blocks")
    {
        return Ok(());
    }
    let ptx = compile_kernel(COULOMB_KERNEL_SRC, profile)?;
    device
        .load_ptx(
            ptx,
            "gumol_coulomb",
            &[
                "coulomb_real_space",
                "coulomb_real_space_csr",
                "coulomb_real_space_forces_only",
                "coulomb_real_space_csr_forces_only",
                "coulomb_real_space_virial_blocks",
                "coulomb_real_space_csr_virial_blocks",
            ],
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Launch the all-pairs real-space Coulomb kernel.
///
/// `mode` is 0 for Wolf and 1 for the Ewald/PME erfc sum. `params` is
/// alpha, cutoff, energy shift, force shift, 1/(4 pi epsilon0), 2/sqrt(pi),
/// followed by the 22-double cell descriptor (or 3 orthorhombic lengths for legacy callers).
#[expect(
    clippy::too_many_arguments,
    reason = "preserve the existing public GPU interface"
)]
pub fn launch_coulomb_real_space(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    charges: &CudaSlice<f64>,
    forces: &mut CudaSlice<f64>,
    energy: &mut CudaSlice<f64>,
    virial: &mut CudaSlice<f64>,
    params: &CudaSlice<f64>,
    n_atoms: usize,
    mode: i32,
) -> Result<(), GpuError> {
    if params.len() == 9 {
        let legacy = device.dtoh_sync_copy(params).map_err(|e| GpuError::Driver(e.to_string()))?;
        let mut padded = [0.0; 28];
        padded[..9].copy_from_slice(&legacy);
        let padded_dev =
            device.htod_sync_copy(&padded).map_err(|e| GpuError::Driver(e.to_string()))?;
        return launch_coulomb(
            device,
            profile,
            positions,
            charges,
            forces,
            energy,
            virial,
            &padded_dev,
            n_atoms,
            mode,
            None,
        );
    }
    launch_coulomb(
        device, profile, positions, charges, forces, energy, virial, params, n_atoms, mode, None,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "mirrors the two CUDA entry points"
)]
pub(crate) fn launch_coulomb(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    charges: &CudaSlice<f64>,
    forces: &mut CudaSlice<f64>,
    energy: &mut CudaSlice<f64>,
    virial: &mut CudaSlice<f64>,
    params: &CudaSlice<f64>,
    n_atoms: usize,
    mode: i32,
    neighbors: Option<(&CudaSlice<i32>, &CudaSlice<i32>)>,
) -> Result<(), GpuError> {
    if n_atoms == 0 {
        return Ok(());
    }
    // The flattened virial has the largest signed index in the kernel.
    if n_atoms > i32::MAX as usize / 9
        || !(1..=1024).contains(&profile.block_size)
        || positions.len() < 3 * n_atoms
        || charges.len() < n_atoms
        || forces.len() < 3 * n_atoms
        || energy.len() < n_atoms
        || virial.len() < 9 * n_atoms
        || params.len() < 28
    {
        return Err(GpuError::DeviceNotSupported);
    }
    load_coulomb_kernel(device, profile)?;
    let name = if neighbors.is_some() {
        "coulomb_real_space_csr"
    } else {
        "coulomb_real_space"
    };
    let func = device.get_func("gumol_coulomb", name).ok_or(GpuError::KernelLaunchFailed)?;
    let n = n_atoms as i32;
    let cfg = LaunchConfig {
        grid_dim: ((n_atoms as u32).div_ceil(profile.block_size), 1, 1),
        block_dim: (profile.block_size, 1, 1),
        shared_mem_bytes: 0,
    };
    // SAFETY: both entry points use the checked array sizes and signatures above.
    // CSR indices come exclusively from the current, size-matched core adjacency.
    let launched = unsafe {
        match neighbors {
            Some((offsets, atoms)) => func.launch(
                cfg,
                (positions, charges, forces, energy, virial, params, n, mode, offsets, atoms),
            ),
            None => func.launch(cfg, (positions, charges, forces, energy, virial, params, n, mode)),
        }
    };
    launched.map_err(|_| GpuError::KernelLaunchFailed)
}

/// Launch the force-only real-space Coulomb kernel (skips energy and virial computation/writes).
#[expect(
    clippy::too_many_arguments,
    reason = "mirrors the force-only CUDA entry points"
)]
pub(crate) fn launch_coulomb_forces_only(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    charges: &CudaSlice<f64>,
    forces: &mut CudaSlice<f64>,
    params: &CudaSlice<f64>,
    n_atoms: usize,
    mode: i32,
    neighbors: Option<(&CudaSlice<i32>, &CudaSlice<i32>)>,
) -> Result<(), GpuError> {
    if n_atoms == 0 {
        return Ok(());
    }
    if n_atoms > i32::MAX as usize / 3
        || !(1..=1024).contains(&profile.block_size)
        || positions.len() < 3 * n_atoms
        || charges.len() < n_atoms
        || forces.len() < 3 * n_atoms
        || params.len() < 28
    {
        return Err(GpuError::DeviceNotSupported);
    }
    load_coulomb_kernel(device, profile)?;
    let name = if neighbors.is_some() {
        "coulomb_real_space_csr_forces_only"
    } else {
        "coulomb_real_space_forces_only"
    };
    let func = device.get_func("gumol_coulomb", name).ok_or(GpuError::KernelLaunchFailed)?;
    let n = n_atoms as i32;
    let cfg = LaunchConfig {
        grid_dim: ((n_atoms as u32).div_ceil(profile.block_size), 1, 1),
        block_dim: (profile.block_size, 1, 1),
        shared_mem_bytes: 0,
    };
    let launched = unsafe {
        match neighbors {
            Some((offsets, atoms)) => {
                func.launch(cfg, (positions, charges, forces, params, n, mode, offsets, atoms))
            }
            None => func.launch(cfg, (positions, charges, forces, params, n, mode)),
        }
    };
    launched.map_err(|_| GpuError::KernelLaunchFailed)
}

#[expect(
    clippy::too_many_arguments,
    reason = "mirrors the two CUDA entry points"
)]
pub(crate) fn launch_coulomb_forces_and_virial(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    positions: &CudaSlice<f64>,
    charges: &CudaSlice<f64>,
    forces: &mut CudaSlice<f64>,
    params: &CudaSlice<f64>,
    n_atoms: usize,
    mode: i32,
    neighbors: Option<(&CudaSlice<i32>, &CudaSlice<i32>)>,
    scratch: &mut BlockVirialScratch,
) -> Result<Matrix3, GpuError> {
    if n_atoms == 0 {
        return Ok(Matrix3::zero());
    }
    if n_atoms > i32::MAX as usize / 3
        || !(1..=1024).contains(&profile.block_size)
        || positions.len() < 3 * n_atoms
        || charges.len() < n_atoms
        || forces.len() < 3 * n_atoms
        || params.len() < 28
    {
        return Err(GpuError::DeviceNotSupported);
    }
    load_coulomb_kernel(device, profile)?;
    let name = if neighbors.is_some() {
        "coulomb_real_space_csr_virial_blocks"
    } else {
        "coulomb_real_space_virial_blocks"
    };
    let func = device.get_func("gumol_coulomb", name).ok_or(GpuError::KernelLaunchFailed)?;
    let n = n_atoms as i32;
    let grid = (n_atoms as u32).div_ceil(profile.block_size).max(1);
    let block_virials = scratch.ensure_device(device, grid)?;
    let cfg = LaunchConfig {
        grid_dim: (grid, 1, 1),
        block_dim: (profile.block_size, 1, 1),
        shared_mem_bytes: 0,
    };
    let launched = unsafe {
        match neighbors {
            Some((offsets, atoms)) => func.launch(
                cfg,
                (positions, charges, forces, block_virials, params, n, mode, offsets, atoms),
            ),
            None => func.launch(cfg, (positions, charges, forces, block_virials, params, n, mode)),
        }
    };
    launched.map_err(|_| GpuError::KernelLaunchFailed)?;
    scratch.download_sum(device, grid)
}
