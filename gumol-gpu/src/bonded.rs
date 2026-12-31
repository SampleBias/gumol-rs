// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Deterministic FP64 CUDA kernels for bonded forces and 1-2/1-3/1-4 exclusions:
//! - Bonds (`Harmonic`, `Morse`), angles (`Harmonic`, `CosineHarmonic`, `Morse`),
//!   and proper/improper dihedrals (`Torsion`, `TorsionSum`, `Harmonic`,
//!   `CosineHarmonic`, `Morse`)
//! - Intramolecular pair exclusions and 1-4 Lennard-Jones scaling deltas
//! - Intramolecular Wolf/Ewald/PME Coulomb exclusions and 1-4 scaling deltas
//!
//! Uses a two-phase Term-Eval + Per-Atom Gather CSR pipeline with zero
//! floating-point atomics, guaranteeing bit-for-bit deterministic accumulation
//! across runs and fresh-process restarts while supporting orthorhombic,
//! triclinic, and infinite unit cells.

use std::sync::Arc;

use cudarc::driver::{CudaDevice, CudaSlice, DeviceSlice, LaunchAsync, LaunchConfig};
use gumol_core::energy::GpuBondedPotential;
use gumol_core::{Matrix3, System};

use crate::kernels::{compile_kernel_for_profile, BlockVirialScratch};
use crate::profile::GpuProfile;
use crate::GpuError;

const MODULE_NAME: &str = "gumol_bonded";

const BONDED_KERNEL_SRC: &str = r#"
#define POT_LJ 0
#define POT_ZBL 1
#define POT_SPLINE 2
#define POT_LJ_AB 3
#define PAIR_PARAMS_SIZE 24

#define BOND_HARMONIC 0
#define BOND_MORSE 1

#define ANGLE_HARMONIC 0
#define ANGLE_COSINE_HARMONIC 1
#define ANGLE_MORSE 2

#define DIH_TORSION_SUM 0
#define DIH_HARMONIC 1
#define DIH_COSINE_HARMONIC 2
#define DIH_MORSE 3

struct FastCell {
    bool is_triclinic;
    double a, b, c;
    double inv_a, inv_b, inv_c;
};

__device__ __forceinline__ FastCell load_fast_cell(const double* __restrict__ cell) {
    FastCell fc;
    fc.is_triclinic = cell[3] > 0.5;
    fc.a = cell[0];
    fc.b = cell[1];
    fc.c = cell[2];
    fc.inv_a = (!fc.is_triclinic && fc.a > 1e-10 && isfinite(fc.a)) ? (1.0 / fc.a) : 0.0;
    fc.inv_b = (!fc.is_triclinic && fc.b > 1e-10 && isfinite(fc.b)) ? (1.0 / fc.b) : 0.0;
    fc.inv_c = (!fc.is_triclinic && fc.c > 1e-10 && isfinite(fc.c)) ? (1.0 / fc.c) : 0.0;
    return fc;
}

__device__ __forceinline__ void apply_pbc(
    double& dx,
    double& dy,
    double& dz,
    const double* __restrict__ cell,
    const FastCell& fc
) {
    if (fc.is_triclinic) {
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
        if (fc.inv_a > 0.0) dx -= round(dx * fc.inv_a) * fc.a;
        if (fc.inv_b > 0.0) dy -= round(dy * fc.inv_b) * fc.b;
        if (fc.inv_c > 0.0) dz -= round(dz * fc.inv_c) * fc.c;
    }
}

// ---- Pair force helpers matching kernels.rs ----

__device__ __forceinline__ double zbl_phi(double x) {
    return 0.1818 * exp(-3.2 * x)
         + 0.5099 * exp(-0.9423 * x)
         + 0.2802 * exp(-0.4029 * x)
         + 0.02817 * exp(-0.2016 * x);
}

__device__ __forceinline__ double zbl_dphi(double x) {
    return -0.1818 * 3.2    * exp(-3.2    * x)
           -0.5099 * 0.9423 * exp(-0.9423 * x)
           -0.2802 * 0.4029 * exp(-0.4029 * x)
           -0.02817* 0.2016 * exp(-0.2016 * x);
}

__device__ __forceinline__ double lj_force(double r, double sigma, double epsilon) {
    double inv_r = 1.0 / r;
    double s_over_r = sigma * inv_r;
    double s2 = s_over_r * s_over_r;
    double s6 = s2 * s2 * s2;
    double s12 = s6 * s6;
    return -24.0 * epsilon * (s6 - 2.0 * s12) * inv_r;
}

__device__ __forceinline__ double lj_ab_force(double r, double a, double b) {
    double r2 = r * r;
    double r6 = r2 * r2 * r2;
    double r7 = r6 * r;
    return 12.0 * a / (r6 * r7) - 6.0 * b / r7;
}

__device__ __forceinline__ double zbl_force(double r, double coulomb_pre, double screen_len) {
    double x = r / screen_len;
    double phi = zbl_phi(x);
    double dphi_val = zbl_dphi(x);
    return coulomb_pre * (phi / (r * r) - dphi_val / (screen_len * r));
}

__device__ __forceinline__ double spline_force(double r, const double* p) {
    double r_inner = p[2];
    double r_outer = p[3];
    double dr_inv  = p[4];
    if (r <= r_inner) {
        return zbl_force(r, p[5], p[6]);
    } else if (r >= r_outer) {
        return lj_force(r, p[7], p[8]);
    } else {
        double t = (r - r_inner) * dr_inv;
        double dedt = p[15] + t * (p[16] + t * (p[17] + t * (p[18] + t * p[19])));
        return -dedt * dr_inv;
    }
}

__device__ __forceinline__ double compute_pair_force(double r, const double* params) {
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

// ---- Bonded term evaluation kernels ----

extern "C" __global__ void gpu_eval_bonds(
    const int* __restrict__ bond_atoms,
    const int* __restrict__ bond_kinds,
    const double* __restrict__ bond_params,
    const double* __restrict__ positions,
    const double* __restrict__ cell,
    double* __restrict__ slot_forces,
    const int slot_base,
    const int n_bonds
) {
    int b = blockIdx.x * blockDim.x + threadIdx.x;
    if (b >= n_bonds) return;

    FastCell fc = load_fast_cell(cell);
    int i = bond_atoms[2 * b];
    int j = bond_atoms[2 * b + 1];
    double dx = positions[3 * i]     - positions[3 * j];
    double dy = positions[3 * i + 1] - positions[3 * j + 1];
    double dz = positions[3 * i + 2] - positions[3 * j + 2];
    apply_pbc(dx, dy, dz, cell, fc);

    double r = sqrt(dx * dx + dy * dy + dz * dz);
    long long slot = (long long)(slot_base + b) * 3LL;
    if (r <= 1e-10) {
        slot_forces[slot]     = 0.0;
        slot_forces[slot + 1] = 0.0;
        slot_forces[slot + 2] = 0.0;
        return;
    }

    int kind = bond_kinds[b];
    double p0 = bond_params[3 * b];
    double p1 = bond_params[3 * b + 1];
    double p2 = bond_params[3 * b + 2];
    double f_mag = 0.0;
    if (kind == BOND_HARMONIC) {
        // p0 = k, p1 = x0
        f_mag = p0 * (p1 - r);
    } else if (kind == BOND_MORSE) {
        // p0 = a, p1 = depth, p2 = x0
        double e = exp((p2 - r) * p0);
        f_mag = 2.0 * p1 * p0 * e * (e - 1.0);
    }

    double scale = f_mag / r;
    slot_forces[slot]     = scale * dx;
    slot_forces[slot + 1] = scale * dy;
    slot_forces[slot + 2] = scale * dz;
}

extern "C" __global__ void gpu_eval_angles(
    const int* __restrict__ angle_atoms,
    const int* __restrict__ angle_kinds,
    const double* __restrict__ angle_params,
    const double* __restrict__ positions,
    const double* __restrict__ cell,
    double* __restrict__ slot_forces,
    const int slot_base,
    const int n_angles
) {
    int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= n_angles) return;

    FastCell fc = load_fast_cell(cell);
    int i = angle_atoms[3 * a];
    int j = angle_atoms[3 * a + 1];
    int k = angle_atoms[3 * a + 2];

    double r12x = positions[3 * i]     - positions[3 * j];
    double r12y = positions[3 * i + 1] - positions[3 * j + 1];
    double r12z = positions[3 * i + 2] - positions[3 * j + 2];
    apply_pbc(r12x, r12y, r12z, cell, fc);

    double r23x = positions[3 * k]     - positions[3 * j];
    double r23y = positions[3 * k + 1] - positions[3 * j + 1];
    double r23z = positions[3 * k + 2] - positions[3 * j + 2];
    apply_pbc(r23x, r23y, r23z, cell, fc);

    double r12_norm = sqrt(r12x * r12x + r12y * r12y + r12z * r12z);
    double r23_norm = sqrt(r23x * r23x + r23y * r23y + r23z * r23z);
    double r12nx = r12x / r12_norm;
    double r12ny = r12y / r12_norm;
    double r12nz = r12z / r12_norm;
    double r23nx = r23x / r23_norm;
    double r23ny = r23y / r23_norm;
    double r23nz = r23z / r23_norm;

    double cos_t = r12nx * r23nx + r12ny * r23ny + r12nz * r23nz;
    if (cos_t > 1.0) cos_t = 1.0;
    if (cos_t < -1.0) cos_t = -1.0;
    double sin_inv = 1.0 / sqrt(1.0 - cos_t * cos_t);

    double d1x = sin_inv * (cos_t * r12nx - r23nx) / r12_norm;
    double d1y = sin_inv * (cos_t * r12ny - r23ny) / r12_norm;
    double d1z = sin_inv * (cos_t * r12nz - r23nz) / r12_norm;

    double d3x = sin_inv * (cos_t * r23nx - r12nx) / r23_norm;
    double d3y = sin_inv * (cos_t * r23ny - r12ny) / r23_norm;
    double d3z = sin_inv * (cos_t * r23nz - r12nz) / r23_norm;

    double d2x = -(d1x + d3x);
    double d2y = -(d1y + d3y);
    double d2z = -(d1z + d3z);

    double theta = acos(cos_t);
    int kind = angle_kinds[a];
    double p0 = angle_params[3 * a];
    double p1 = angle_params[3 * a + 1];
    double p2 = angle_params[3 * a + 2];
    double f = 0.0;
    if (kind == ANGLE_HARMONIC) {
        f = p0 * (p1 - theta);
    } else if (kind == ANGLE_COSINE_HARMONIC) {
        // p0 = k, p1 = cos_x0
        f = p0 * (cos(theta) - p1) * sin(theta);
    } else if (kind == ANGLE_MORSE) {
        // p0 = a, p1 = depth, p2 = x0
        double e = exp((p2 - theta) * p0);
        f = 2.0 * p1 * p0 * e * (e - 1.0);
    }

    long long base = (long long)(slot_base + 3 * a) * 3LL;
    slot_forces[base]     = f * d1x;
    slot_forces[base + 1] = f * d1y;
    slot_forces[base + 2] = f * d1z;
    slot_forces[base + 3] = f * d2x;
    slot_forces[base + 4] = f * d2y;
    slot_forces[base + 5] = f * d2z;
    slot_forces[base + 6] = f * d3x;
    slot_forces[base + 7] = f * d3y;
    slot_forces[base + 8] = f * d3z;
}

extern "C" __global__ void gpu_eval_dihedrals(
    const int* __restrict__ dih_atoms,
    const int* __restrict__ dih_kinds,
    const int* __restrict__ term_offsets,
    const double* __restrict__ term_params,
    const double* __restrict__ positions,
    const double* __restrict__ cell,
    double* __restrict__ slot_forces,
    const int slot_base,
    const int n_dihedrals
) {
    int d = blockIdx.x * blockDim.x + threadIdx.x;
    if (d >= n_dihedrals) return;

    FastCell fc = load_fast_cell(cell);
    int i = dih_atoms[4 * d];
    int j = dih_atoms[4 * d + 1];
    int k = dih_atoms[4 * d + 2];
    int m = dih_atoms[4 * d + 3];

    double r12x = positions[3 * j]     - positions[3 * i];
    double r12y = positions[3 * j + 1] - positions[3 * i + 1];
    double r12z = positions[3 * j + 2] - positions[3 * i + 2];
    apply_pbc(r12x, r12y, r12z, cell, fc);

    double r23x = positions[3 * k]     - positions[3 * j];
    double r23y = positions[3 * k + 1] - positions[3 * j + 1];
    double r23z = positions[3 * k + 2] - positions[3 * j + 2];
    apply_pbc(r23x, r23y, r23z, cell, fc);

    double r34x = positions[3 * m]     - positions[3 * k];
    double r34y = positions[3 * m + 1] - positions[3 * k + 1];
    double r34z = positions[3 * m + 2] - positions[3 * k + 2];
    apply_pbc(r34x, r34y, r34z, cell, fc);

    // u = r12 x r23
    double ux = r12y * r23z - r12z * r23y;
    double uy = r12z * r23x - r12x * r23z;
    double uz = r12x * r23y - r12y * r23x;

    // v = r23 x r34
    double vx = r23y * r34z - r23z * r34y;
    double vy = r23z * r34x - r23x * r34z;
    double vz = r23x * r34y - r23y * r34x;

    double u_norm2 = ux * ux + uy * uy + uz * uz;
    double v_norm2 = vx * vx + vy * vy + vz * vz;
    double r23_norm2 = r23x * r23x + r23y * r23y + r23z * r23z;
    double r23_norm = sqrt(r23_norm2);

    double c1 = -r23_norm / u_norm2;
    double c4 =  r23_norm / v_norm2;
    double d1x = c1 * ux, d1y = c1 * uy, d1z = c1 * uz;
    double d4x = c4 * vx, d4y = c4 * vy, d4z = c4 * vz;

    double r23_r34 = r23x * r34x + r23y * r34y + r23z * r34z;
    double r12_r23 = r12x * r23x + r12y * r23y + r12z * r23z;
    double a21 = -r12_r23 / r23_norm2 - 1.0;
    double a24 =  r23_r34 / r23_norm2;
    double a34 = -r23_r34 / r23_norm2 - 1.0;
    double a31 =  r12_r23 / r23_norm2;

    double d2x = a21 * d1x + a24 * d4x;
    double d2y = a21 * d1y + a24 * d4y;
    double d2z = a21 * d1z + a24 * d4z;

    double d3x = a34 * d4x + a31 * d1x;
    double d3y = a34 * d4y + a31 * d1y;
    double d3z = a34 * d4z + a31 * d1z;

    double v_dot_r12 = vx * r12x + vy * r12y + vz * r12z;
    double u_dot_v = ux * vx + uy * vy + uz * vz;
    double phi = atan2(r23_norm * v_dot_r12, u_dot_v);

    int kind = dih_kinds[d];
    int start = term_offsets[d];
    int end = term_offsets[d + 1];
    double f = 0.0;
    if (kind == DIH_TORSION_SUM) {
        for (int t = start; t < end; ++t) {
            double n_val = term_params[3 * t];
            double k_val = term_params[3 * t + 1];
            double delta = term_params[3 * t + 2];
            f += k_val * n_val * sin(n_val * phi - delta);
        }
    } else if (kind == DIH_HARMONIC && start < end) {
        double k_val = term_params[3 * start + 1];
        double x0 = term_params[3 * start + 2];
        f = k_val * (x0 - phi);
    } else if (kind == DIH_COSINE_HARMONIC && start < end) {
        double k_val = term_params[3 * start + 1];
        double cos_x0 = term_params[3 * start + 2];
        f = k_val * (cos(phi) - cos_x0) * sin(phi);
    } else if (kind == DIH_MORSE && start < end) {
        double a_val = term_params[3 * start];
        double depth = term_params[3 * start + 1];
        double x0 = term_params[3 * start + 2];
        double e = exp((x0 - phi) * a_val);
        f = 2.0 * depth * a_val * e * (e - 1.0);
    }

    long long base = (long long)(slot_base + 4 * d) * 3LL;
    slot_forces[base]      = f * d1x;
    slot_forces[base + 1]  = f * d1y;
    slot_forces[base + 2]  = f * d1z;
    slot_forces[base + 3]  = f * d2x;
    slot_forces[base + 4]  = f * d2y;
    slot_forces[base + 5]  = f * d2z;
    slot_forces[base + 6]  = f * d3x;
    slot_forces[base + 7]  = f * d3y;
    slot_forces[base + 8]  = f * d3z;
    slot_forces[base + 9]  = f * d4x;
    slot_forces[base + 10] = f * d4y;
    slot_forces[base + 11] = f * d4z;
}

// ---- Exclusion & 1-4 scaling kernels ----

extern "C" __global__ void gpu_eval_lj_exclusions(
    const int* __restrict__ pair_atoms,
    const double* __restrict__ pair_delta_scales,
    const double* __restrict__ positions,
    const int* __restrict__ atom_types,
    const double* __restrict__ pair_params,
    const double* __restrict__ cell,
    double* __restrict__ slot_forces,
    const int n_types,
    const int n_pairs
) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n_pairs) return;

    FastCell fc = load_fast_cell(cell);
    int i = pair_atoms[2 * p];
    int j = pair_atoms[2 * p + 1];
    double dx = positions[3 * i]     - positions[3 * j];
    double dy = positions[3 * i + 1] - positions[3 * j + 1];
    double dz = positions[3 * i + 2] - positions[3 * j + 2];
    apply_pbc(dx, dy, dz, cell, fc);

    const double* pp = &pair_params[(atom_types[i] * n_types + atom_types[j]) * PAIR_PARAMS_SIZE];
    double r2 = dx * dx + dy * dy + dz * dz;
    double cutoff = pp[1];

    long long slot = (long long)p * 3LL;
    if (r2 <= 1e-20 || r2 >= cutoff * cutoff) {
        slot_forces[slot]     = 0.0;
        slot_forces[slot + 1] = 0.0;
        slot_forces[slot + 2] = 0.0;
        return;
    }

    double f_full;
    int pot_type = (int)pp[0];
    if (pot_type == POT_LJ && pp[20] == 0.0) {
        double inv_r = rsqrt(r2);
        double inv_r2 = inv_r * inv_r;
        double s2 = pp[2] * pp[2] * inv_r2;
        double s6 = s2 * s2 * s2;
        f_full = 24.0 * pp[3] * (2.0 * s6 * s6 - s6) * inv_r2;
    } else if (pot_type == POT_LJ_AB && pp[20] == 0.0) {
        if (pp[2] == 0.0 && pp[3] == 0.0) {
            f_full = 0.0;
        } else {
            double inv_r = rsqrt(r2);
            double inv_r2 = inv_r * inv_r;
            double inv_r6 = inv_r2 * inv_r2 * inv_r2;
            f_full = (12.0 * pp[2] * inv_r6 - 6.0 * pp[3]) * inv_r6 * inv_r2;
        }
    } else {
        double r = sqrt(r2);
        f_full = compute_pair_force(r, pp) / r;
    }
    double factor = pair_delta_scales[p] * f_full;
    slot_forces[slot]     = factor * dx;
    slot_forces[slot + 1] = factor * dy;
    slot_forces[slot + 2] = factor * dz;
}

__device__ __forceinline__ double ewald_force_pair(
    double alpha,
    double cutoff,
    double scale,
    double qiqj,
    double r,
    double inv_4pie0,
    double frac_2_sqrt_pi
) {
    if (r > cutoff && scale == 1.0) {
        return 0.0;
    }
    double coulomb = qiqj * inv_4pie0;
    double ar = alpha * r;
    double damping = alpha * frac_2_sqrt_pi * exp(-ar * ar);
    if (scale == 1.0) {
        return (coulomb / (r * r)) * (damping + erfc(ar) / r);
    } else if (scale == 0.0) {
        return (coulomb / (r * r)) * (damping - erf(ar) / r);
    } else {
        return (coulomb / (r * r)) * (damping + (scale - erf(ar)) / r);
    }
}

extern "C" __global__ void gpu_eval_coulomb_exclusions(
    const int* __restrict__ pair_atoms,
    const double* __restrict__ pair_params,
    const double* __restrict__ positions,
    const double* __restrict__ coulomb_params,
    double* __restrict__ slot_forces,
    const int mode,
    const int n_pairs
) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n_pairs) return;

    double alpha          = coulomb_params[0];
    double cutoff         = coulomb_params[1];
    double force_shift    = coulomb_params[3];
    double inv_4pie0      = coulomb_params[4];
    double frac_2_sqrt_pi = coulomb_params[5];
    const double* cell    = &coulomb_params[6];
    FastCell fc = load_fast_cell(cell);

    int i = pair_atoms[2 * p];
    int j = pair_atoms[2 * p + 1];
    double qiqj  = pair_params[2 * p];
    double scale = pair_params[2 * p + 1];

    long long slot = (long long)p * 3LL;
    if (qiqj == 0.0 || scale == 1.0) {
        slot_forces[slot]     = 0.0;
        slot_forces[slot + 1] = 0.0;
        slot_forces[slot + 2] = 0.0;
        return;
    }

    double dx = positions[3 * i]     - positions[3 * j];
    double dy = positions[3 * i + 1] - positions[3 * j + 1];
    double dz = positions[3 * i + 2] - positions[3 * j + 2];
    apply_pbc(dx, dy, dz, cell, fc);

    double r2 = dx * dx + dy * dy + dz * dz;
    double r = sqrt(r2);
    if (r < 1e-12) {
        slot_forces[slot]     = 0.0;
        slot_forces[slot + 1] = 0.0;
        slot_forces[slot + 2] = 0.0;
        return;
    }

    double force_scalar = 0.0;
    if (mode == 1) {
        force_scalar =
            ewald_force_pair(alpha, cutoff, scale, qiqj, r, inv_4pie0, frac_2_sqrt_pi)
            - ewald_force_pair(alpha, cutoff, 1.0, qiqj, r, inv_4pie0, frac_2_sqrt_pi);
    } else {
        if (r <= cutoff) {
            double ar = alpha * r;
            double factor = erfc(ar) / r2 + alpha * frac_2_sqrt_pi * exp(-ar * ar) / r;
            double force_pair = qiqj * (factor - force_shift) * inv_4pie0 / r;
            force_scalar = (scale - 1.0) * force_pair;
        }
    }

    slot_forces[slot]     = force_scalar * dx;
    slot_forces[slot + 1] = force_scalar * dy;
    slot_forces[slot + 2] = force_scalar * dz;
}

// ---- Deterministic per-atom gather and force sum kernels (zero atomics) ----

extern "C" __global__ void gpu_gather_slot_forces(
    const int* __restrict__ atom_offsets,
    const unsigned int* __restrict__ atom_entries,
    const double* __restrict__ slot_forces,
    double* __restrict__ forces,
    const int n_atoms
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    int start = atom_offsets[i];
    int end   = atom_offsets[i + 1];
    if (start == end) return;

    double fx = 0.0, fy = 0.0, fz = 0.0;
    for (int k = start; k < end; ++k) {
        unsigned int entry = atom_entries[k];
        long long slot = (long long)(entry >> 1) * 3LL;
        double sign = (entry & 1u) ? -1.0 : 1.0;
        fx += sign * slot_forces[slot];
        fy += sign * slot_forces[slot + 1];
        fz += sign * slot_forces[slot + 2];
    }
    forces[3 * i]     += fx;
    forces[3 * i + 1] += fy;
    forces[3 * i + 2] += fz;
}

extern "C" __global__ void gpu_add_forces_inplace(
    double* __restrict__ dst,
    const double* __restrict__ src,
    const int n_doubles
) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < n_doubles) {
        dst[idx] += src[idx];
    }
}

// ---- Deterministic block-reduced bonded & exclusion virial kernels ----

__device__ __forceinline__ void bonded_block_reduce_virial9(
    const double v[9],
    double* __restrict__ block_virials
) {
    __shared__ double s_red[256];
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

__device__ __forceinline__ void add_outer3(
    double v[9],
    double fx, double fy, double fz,
    double rx, double ry, double rz
) {
    v[0] += fx * rx; v[1] += fx * ry; v[2] += fx * rz;
    v[3] += fy * rx; v[4] += fy * ry; v[5] += fy * rz;
    v[6] += fz * rx; v[7] += fz * ry; v[8] += fz * rz;
}

extern "C" __global__ void gpu_eval_bonds_virial(
    const int* __restrict__ bond_atoms,
    const int* __restrict__ bond_kinds,
    const double* __restrict__ bond_params,
    const double* __restrict__ positions,
    const double* __restrict__ cell,
    double* __restrict__ slot_forces,
    double* __restrict__ block_virials,
    const int slot_base,
    const int n_bonds
) {
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int b = blockIdx.x * blockDim.x + threadIdx.x;
    if (b < n_bonds) {
        FastCell fc = load_fast_cell(cell);
        int i = bond_atoms[2 * b];
        int j = bond_atoms[2 * b + 1];
        double dx = positions[3 * i]     - positions[3 * j];
        double dy = positions[3 * i + 1] - positions[3 * j + 1];
        double dz = positions[3 * i + 2] - positions[3 * j + 2];
        apply_pbc(dx, dy, dz, cell, fc);

        double r = sqrt(dx * dx + dy * dy + dz * dz);
        long long slot = (long long)(slot_base + b) * 3LL;
        if (r <= 1e-10) {
            slot_forces[slot]     = 0.0;
            slot_forces[slot + 1] = 0.0;
            slot_forces[slot + 2] = 0.0;
        } else {
            int kind = bond_kinds[b];
            double p0 = bond_params[3 * b];
            double p1 = bond_params[3 * b + 1];
            double p2 = bond_params[3 * b + 2];
            double f_mag = 0.0;
            if (kind == BOND_HARMONIC) {
                f_mag = p0 * (p1 - r);
            } else if (kind == BOND_MORSE) {
                double e = exp((p2 - r) * p0);
                f_mag = 2.0 * p1 * p0 * e * (e - 1.0);
            }
            double scale = f_mag / r;
            double fx = scale * dx, fy = scale * dy, fz = scale * dz;
            slot_forces[slot]     = fx;
            slot_forces[slot + 1] = fy;
            slot_forces[slot + 2] = fz;
            add_outer3(v, fx, fy, fz, dx, dy, dz);
        }
    }
    bonded_block_reduce_virial9(v, block_virials);
}

extern "C" __global__ void gpu_eval_angles_virial(
    const int* __restrict__ angle_atoms,
    const int* __restrict__ angle_kinds,
    const double* __restrict__ angle_params,
    const double* __restrict__ positions,
    const double* __restrict__ cell,
    double* __restrict__ slot_forces,
    double* __restrict__ block_virials,
    const int slot_base,
    const int n_angles
) {
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a < n_angles) {
        FastCell fc = load_fast_cell(cell);
        int i = angle_atoms[3 * a];
        int j = angle_atoms[3 * a + 1];
        int k = angle_atoms[3 * a + 2];

        double r12x = positions[3 * i]     - positions[3 * j];
        double r12y = positions[3 * i + 1] - positions[3 * j + 1];
        double r12z = positions[3 * i + 2] - positions[3 * j + 2];
        apply_pbc(r12x, r12y, r12z, cell, fc);

        double r23x = positions[3 * k]     - positions[3 * j];
        double r23y = positions[3 * k + 1] - positions[3 * j + 1];
        double r23z = positions[3 * k + 2] - positions[3 * j + 2];
        apply_pbc(r23x, r23y, r23z, cell, fc);

        double r12_norm = sqrt(r12x * r12x + r12y * r12y + r12z * r12z);
        double r23_norm = sqrt(r23x * r23x + r23y * r23y + r23z * r23z);
        double r12nx = r12x / r12_norm, r12ny = r12y / r12_norm, r12nz = r12z / r12_norm;
        double r23nx = r23x / r23_norm, r23ny = r23y / r23_norm, r23nz = r23z / r23_norm;

        double cos_t = r12nx * r23nx + r12ny * r23ny + r12nz * r23nz;
        if (cos_t > 1.0) cos_t = 1.0;
        if (cos_t < -1.0) cos_t = -1.0;
        double sin_inv = 1.0 / sqrt(1.0 - cos_t * cos_t);

        double d1x = sin_inv * (cos_t * r12nx - r23nx) / r12_norm;
        double d1y = sin_inv * (cos_t * r12ny - r23ny) / r12_norm;
        double d1z = sin_inv * (cos_t * r12nz - r23nz) / r12_norm;

        double d3x = sin_inv * (cos_t * r23nx - r12nx) / r23_norm;
        double d3y = sin_inv * (cos_t * r23ny - r12ny) / r23_norm;
        double d3z = sin_inv * (cos_t * r23nz - r12nz) / r23_norm;

        double d2x = -(d1x + d3x), d2y = -(d1y + d3y), d2z = -(d1z + d3z);

        double theta = acos(cos_t);
        int kind = angle_kinds[a];
        double p0 = angle_params[3 * a];
        double p1 = angle_params[3 * a + 1];
        double p2 = angle_params[3 * a + 2];
        double f = 0.0;
        if (kind == ANGLE_HARMONIC) {
            f = p0 * (p1 - theta);
        } else if (kind == ANGLE_COSINE_HARMONIC) {
            f = p0 * (cos(theta) - p1) * sin(theta);
        } else if (kind == ANGLE_MORSE) {
            double e = exp((p2 - theta) * p0);
            f = 2.0 * p1 * p0 * e * (e - 1.0);
        }

        double f1x = f * d1x, f1y = f * d1y, f1z = f * d1z;
        double f3x = f * d3x, f3y = f * d3y, f3z = f * d3z;
        long long base = (long long)(slot_base + 3 * a) * 3LL;
        slot_forces[base]     = f1x;
        slot_forces[base + 1] = f1y;
        slot_forces[base + 2] = f1z;
        slot_forces[base + 3] = f * d2x;
        slot_forces[base + 4] = f * d2y;
        slot_forces[base + 5] = f * d2z;
        slot_forces[base + 6] = f3x;
        slot_forces[base + 7] = f3y;
        slot_forces[base + 8] = f3z;

        add_outer3(v, f1x, f1y, f1z, r12x, r12y, r12z);
        add_outer3(v, f3x, f3y, f3z, r23x, r23y, r23z);
    }
    bonded_block_reduce_virial9(v, block_virials);
}

extern "C" __global__ void gpu_eval_dihedrals_virial(
    const int* __restrict__ dih_atoms,
    const int* __restrict__ dih_kinds,
    const int* __restrict__ term_offsets,
    const double* __restrict__ term_params,
    const double* __restrict__ positions,
    const double* __restrict__ cell,
    double* __restrict__ slot_forces,
    double* __restrict__ block_virials,
    const int slot_base,
    const int n_dihedrals
) {
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int d = blockIdx.x * blockDim.x + threadIdx.x;
    if (d < n_dihedrals) {
        FastCell fc = load_fast_cell(cell);
        int i = dih_atoms[4 * d];
        int j = dih_atoms[4 * d + 1];
        int k = dih_atoms[4 * d + 2];
        int m = dih_atoms[4 * d + 3];

        double r12x = positions[3 * j]     - positions[3 * i];
        double r12y = positions[3 * j + 1] - positions[3 * i + 1];
        double r12z = positions[3 * j + 2] - positions[3 * i + 2];
        apply_pbc(r12x, r12y, r12z, cell, fc);

        double r23x = positions[3 * k]     - positions[3 * j];
        double r23y = positions[3 * k + 1] - positions[3 * j + 1];
        double r23z = positions[3 * k + 2] - positions[3 * j + 2];
        apply_pbc(r23x, r23y, r23z, cell, fc);

        double r34x = positions[3 * m]     - positions[3 * k];
        double r34y = positions[3 * m + 1] - positions[3 * k + 1];
        double r34z = positions[3 * m + 2] - positions[3 * k + 2];
        apply_pbc(r34x, r34y, r34z, cell, fc);

        double ux = r12y * r23z - r12z * r23y;
        double uy = r12z * r23x - r12x * r23z;
        double uz = r12x * r23y - r12y * r23x;

        double vx = r23y * r34z - r23z * r34y;
        double vy = r23z * r34x - r23x * r34z;
        double vz = r23x * r34y - r23y * r34x;

        double u_norm2 = ux * ux + uy * uy + uz * uz;
        double v_norm2 = vx * vx + vy * vy + vz * vz;
        double r23_norm2 = r23x * r23x + r23y * r23y + r23z * r23z;
        double r23_norm = sqrt(r23_norm2);

        double c1 = -r23_norm / u_norm2;
        double c4 =  r23_norm / v_norm2;
        double d1x = c1 * ux, d1y = c1 * uy, d1z = c1 * uz;
        double d4x = c4 * vx, d4y = c4 * vy, d4z = c4 * vz;

        double r23_r34 = r23x * r34x + r23y * r34y + r23z * r34z;
        double r12_r23 = r12x * r23x + r12y * r23y + r12z * r23z;
        double a21 = -r12_r23 / r23_norm2 - 1.0;
        double a24 =  r23_r34 / r23_norm2;
        double a34 = -r23_r34 / r23_norm2 - 1.0;
        double a31 =  r12_r23 / r23_norm2;

        double d2x = a21 * d1x + a24 * d4x;
        double d2y = a21 * d1y + a24 * d4y;
        double d2z = a21 * d1z + a24 * d4z;
        double d3x = a34 * d4x + a31 * d1x;
        double d3y = a34 * d4y + a31 * d1y;
        double d3z = a34 * d4z + a31 * d1z;

        double v_dot_r12 = vx * r12x + vy * r12y + vz * r12z;
        double u_dot_v = ux * vx + uy * vy + uz * vz;
        double phi = atan2(r23_norm * v_dot_r12, u_dot_v);

        int kind = dih_kinds[d];
        int start = term_offsets[d];
        int end = term_offsets[d + 1];
        double f = 0.0;
        if (kind == DIH_TORSION_SUM) {
            for (int t = start; t < end; ++t) {
                double n_val = term_params[3 * t];
                double k_val = term_params[3 * t + 1];
                double delta = term_params[3 * t + 2];
                f += k_val * n_val * sin(n_val * phi - delta);
            }
        } else if (kind == DIH_HARMONIC && start < end) {
            double k_val = term_params[3 * start + 1];
            double x0 = term_params[3 * start + 2];
            f = k_val * (x0 - phi);
        } else if (kind == DIH_COSINE_HARMONIC && start < end) {
            double k_val = term_params[3 * start + 1];
            double cos_x0 = term_params[3 * start + 2];
            f = k_val * (cos(phi) - cos_x0) * sin(phi);
        } else if (kind == DIH_MORSE && start < end) {
            double a_val = term_params[3 * start];
            double depth = term_params[3 * start + 1];
            double x0 = term_params[3 * start + 2];
            double e = exp((x0 - phi) * a_val);
            f = 2.0 * depth * a_val * e * (e - 1.0);
        }

        double f1x = f * d1x, f1y = f * d1y, f1z = f * d1z;
        double f3x = f * d3x, f3y = f * d3y, f3z = f * d3z;
        double f4x = f * d4x, f4y = f * d4y, f4z = f * d4z;
        long long base = (long long)(slot_base + 4 * d) * 3LL;
        slot_forces[base]      = f1x;
        slot_forces[base + 1]  = f1y;
        slot_forces[base + 2]  = f1z;
        slot_forces[base + 3]  = f * d2x;
        slot_forces[base + 4]  = f * d2y;
        slot_forces[base + 5]  = f * d2z;
        slot_forces[base + 6]  = f3x;
        slot_forces[base + 7]  = f3y;
        slot_forces[base + 8]  = f3z;
        slot_forces[base + 9]  = f4x;
        slot_forces[base + 10] = f4y;
        slot_forces[base + 11] = f4z;

        // Matches gumol-core::compute::dihedral_force_virial:
        // r_i = nearest_image(i, j) = -r12, r_k = nearest_image(k, j) = r23,
        // r_m = r_k + nearest_image(m, k) = r23 + r34.
        add_outer3(v, f1x, f1y, f1z, -r12x, -r12y, -r12z);
        add_outer3(v, f3x, f3y, f3z, r23x, r23y, r23z);
        add_outer3(v, f4x, f4y, f4z, r23x + r34x, r23y + r34y, r23z + r34z);
    }
    bonded_block_reduce_virial9(v, block_virials);
}

extern "C" __global__ void gpu_eval_lj_exclusions_virial(
    const int* __restrict__ pair_atoms,
    const double* __restrict__ pair_delta_scales,
    const double* __restrict__ positions,
    const int* __restrict__ atom_types,
    const double* __restrict__ pair_params,
    const double* __restrict__ cell,
    double* __restrict__ slot_forces,
    double* __restrict__ block_virials,
    const int n_types,
    const int n_pairs
) {
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p < n_pairs) {
        FastCell fc = load_fast_cell(cell);
        int i = pair_atoms[2 * p];
        int j = pair_atoms[2 * p + 1];
        double dx = positions[3 * i]     - positions[3 * j];
        double dy = positions[3 * i + 1] - positions[3 * j + 1];
        double dz = positions[3 * i + 2] - positions[3 * j + 2];
        apply_pbc(dx, dy, dz, cell, fc);

        const double* pp = &pair_params[(atom_types[i] * n_types + atom_types[j]) * PAIR_PARAMS_SIZE];
        double r2 = dx * dx + dy * dy + dz * dz;
        double cutoff = pp[1];

        long long slot = (long long)p * 3LL;
        if (r2 <= 1e-20 || r2 >= cutoff * cutoff) {
            slot_forces[slot]     = 0.0;
            slot_forces[slot + 1] = 0.0;
            slot_forces[slot + 2] = 0.0;
        } else {
            double f_full;
            int pot_type = (int)pp[0];
            if (pot_type == POT_LJ && pp[20] == 0.0) {
                double inv_r = rsqrt(r2);
                double inv_r2 = inv_r * inv_r;
                double s2 = pp[2] * pp[2] * inv_r2;
                double s6 = s2 * s2 * s2;
                f_full = 24.0 * pp[3] * (2.0 * s6 * s6 - s6) * inv_r2;
            } else if (pot_type == POT_LJ_AB && pp[20] == 0.0) {
                if (pp[2] == 0.0 && pp[3] == 0.0) {
                    f_full = 0.0;
                } else {
                    double inv_r = rsqrt(r2);
                    double inv_r2 = inv_r * inv_r;
                    double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                    f_full = (12.0 * pp[2] * inv_r6 - 6.0 * pp[3]) * inv_r6 * inv_r2;
                }
            } else {
                double r = sqrt(r2);
                f_full = compute_pair_force(r, pp) / r;
            }
            double factor = pair_delta_scales[p] * f_full;
            double fx = factor * dx, fy = factor * dy, fz = factor * dz;
            slot_forces[slot]     = fx;
            slot_forces[slot + 1] = fy;
            slot_forces[slot + 2] = fz;
            add_outer3(v, fx, fy, fz, dx, dy, dz);
        }
    }
    bonded_block_reduce_virial9(v, block_virials);
}

extern "C" __global__ void gpu_eval_coulomb_exclusions_virial(
    const int* __restrict__ pair_atoms,
    const double* __restrict__ pair_params,
    const double* __restrict__ positions,
    const double* __restrict__ coulomb_params,
    double* __restrict__ slot_forces,
    double* __restrict__ block_virials,
    const int mode,
    const int n_pairs
) {
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p < n_pairs) {
        double alpha          = coulomb_params[0];
        double cutoff         = coulomb_params[1];
        double force_shift    = coulomb_params[3];
        double inv_4pie0      = coulomb_params[4];
        double frac_2_sqrt_pi = coulomb_params[5];
        const double* cell    = &coulomb_params[6];
        FastCell fc = load_fast_cell(cell);

        int i = pair_atoms[2 * p];
        int j = pair_atoms[2 * p + 1];
        double qiqj  = pair_params[2 * p];
        double scale = pair_params[2 * p + 1];

        long long slot = (long long)p * 3LL;
        if (qiqj == 0.0 || scale == 1.0) {
            slot_forces[slot]     = 0.0;
            slot_forces[slot + 1] = 0.0;
            slot_forces[slot + 2] = 0.0;
        } else {
            double dx = positions[3 * i]     - positions[3 * j];
            double dy = positions[3 * i + 1] - positions[3 * j + 1];
            double dz = positions[3 * i + 2] - positions[3 * j + 2];
            apply_pbc(dx, dy, dz, cell, fc);

            double r2 = dx * dx + dy * dy + dz * dz;
            double r = sqrt(r2);
            if (r < 1e-12) {
                slot_forces[slot]     = 0.0;
                slot_forces[slot + 1] = 0.0;
                slot_forces[slot + 2] = 0.0;
            } else {
                double force_scalar = 0.0;
                if (mode == 1) {
                    force_scalar =
                        ewald_force_pair(alpha, cutoff, scale, qiqj, r, inv_4pie0, frac_2_sqrt_pi)
                        - ewald_force_pair(alpha, cutoff, 1.0, qiqj, r, inv_4pie0, frac_2_sqrt_pi);
                } else if (r <= cutoff) {
                    double ar = alpha * r;
                    double factor = erfc(ar) / r2 + alpha * frac_2_sqrt_pi * exp(-ar * ar) / r;
                    double force_pair = qiqj * (factor - force_shift) * inv_4pie0 / r;
                    force_scalar = (scale - 1.0) * force_pair;
                }
                double fx = force_scalar * dx, fy = force_scalar * dy, fz = force_scalar * dz;
                slot_forces[slot]     = fx;
                slot_forces[slot + 1] = fy;
                slot_forces[slot + 2] = fz;
                add_outer3(v, fx, fy, fz, dx, dy, dz);
            }
        }
    }
    bonded_block_reduce_virial9(v, block_virials);
}
"#;

fn load_bonded_kernels(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func(MODULE_NAME, "gpu_eval_bonds")
        && device.has_func(MODULE_NAME, "gpu_eval_angles")
        && device.has_func(MODULE_NAME, "gpu_eval_dihedrals")
        && device.has_func(MODULE_NAME, "gpu_eval_lj_exclusions")
        && device.has_func(MODULE_NAME, "gpu_eval_coulomb_exclusions")
        && device.has_func(MODULE_NAME, "gpu_eval_bonds_virial")
        && device.has_func(MODULE_NAME, "gpu_eval_angles_virial")
        && device.has_func(MODULE_NAME, "gpu_eval_dihedrals_virial")
        && device.has_func(MODULE_NAME, "gpu_eval_lj_exclusions_virial")
        && device.has_func(MODULE_NAME, "gpu_eval_coulomb_exclusions_virial")
        && device.has_func(MODULE_NAME, "gpu_gather_slot_forces")
        && device.has_func(MODULE_NAME, "gpu_add_forces_inplace")
    {
        return Ok(());
    }
    let ptx = compile_kernel_for_profile(BONDED_KERNEL_SRC, profile)?;
    device
        .load_ptx(
            ptx,
            MODULE_NAME,
            &[
                "gpu_eval_bonds",
                "gpu_eval_angles",
                "gpu_eval_dihedrals",
                "gpu_eval_lj_exclusions",
                "gpu_eval_coulomb_exclusions",
                "gpu_eval_bonds_virial",
                "gpu_eval_angles_virial",
                "gpu_eval_dihedrals_virial",
                "gpu_eval_lj_exclusions_virial",
                "gpu_eval_coulomb_exclusions_virial",
                "gpu_gather_slot_forces",
                "gpu_add_forces_inplace",
            ],
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Build a deterministic per-atom CSR mapping each atom to its ordered list of
/// `(slot_idx << 1) | sign_bit` gather entries.
fn build_gather_csr(
    n_atoms: usize,
    incidences: &[Vec<u32>],
) -> Result<(Vec<i32>, Vec<u32>), GpuError> {
    let mut offsets = Vec::with_capacity(n_atoms + 1);
    let mut total: usize = 0;
    offsets.push(0_i32);
    for list in incidences {
        total = total.checked_add(list.len()).ok_or(GpuError::DeviceNotSupported)?;
        if total > i32::MAX as usize {
            return Err(GpuError::DeviceNotSupported);
        }
        offsets.push(total as i32);
    }
    let mut entries = Vec::with_capacity(total.max(1));
    for list in incidences {
        entries.extend_from_slice(list);
    }
    if entries.is_empty() {
        entries.push(0);
    }
    Ok((offsets, entries))
}

fn ensure_slot_buffer(
    device: &Arc<CudaDevice>,
    slot_buf: &mut Option<CudaSlice<f64>>,
    total_slots: usize,
) -> Result<(), GpuError> {
    let needed = total_slots.checked_mul(3).ok_or(GpuError::DeviceNotSupported)?;
    if needed == 0 {
        return Ok(());
    }
    if slot_buf.as_ref().is_none_or(|b| b.len() < needed) {
        *slot_buf = Some(
            device
                .alloc_zeros::<f64>(needed)
                .map_err(|_| GpuError::MemoryAllocationFailed)?,
        );
    }
    Ok(())
}

fn launch_1d_cfg(count: usize, block_size: u32) -> LaunchConfig {
    let block = block_size.clamp(32, 256);
    let grid = (count as u32).div_ceil(block);
    LaunchConfig {
        grid_dim: (grid, 1, 1),
        block_dim: (block, 1, 1),
        shared_mem_bytes: 0,
    }
}

/// Add `src` element-wise into `dst` on device (`3 * n_atoms` doubles).
pub(crate) fn add_forces_inplace(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    dst: &mut CudaSlice<f64>,
    src: &CudaSlice<f64>,
    n_atoms: usize,
) -> Result<(), GpuError> {
    let n_doubles = n_atoms.checked_mul(3).ok_or(GpuError::DeviceNotSupported)?;
    if n_doubles == 0 {
        return Ok(());
    }
    if n_doubles > i32::MAX as usize {
        return Err(GpuError::DeviceNotSupported);
    }
    load_bonded_kernels(device, profile)?;
    let func = device
        .get_func(MODULE_NAME, "gpu_add_forces_inplace")
        .ok_or(GpuError::KernelLaunchFailed)?;
    let cfg = launch_1d_cfg(n_doubles, profile.block_size);
    unsafe { func.launch(cfg, (dst, src, n_doubles as i32)) }
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

// ============================================================================
// 1. Bonded terms (bonds, angles, proper dihedrals, improper dihedrals)
// ============================================================================

struct CachedBondedDevice {
    n_atoms: usize,
    topology_revision: u64,
    bonded_revision: u64,
    supported: bool,
    n_bonds: usize,
    n_angles: usize,
    n_dihedrals: usize,
    angle_slot_base: usize,
    dih_slot_base: usize,
    total_slots: usize,
    d_bond_atoms: Option<CudaSlice<i32>>,
    d_bond_kinds: Option<CudaSlice<i32>>,
    d_bond_params: Option<CudaSlice<f64>>,
    d_angle_atoms: Option<CudaSlice<i32>>,
    d_angle_kinds: Option<CudaSlice<i32>>,
    d_angle_params: Option<CudaSlice<f64>>,
    d_dih_atoms: Option<CudaSlice<i32>>,
    d_dih_kinds: Option<CudaSlice<i32>>,
    d_term_offsets: Option<CudaSlice<i32>>,
    d_term_params: Option<CudaSlice<f64>>,
    d_atom_offsets: Option<CudaSlice<i32>>,
    d_atom_entries: Option<CudaSlice<u32>>,
}

#[derive(Default)]
pub(crate) struct GpuBondedState {
    cache: Option<CachedBondedDevice>,
    d_slot_forces: Option<CudaSlice<f64>>,
    virial_scratch: BlockVirialScratch,
}

impl GpuBondedState {
    fn sync_cache(&mut self, device: &Arc<CudaDevice>, system: &System) -> Result<(), GpuError> {
        let n_atoms = system.size();
        let topo_rev = system.topology_revision();
        let bonded_rev = system.bonded_revision();
        if self.cache.as_ref().is_some_and(|c| {
            c.n_atoms == n_atoms
                && c.topology_revision == topo_rev
                && c.bonded_revision == bonded_rev
        }) {
            return Ok(());
        }

        if n_atoms > (i32::MAX / 3) as usize {
            self.cache = Some(Self::unsupported_cache(n_atoms, topo_rev, bonded_rev));
            return Ok(());
        }

        let mut bond_atoms: Vec<i32> = Vec::new();
        let mut bond_kinds: Vec<i32> = Vec::new();
        let mut bond_params: Vec<f64> = Vec::new();

        let mut angle_atoms: Vec<i32> = Vec::new();
        let mut angle_kinds: Vec<i32> = Vec::new();
        let mut angle_params: Vec<f64> = Vec::new();

        let mut dih_atoms: Vec<i32> = Vec::new();
        let mut dih_kinds: Vec<i32> = Vec::new();
        let mut term_offsets: Vec<i32> = vec![0];
        let mut term_params: Vec<f64> = Vec::new();

        let mut supported = true;

        'collect: for molecule in system.molecules() {
            // Sort bonds, angles, and dihedrals canonically so per-atom gather
            // CSR summation order is identical across fresh processes (unlike
            // HashSet iteration, which uses per-process randomized SipHash).
            let mut mol_bonds: Vec<_> = molecule.bonds().iter().copied().collect();
            mol_bonds.sort_unstable_by_key(|b| (b.i(), b.j()));
            for bond in mol_bonds {
                let (i, j) = (bond.i(), bond.j());
                let Some(pot) = system.bond_potential(i, j) else {
                    continue;
                };
                match pot.gpu_bonded_desc() {
                    Some(GpuBondedPotential::Null) => {}
                    Some(GpuBondedPotential::Harmonic { k, x0 }) => {
                        bond_atoms.push(i as i32);
                        bond_atoms.push(j as i32);
                        bond_kinds.push(0);
                        bond_params.extend_from_slice(&[k, x0, 0.0]);
                    }
                    Some(GpuBondedPotential::Morse { a, depth, x0 }) => {
                        bond_atoms.push(i as i32);
                        bond_atoms.push(j as i32);
                        bond_kinds.push(1);
                        bond_params.extend_from_slice(&[a, depth, x0]);
                    }
                    _ => {
                        supported = false;
                        break 'collect;
                    }
                }
            }

            let mut mol_angles: Vec<_> = molecule.angles().iter().copied().collect();
            mol_angles.sort_unstable_by_key(|a| (a.i(), a.j(), a.k()));
            for angle in mol_angles {
                let (i, j, k_atom) = (angle.i(), angle.j(), angle.k());
                let Some(pot) = system.angle_potential(i, j, k_atom) else {
                    continue;
                };
                match pot.gpu_bonded_desc() {
                    Some(GpuBondedPotential::Null) => {}
                    Some(GpuBondedPotential::Harmonic { k, x0 }) => {
                        angle_atoms.extend_from_slice(&[i as i32, j as i32, k_atom as i32]);
                        angle_kinds.push(0);
                        angle_params.extend_from_slice(&[k, x0, 0.0]);
                    }
                    Some(GpuBondedPotential::CosineHarmonic { k, cos_x0 }) => {
                        angle_atoms.extend_from_slice(&[i as i32, j as i32, k_atom as i32]);
                        angle_kinds.push(1);
                        angle_params.extend_from_slice(&[k, cos_x0, 0.0]);
                    }
                    Some(GpuBondedPotential::Morse { a, depth, x0 }) => {
                        angle_atoms.extend_from_slice(&[i as i32, j as i32, k_atom as i32]);
                        angle_kinds.push(2);
                        angle_params.extend_from_slice(&[a, depth, x0]);
                    }
                    _ => {
                        supported = false;
                        break 'collect;
                    }
                }
            }

            let mut mol_dihedrals: Vec<_> = molecule.dihedrals().iter().copied().collect();
            mol_dihedrals.sort_unstable_by_key(|d| (d.i(), d.j(), d.k(), d.m()));
            for dih in mol_dihedrals {
                let (i, j, k_atom, m) = (dih.i(), dih.j(), dih.k(), dih.m());
                let Some(pot) = system.dihedral_potential(i, j, k_atom, m) else {
                    continue;
                };
                if !push_dihedral_term(
                    i,
                    j,
                    k_atom,
                    m,
                    pot.gpu_bonded_desc(),
                    &mut dih_atoms,
                    &mut dih_kinds,
                    &mut term_offsets,
                    &mut term_params,
                ) {
                    supported = false;
                    break 'collect;
                }
            }
        }

        if supported {
            for imp in system.interactions().impropers() {
                if !push_dihedral_term(
                    imp.i,
                    imp.j,
                    imp.k,
                    imp.m,
                    imp.potential.gpu_bonded_desc(),
                    &mut dih_atoms,
                    &mut dih_kinds,
                    &mut term_offsets,
                    &mut term_params,
                ) {
                    supported = false;
                    break;
                }
            }
        }

        if !supported {
            self.cache = Some(Self::unsupported_cache(n_atoms, topo_rev, bonded_rev));
            return Ok(());
        }

        let n_bonds = bond_kinds.len();
        let n_angles = angle_kinds.len();
        let n_dihedrals = dih_kinds.len();
        let angle_slot_base = n_bonds;
        let dih_slot_base = angle_slot_base
            .checked_add(n_angles.saturating_mul(3))
            .ok_or(GpuError::DeviceNotSupported)?;
        let total_slots = dih_slot_base
            .checked_add(n_dihedrals.saturating_mul(4))
            .ok_or(GpuError::DeviceNotSupported)?;
        if total_slots > (u32::MAX / 2) as usize
            || n_bonds > i32::MAX as usize
            || n_angles > i32::MAX as usize
            || n_dihedrals > i32::MAX as usize
            || term_params.len() / 3 > i32::MAX as usize
        {
            self.cache = Some(Self::unsupported_cache(n_atoms, topo_rev, bonded_rev));
            return Ok(());
        }

        // Build deterministic per-atom gather CSR in fixed order: bonds -> angles -> dihedrals/impropers.
        let mut incidences: Vec<Vec<u32>> = vec![Vec::new(); n_atoms];
        for b in 0..n_bonds {
            let slot = b as u32;
            let i = bond_atoms[2 * b] as usize;
            let j = bond_atoms[2 * b + 1] as usize;
            incidences[i].push(slot << 1);
            incidences[j].push((slot << 1) | 1);
        }
        for a in 0..n_angles {
            let base = (angle_slot_base + 3 * a) as u32;
            let i = angle_atoms[3 * a] as usize;
            let j = angle_atoms[3 * a + 1] as usize;
            let k = angle_atoms[3 * a + 2] as usize;
            incidences[i].push(base << 1);
            incidences[j].push((base + 1) << 1);
            incidences[k].push((base + 2) << 1);
        }
        for d in 0..n_dihedrals {
            let base = (dih_slot_base + 4 * d) as u32;
            let i = dih_atoms[4 * d] as usize;
            let j = dih_atoms[4 * d + 1] as usize;
            let k = dih_atoms[4 * d + 2] as usize;
            let m = dih_atoms[4 * d + 3] as usize;
            incidences[i].push(base << 1);
            incidences[j].push((base + 1) << 1);
            incidences[k].push((base + 2) << 1);
            incidences[m].push((base + 3) << 1);
        }

        let (d_bond_atoms, d_bond_kinds, d_bond_params) = if n_bonds > 0 {
            (
                Some(
                    device
                        .htod_sync_copy(&bond_atoms)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
                Some(
                    device
                        .htod_sync_copy(&bond_kinds)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
                Some(
                    device
                        .htod_sync_copy(&bond_params)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
            )
        } else {
            (None, None, None)
        };

        let (d_angle_atoms, d_angle_kinds, d_angle_params) = if n_angles > 0 {
            (
                Some(
                    device
                        .htod_sync_copy(&angle_atoms)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
                Some(
                    device
                        .htod_sync_copy(&angle_kinds)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
                Some(
                    device
                        .htod_sync_copy(&angle_params)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
            )
        } else {
            (None, None, None)
        };

        let (d_dih_atoms, d_dih_kinds, d_term_offsets, d_term_params) = if n_dihedrals > 0 {
            if term_params.is_empty() {
                term_params.extend_from_slice(&[0.0; 3]);
            }
            (
                Some(
                    device
                        .htod_sync_copy(&dih_atoms)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
                Some(
                    device
                        .htod_sync_copy(&dih_kinds)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
                Some(
                    device
                        .htod_sync_copy(&term_offsets)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
                Some(
                    device
                        .htod_sync_copy(&term_params)
                        .map_err(|e| GpuError::Driver(e.to_string()))?,
                ),
            )
        } else {
            (None, None, None, None)
        };

        let (d_atom_offsets, d_atom_entries) = if total_slots > 0 && n_atoms > 0 {
            let (offsets, entries) = build_gather_csr(n_atoms, &incidences)?;
            (
                Some(device.htod_sync_copy(&offsets).map_err(|e| GpuError::Driver(e.to_string()))?),
                Some(device.htod_sync_copy(&entries).map_err(|e| GpuError::Driver(e.to_string()))?),
            )
        } else {
            (None, None)
        };

        self.cache = Some(CachedBondedDevice {
            n_atoms,
            topology_revision: topo_rev,
            bonded_revision: bonded_rev,
            supported: true,
            n_bonds,
            n_angles,
            n_dihedrals,
            angle_slot_base,
            dih_slot_base,
            total_slots,
            d_bond_atoms,
            d_bond_kinds,
            d_bond_params,
            d_angle_atoms,
            d_angle_kinds,
            d_angle_params,
            d_dih_atoms,
            d_dih_kinds,
            d_term_offsets,
            d_term_params,
            d_atom_offsets,
            d_atom_entries,
        });
        Ok(())
    }

    fn unsupported_cache(n_atoms: usize, topo_rev: u64, bonded_rev: u64) -> CachedBondedDevice {
        CachedBondedDevice {
            n_atoms,
            topology_revision: topo_rev,
            bonded_revision: bonded_rev,
            supported: false,
            n_bonds: 0,
            n_angles: 0,
            n_dihedrals: 0,
            angle_slot_base: 0,
            dih_slot_base: 0,
            total_slots: 0,
            d_bond_atoms: None,
            d_bond_kinds: None,
            d_bond_params: None,
            d_angle_atoms: None,
            d_angle_kinds: None,
            d_angle_params: None,
            d_dih_atoms: None,
            d_dih_kinds: None,
            d_term_offsets: None,
            d_term_params: None,
            d_atom_offsets: None,
            d_atom_entries: None,
        }
    }

    /// Evaluate all bonds, angles, proper dihedrals, and improper dihedrals on GPU,
    /// accumulating deterministically into `d_forces`. Returns `Ok(true)` if handled
    /// on GPU, or `Ok(false)` if any bonded potential requires CPU evaluation.
    pub(crate) fn add_bonded_forces_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        cell_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        system: &System,
    ) -> Result<bool, GpuError> {
        Ok(self
            .run_bonded_on_device(
                device,
                profile,
                positions_dev,
                cell_dev,
                forces_dev,
                system,
                false,
            )?
            .is_some())
    }

    /// Evaluate all bonds, angles, proper dihedrals, and improper dihedrals on GPU,
    /// accumulating forces into `forces_dev` and returning the exact bonded atomic virial.
    pub(crate) fn add_bonded_forces_and_virial_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        cell_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        system: &System,
    ) -> Result<Option<Matrix3>, GpuError> {
        self.run_bonded_on_device(
            device,
            profile,
            positions_dev,
            cell_dev,
            forces_dev,
            system,
            true,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn run_bonded_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        cell_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        system: &System,
        want_virial: bool,
    ) -> Result<Option<Matrix3>, GpuError> {
        let _timer = gumol_core::profiling::span("gpu_bonded_forces");
        self.sync_cache(device, system)?;
        let (
            supported,
            total_slots,
            n_bonds,
            n_angles,
            n_dihedrals,
            angle_slot_base,
            dih_slot_base,
            n_atoms,
        ) = {
            let c = self.cache.as_ref().expect("bonded cache synced");
            (
                c.supported,
                c.total_slots,
                c.n_bonds,
                c.n_angles,
                c.n_dihedrals,
                c.angle_slot_base,
                c.dih_slot_base,
                c.n_atoms,
            )
        };
        if !supported {
            return Ok(None);
        }
        if total_slots == 0 || n_atoms == 0 {
            return Ok(Some(Matrix3::zero()));
        }

        load_bonded_kernels(device, profile)?;
        ensure_slot_buffer(device, &mut self.d_slot_forces, total_slots)?;
        let c = self.cache.as_ref().unwrap();
        let slot_buf = self.d_slot_forces.as_mut().unwrap();
        let mut virial = Matrix3::zero();

        if n_bonds > 0 {
            let cfg = launch_1d_cfg(n_bonds, profile.block_size);
            if want_virial {
                let block_virials = self.virial_scratch.ensure_device(device, cfg.grid_dim.0)?;
                let func = device
                    .get_func(MODULE_NAME, "gpu_eval_bonds_virial")
                    .ok_or(GpuError::KernelLaunchFailed)?;
                unsafe {
                    func.launch(
                        cfg,
                        (
                            c.d_bond_atoms.as_ref().unwrap(),
                            c.d_bond_kinds.as_ref().unwrap(),
                            c.d_bond_params.as_ref().unwrap(),
                            positions_dev,
                            cell_dev,
                            &mut *slot_buf,
                            block_virials,
                            0_i32,
                            n_bonds as i32,
                        ),
                    )
                }
                .map_err(|e| GpuError::Driver(e.to_string()))?;
                virial += self.virial_scratch.download_sum(device, cfg.grid_dim.0)?;
            } else {
                let func = device
                    .get_func(MODULE_NAME, "gpu_eval_bonds")
                    .ok_or(GpuError::KernelLaunchFailed)?;
                unsafe {
                    func.launch(
                        cfg,
                        (
                            c.d_bond_atoms.as_ref().unwrap(),
                            c.d_bond_kinds.as_ref().unwrap(),
                            c.d_bond_params.as_ref().unwrap(),
                            positions_dev,
                            cell_dev,
                            &mut *slot_buf,
                            0_i32,
                            n_bonds as i32,
                        ),
                    )
                }
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            }
        }

        if n_angles > 0 {
            let cfg = launch_1d_cfg(n_angles, profile.block_size);
            if want_virial {
                let block_virials = self.virial_scratch.ensure_device(device, cfg.grid_dim.0)?;
                let func = device
                    .get_func(MODULE_NAME, "gpu_eval_angles_virial")
                    .ok_or(GpuError::KernelLaunchFailed)?;
                unsafe {
                    func.launch(
                        cfg,
                        (
                            c.d_angle_atoms.as_ref().unwrap(),
                            c.d_angle_kinds.as_ref().unwrap(),
                            c.d_angle_params.as_ref().unwrap(),
                            positions_dev,
                            cell_dev,
                            &mut *slot_buf,
                            block_virials,
                            angle_slot_base as i32,
                            n_angles as i32,
                        ),
                    )
                }
                .map_err(|e| GpuError::Driver(e.to_string()))?;
                virial += self.virial_scratch.download_sum(device, cfg.grid_dim.0)?;
            } else {
                let func = device
                    .get_func(MODULE_NAME, "gpu_eval_angles")
                    .ok_or(GpuError::KernelLaunchFailed)?;
                unsafe {
                    func.launch(
                        cfg,
                        (
                            c.d_angle_atoms.as_ref().unwrap(),
                            c.d_angle_kinds.as_ref().unwrap(),
                            c.d_angle_params.as_ref().unwrap(),
                            positions_dev,
                            cell_dev,
                            &mut *slot_buf,
                            angle_slot_base as i32,
                            n_angles as i32,
                        ),
                    )
                }
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            }
        }

        if n_dihedrals > 0 {
            let cfg = launch_1d_cfg(n_dihedrals, profile.block_size);
            if want_virial {
                let block_virials = self.virial_scratch.ensure_device(device, cfg.grid_dim.0)?;
                let func = device
                    .get_func(MODULE_NAME, "gpu_eval_dihedrals_virial")
                    .ok_or(GpuError::KernelLaunchFailed)?;
                unsafe {
                    func.launch(
                        cfg,
                        (
                            c.d_dih_atoms.as_ref().unwrap(),
                            c.d_dih_kinds.as_ref().unwrap(),
                            c.d_term_offsets.as_ref().unwrap(),
                            c.d_term_params.as_ref().unwrap(),
                            positions_dev,
                            cell_dev,
                            &mut *slot_buf,
                            block_virials,
                            dih_slot_base as i32,
                            n_dihedrals as i32,
                        ),
                    )
                }
                .map_err(|e| GpuError::Driver(e.to_string()))?;
                virial += self.virial_scratch.download_sum(device, cfg.grid_dim.0)?;
            } else {
                let func = device
                    .get_func(MODULE_NAME, "gpu_eval_dihedrals")
                    .ok_or(GpuError::KernelLaunchFailed)?;
                unsafe {
                    func.launch(
                        cfg,
                        (
                            c.d_dih_atoms.as_ref().unwrap(),
                            c.d_dih_kinds.as_ref().unwrap(),
                            c.d_term_offsets.as_ref().unwrap(),
                            c.d_term_params.as_ref().unwrap(),
                            positions_dev,
                            cell_dev,
                            &mut *slot_buf,
                            dih_slot_base as i32,
                            n_dihedrals as i32,
                        ),
                    )
                }
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            }
        }

        let gather = device
            .get_func(MODULE_NAME, "gpu_gather_slot_forces")
            .ok_or(GpuError::KernelLaunchFailed)?;
        let cfg = launch_1d_cfg(n_atoms, profile.block_size);
        unsafe {
            gather.launch(
                cfg,
                (
                    c.d_atom_offsets.as_ref().unwrap(),
                    c.d_atom_entries.as_ref().unwrap(),
                    &*slot_buf,
                    forces_dev,
                    n_atoms as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        Ok(Some(virial))
    }
}

#[allow(clippy::too_many_arguments)]
fn push_dihedral_term(
    i: usize,
    j: usize,
    k_atom: usize,
    m: usize,
    desc: Option<GpuBondedPotential>,
    dih_atoms: &mut Vec<i32>,
    dih_kinds: &mut Vec<i32>,
    term_offsets: &mut Vec<i32>,
    term_params: &mut Vec<f64>,
) -> bool {
    match desc {
        Some(GpuBondedPotential::Null) => true,
        Some(GpuBondedPotential::Torsion { n, k, delta }) => {
            dih_atoms.extend_from_slice(&[i as i32, j as i32, k_atom as i32, m as i32]);
            dih_kinds.push(0);
            term_params.extend_from_slice(&[n as f64, k, delta]);
            term_offsets.push((term_params.len() / 3) as i32);
            true
        }
        Some(GpuBondedPotential::TorsionSum(terms)) => {
            if terms.is_empty() {
                return true;
            }
            dih_atoms.extend_from_slice(&[i as i32, j as i32, k_atom as i32, m as i32]);
            dih_kinds.push(0);
            for (n, k, delta) in terms {
                term_params.extend_from_slice(&[n as f64, k, delta]);
            }
            term_offsets.push((term_params.len() / 3) as i32);
            true
        }
        Some(GpuBondedPotential::Harmonic { k, x0 }) => {
            dih_atoms.extend_from_slice(&[i as i32, j as i32, k_atom as i32, m as i32]);
            dih_kinds.push(1);
            term_params.extend_from_slice(&[0.0, k, x0]);
            term_offsets.push((term_params.len() / 3) as i32);
            true
        }
        Some(GpuBondedPotential::CosineHarmonic { k, cos_x0 }) => {
            dih_atoms.extend_from_slice(&[i as i32, j as i32, k_atom as i32, m as i32]);
            dih_kinds.push(2);
            term_params.extend_from_slice(&[0.0, k, cos_x0]);
            term_offsets.push((term_params.len() / 3) as i32);
            true
        }
        Some(GpuBondedPotential::Morse { a, depth, x0 }) => {
            dih_atoms.extend_from_slice(&[i as i32, j as i32, k_atom as i32, m as i32]);
            dih_kinds.push(3);
            term_params.extend_from_slice(&[a, depth, x0]);
            term_offsets.push((term_params.len() / 3) as i32);
            true
        }
        None => false,
    }
}

// ============================================================================
// 2. Intramolecular LJ pair exclusions & 1-4 scaling on device
// ============================================================================

struct CachedLjExclusions {
    n_atoms: usize,
    pair_revision: u64,
    topology_revision: u64,
    n_pairs: usize,
    d_pair_atoms: Option<CudaSlice<i32>>,
    d_pair_delta_scales: Option<CudaSlice<f64>>,
    d_atom_offsets: Option<CudaSlice<i32>>,
    d_atom_entries: Option<CudaSlice<u32>>,
}

#[derive(Default)]
pub(crate) struct GpuLjExclusionState {
    cache: Option<CachedLjExclusions>,
    d_slot_forces: Option<CudaSlice<f64>>,
    virial_scratch: BlockVirialScratch,
}

impl GpuLjExclusionState {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_lj_exclusion_deltas_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        atom_types_dev: &CudaSlice<i32>,
        pair_params_dev: &CudaSlice<f64>,
        cell_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        n_types: usize,
        system: &System,
        candidates: &[(usize, usize, gumol_core::BondPath)],
    ) -> Result<bool, GpuError> {
        Ok(self
            .run_lj_exclusions_on_device(
                device,
                profile,
                positions_dev,
                atom_types_dev,
                pair_params_dev,
                cell_dev,
                forces_dev,
                n_types,
                system,
                candidates,
                false,
            )?
            .is_some())
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_lj_exclusion_deltas_and_virial_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        atom_types_dev: &CudaSlice<i32>,
        pair_params_dev: &CudaSlice<f64>,
        cell_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        n_types: usize,
        system: &System,
        candidates: &[(usize, usize, gumol_core::BondPath)],
    ) -> Result<Option<Matrix3>, GpuError> {
        self.run_lj_exclusions_on_device(
            device,
            profile,
            positions_dev,
            atom_types_dev,
            pair_params_dev,
            cell_dev,
            forces_dev,
            n_types,
            system,
            candidates,
            true,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn run_lj_exclusions_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        atom_types_dev: &CudaSlice<i32>,
        pair_params_dev: &CudaSlice<f64>,
        cell_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        n_types: usize,
        system: &System,
        candidates: &[(usize, usize, gumol_core::BondPath)],
        want_virial: bool,
    ) -> Result<Option<Matrix3>, GpuError> {
        let _timer = gumol_core::profiling::span("gpu_pair_exclusions");
        let n_atoms = system.size();
        let pair_rev = system.pair_revision();
        let topo_rev = system.topology_revision();
        if n_atoms == 0 {
            return Ok(Some(Matrix3::zero()));
        }
        if n_atoms > (i32::MAX / 3) as usize || n_types > i32::MAX as usize {
            return Ok(None);
        }

        let valid = self.cache.as_ref().is_some_and(|c| {
            c.n_atoms == n_atoms && c.pair_revision == pair_rev && c.topology_revision == topo_rev
        });
        if !valid {
            let mut pair_atoms = Vec::new();
            let mut delta_scales = Vec::new();
            let mut incidences: Vec<Vec<u32>> = vec![Vec::new(); n_atoms];
            for &(i, j, path) in candidates {
                if system.pair_potential(i, j).is_none() {
                    continue;
                }
                let scale = system.pair_scale(i, j, path).unwrap_or(0.0);
                if scale == 1.0 {
                    continue;
                }
                let slot = delta_scales.len();
                if slot >= (u32::MAX / 2) as usize || slot >= i32::MAX as usize {
                    return Ok(None);
                }
                pair_atoms.push(i as i32);
                pair_atoms.push(j as i32);
                delta_scales.push(scale - 1.0);
                let s = slot as u32;
                incidences[i].push(s << 1);
                incidences[j].push((s << 1) | 1);
            }
            let n_pairs = delta_scales.len();
            let (d_pair_atoms, d_pair_delta_scales, d_atom_offsets, d_atom_entries) = if n_pairs > 0
            {
                let (offsets, entries) = build_gather_csr(n_atoms, &incidences)?;
                (
                    Some(
                        device
                            .htod_sync_copy(&pair_atoms)
                            .map_err(|e| GpuError::Driver(e.to_string()))?,
                    ),
                    Some(
                        device
                            .htod_sync_copy(&delta_scales)
                            .map_err(|e| GpuError::Driver(e.to_string()))?,
                    ),
                    Some(
                        device
                            .htod_sync_copy(&offsets)
                            .map_err(|e| GpuError::Driver(e.to_string()))?,
                    ),
                    Some(
                        device
                            .htod_sync_copy(&entries)
                            .map_err(|e| GpuError::Driver(e.to_string()))?,
                    ),
                )
            } else {
                (None, None, None, None)
            };
            self.cache = Some(CachedLjExclusions {
                n_atoms,
                pair_revision: pair_rev,
                topology_revision: topo_rev,
                n_pairs,
                d_pair_atoms,
                d_pair_delta_scales,
                d_atom_offsets,
                d_atom_entries,
            });
        }

        let n_pairs = self.cache.as_ref().unwrap().n_pairs;
        if n_pairs == 0 {
            return Ok(Some(Matrix3::zero()));
        }

        load_bonded_kernels(device, profile)?;
        ensure_slot_buffer(device, &mut self.d_slot_forces, n_pairs)?;
        let c = self.cache.as_ref().unwrap();
        let slot_buf = self.d_slot_forces.as_mut().unwrap();

        let eval_cfg = launch_1d_cfg(n_pairs, profile.block_size);
        let virial = if want_virial {
            let block_virials = self.virial_scratch.ensure_device(device, eval_cfg.grid_dim.0)?;
            let eval = device
                .get_func(MODULE_NAME, "gpu_eval_lj_exclusions_virial")
                .ok_or(GpuError::KernelLaunchFailed)?;
            unsafe {
                eval.launch(
                    eval_cfg,
                    (
                        c.d_pair_atoms.as_ref().unwrap(),
                        c.d_pair_delta_scales.as_ref().unwrap(),
                        positions_dev,
                        atom_types_dev,
                        pair_params_dev,
                        cell_dev,
                        &mut *slot_buf,
                        block_virials,
                        n_types as i32,
                        n_pairs as i32,
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            self.virial_scratch.download_sum(device, eval_cfg.grid_dim.0)?
        } else {
            let eval = device
                .get_func(MODULE_NAME, "gpu_eval_lj_exclusions")
                .ok_or(GpuError::KernelLaunchFailed)?;
            unsafe {
                eval.launch(
                    eval_cfg,
                    (
                        c.d_pair_atoms.as_ref().unwrap(),
                        c.d_pair_delta_scales.as_ref().unwrap(),
                        positions_dev,
                        atom_types_dev,
                        pair_params_dev,
                        cell_dev,
                        &mut *slot_buf,
                        n_types as i32,
                        n_pairs as i32,
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            Matrix3::zero()
        };

        let gather = device
            .get_func(MODULE_NAME, "gpu_gather_slot_forces")
            .ok_or(GpuError::KernelLaunchFailed)?;
        let gather_cfg = launch_1d_cfg(n_atoms, profile.block_size);
        unsafe {
            gather.launch(
                gather_cfg,
                (
                    c.d_atom_offsets.as_ref().unwrap(),
                    c.d_atom_entries.as_ref().unwrap(),
                    &*slot_buf,
                    forces_dev,
                    n_atoms as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        Ok(Some(virial))
    }
}

// ============================================================================
// 3. Intramolecular Coulomb exclusions & 1-4 scaling on device
// ============================================================================

struct CachedCoulombExclusions {
    n_atoms: usize,
    topology_revision: u64,
    coulomb_revision: u64,
    alpha_bits: u64,
    cutoff_bits: u64,
    mode: i32,
    n_pairs: usize,
    d_pair_atoms: Option<CudaSlice<i32>>,
    d_pair_params: Option<CudaSlice<f64>>,
    d_atom_offsets: Option<CudaSlice<i32>>,
    d_atom_entries: Option<CudaSlice<u32>>,
}

#[derive(Default)]
pub(crate) struct GpuCoulombExclusionState {
    cache: Option<CachedCoulombExclusions>,
    d_slot_forces: Option<CudaSlice<f64>>,
    virial_scratch: BlockVirialScratch,
}

impl GpuCoulombExclusionState {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_coulomb_exclusion_deltas_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        coulomb_params_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        n_atoms: usize,
        topology_revision: u64,
        coulomb_revision: u64,
        alpha_bits: u64,
        cutoff_bits: u64,
        mode: i32,
        pairs: &[(usize, usize, f64, f64)],
    ) -> Result<bool, GpuError> {
        Ok(self
            .run_coulomb_exclusions_on_device(
                device,
                profile,
                positions_dev,
                coulomb_params_dev,
                forces_dev,
                n_atoms,
                topology_revision,
                coulomb_revision,
                alpha_bits,
                cutoff_bits,
                mode,
                pairs,
                false,
            )?
            .is_some())
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_coulomb_exclusion_deltas_and_virial_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        coulomb_params_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        n_atoms: usize,
        topology_revision: u64,
        coulomb_revision: u64,
        alpha_bits: u64,
        cutoff_bits: u64,
        mode: i32,
        pairs: &[(usize, usize, f64, f64)],
    ) -> Result<Option<Matrix3>, GpuError> {
        self.run_coulomb_exclusions_on_device(
            device,
            profile,
            positions_dev,
            coulomb_params_dev,
            forces_dev,
            n_atoms,
            topology_revision,
            coulomb_revision,
            alpha_bits,
            cutoff_bits,
            mode,
            pairs,
            true,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn run_coulomb_exclusions_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        coulomb_params_dev: &CudaSlice<f64>,
        forces_dev: &mut CudaSlice<f64>,
        n_atoms: usize,
        topology_revision: u64,
        coulomb_revision: u64,
        alpha_bits: u64,
        cutoff_bits: u64,
        mode: i32,
        pairs: &[(usize, usize, f64, f64)],
        want_virial: bool,
    ) -> Result<Option<Matrix3>, GpuError> {
        let _timer = gumol_core::profiling::span("gpu_coulomb_exclusions");
        if n_atoms == 0 {
            return Ok(Some(Matrix3::zero()));
        }
        if n_atoms > (i32::MAX / 3) as usize
            || pairs.len() > (u32::MAX / 2) as usize
            || pairs.len() > i32::MAX as usize
        {
            return Ok(None);
        }

        let valid = self.cache.as_ref().is_some_and(|c| {
            c.n_atoms == n_atoms
                && c.topology_revision == topology_revision
                && c.coulomb_revision == coulomb_revision
                && c.alpha_bits == alpha_bits
                && c.cutoff_bits == cutoff_bits
                && c.mode == mode
        });
        if !valid {
            let n_pairs = pairs.len();
            let (d_pair_atoms, d_pair_params, d_atom_offsets, d_atom_entries) = if n_pairs > 0 {
                let mut pair_atoms = Vec::with_capacity(2 * n_pairs);
                let mut pair_params = Vec::with_capacity(2 * n_pairs);
                let mut incidences: Vec<Vec<u32>> = vec![Vec::new(); n_atoms];
                for (slot, &(i, j, qiqj, scale)) in pairs.iter().enumerate() {
                    pair_atoms.push(i as i32);
                    pair_atoms.push(j as i32);
                    pair_params.push(qiqj);
                    pair_params.push(scale);
                    let s = slot as u32;
                    incidences[i].push(s << 1);
                    incidences[j].push((s << 1) | 1);
                }
                let (offsets, entries) = build_gather_csr(n_atoms, &incidences)?;
                (
                    Some(
                        device
                            .htod_sync_copy(&pair_atoms)
                            .map_err(|e| GpuError::Driver(e.to_string()))?,
                    ),
                    Some(
                        device
                            .htod_sync_copy(&pair_params)
                            .map_err(|e| GpuError::Driver(e.to_string()))?,
                    ),
                    Some(
                        device
                            .htod_sync_copy(&offsets)
                            .map_err(|e| GpuError::Driver(e.to_string()))?,
                    ),
                    Some(
                        device
                            .htod_sync_copy(&entries)
                            .map_err(|e| GpuError::Driver(e.to_string()))?,
                    ),
                )
            } else {
                (None, None, None, None)
            };
            self.cache = Some(CachedCoulombExclusions {
                n_atoms,
                topology_revision,
                coulomb_revision,
                alpha_bits,
                cutoff_bits,
                mode,
                n_pairs,
                d_pair_atoms,
                d_pair_params,
                d_atom_offsets,
                d_atom_entries,
            });
        }

        let n_pairs = self.cache.as_ref().unwrap().n_pairs;
        if n_pairs == 0 {
            return Ok(Some(Matrix3::zero()));
        }

        load_bonded_kernels(device, profile)?;
        ensure_slot_buffer(device, &mut self.d_slot_forces, n_pairs)?;
        let c = self.cache.as_ref().unwrap();
        let slot_buf = self.d_slot_forces.as_mut().unwrap();

        let eval_cfg = launch_1d_cfg(n_pairs, profile.block_size);
        let virial = if want_virial {
            let block_virials = self.virial_scratch.ensure_device(device, eval_cfg.grid_dim.0)?;
            let eval = device
                .get_func(MODULE_NAME, "gpu_eval_coulomb_exclusions_virial")
                .ok_or(GpuError::KernelLaunchFailed)?;
            unsafe {
                eval.launch(
                    eval_cfg,
                    (
                        c.d_pair_atoms.as_ref().unwrap(),
                        c.d_pair_params.as_ref().unwrap(),
                        positions_dev,
                        coulomb_params_dev,
                        &mut *slot_buf,
                        block_virials,
                        mode,
                        n_pairs as i32,
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            self.virial_scratch.download_sum(device, eval_cfg.grid_dim.0)?
        } else {
            let eval = device
                .get_func(MODULE_NAME, "gpu_eval_coulomb_exclusions")
                .ok_or(GpuError::KernelLaunchFailed)?;
            unsafe {
                eval.launch(
                    eval_cfg,
                    (
                        c.d_pair_atoms.as_ref().unwrap(),
                        c.d_pair_params.as_ref().unwrap(),
                        positions_dev,
                        coulomb_params_dev,
                        &mut *slot_buf,
                        mode,
                        n_pairs as i32,
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            Matrix3::zero()
        };

        let gather = device
            .get_func(MODULE_NAME, "gpu_gather_slot_forces")
            .ok_or(GpuError::KernelLaunchFailed)?;
        let gather_cfg = launch_1d_cfg(n_atoms, profile.block_size);
        unsafe {
            gather.launch(
                gather_cfg,
                (
                    c.d_atom_offsets.as_ref().unwrap(),
                    c.d_atom_entries.as_ref().unwrap(),
                    &*slot_buf,
                    forces_dev,
                    n_atoms as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        Ok(Some(virial))
    }
}
