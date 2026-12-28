// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Deterministic FP64 CUDA kernels for holonomic bond constraints:
//! - Three-site rigid water Newton SETTLE (`gpu_settle_waters`)
//! - Disjoint connected-component cluster SHAKE (`gpu_shake_clusters`)
//! - Water and cluster velocity RATTLE (`gpu_rattle_waters`, `gpu_rattle_clusters`)
//! - Distance constraint audit monitor (`gpu_monitor_constraints`)
//!
//! Because every water and every bond cluster in [`ConstraintTopologyDesc`]
//! touches a disjoint set of atoms, each CUDA thread operates independently
//! with zero floating-point atomics and bit-for-bit deterministic output across
//! runs and fresh-process restarts.

use std::sync::Arc;

use cudarc::driver::{CudaDevice, CudaSlice, DeviceRepr, DeviceSlice, LaunchAsync, LaunchConfig};
use gumol_core::sys::ConstraintTopologyDesc;
use gumol_core::{UnitCell, Vector3D};

use crate::kernels::compile_kernel_for_profile;
use crate::memory::{pack_cell_params, CELL_MATRIX_LEN};
use crate::profile::GpuProfile;
use crate::GpuError;

const MODULE_NAME: &str = "gumol_constraints";

const CONSTRAINT_KERNEL_SRC: &str = r#"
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

__device__ __forceinline__ bool solve3(double rows[3][3], double rhs[3], double out[3]) {
    for (int col = 0; col < 3; ++col) {
        int pivot = col;
        double best = fabs(rows[col][col]);
        for (int row = col + 1; row < 3; ++row) {
            double v = fabs(rows[row][col]);
            if (v > best) {
                best = v;
                pivot = row;
            }
        }
        if (!(best >= 1e-14) || !isfinite(best)) {
            return false;
        }
        if (pivot != col) {
            for (int k = 0; k < 3; ++k) {
                double tmp = rows[col][k];
                rows[col][k] = rows[pivot][k];
                rows[pivot][k] = tmp;
            }
            double tr = rhs[col];
            rhs[col] = rhs[pivot];
            rhs[pivot] = tr;
        }
        double scale = rows[col][col];
        for (int k = col; k < 3; ++k) {
            rows[col][k] /= scale;
        }
        rhs[col] /= scale;
        for (int row = 0; row < 3; ++row) {
            if (row == col) continue;
            double factor = rows[row][col];
            for (int k = col; k < 3; ++k) {
                rows[row][k] -= factor * rows[col][k];
            }
            rhs[row] -= factor * rhs[col];
        }
    }
    out[0] = rhs[0];
    out[1] = rhs[1];
    out[2] = rhs[2];
    return isfinite(out[0]) && isfinite(out[1]) && isfinite(out[2]);
}

__device__ __forceinline__ void block_reduce_max(double local_max, double* __restrict__ block_max) {
    extern __shared__ double s_max[];
    int tid = threadIdx.x;
    s_max[tid] = local_max;
    __syncthreads();
    for (int stride = blockDim.x >> 1; stride > 0; stride >>= 1) {
        if (tid < stride && s_max[tid + stride] > s_max[tid]) {
            s_max[tid] = s_max[tid + stride];
        }
        __syncthreads();
    }
    if (tid == 0) {
        block_max[blockIdx.x] = s_max[0];
    }
}

extern "C" __global__ void gpu_settle_waters(
    const int* __restrict__ water_atoms,
    const double* __restrict__ water_params,
    const double* __restrict__ prev_positions,
    double* __restrict__ positions,
    const double* __restrict__ cell,
    const double* __restrict__ prev_cell,
    const int n_waters,
    const double shake_tol,
    const double monitor_tol,
    double* __restrict__ block_max,
    int* __restrict__ status
) {
    int w = blockIdx.x * blockDim.x + threadIdx.x;
    double local_max = 0.0;

    if (w < n_waters) {
        FastCell fc = load_fast_cell(cell);
        FastCell pfc = load_fast_cell(prev_cell);

        int o  = water_atoms[3 * w];
        int ha = water_atoms[3 * w + 1];
        int hb = water_atoms[3 * w + 2];

        double r_oh   = water_params[4 * w];
        double r_hh   = water_params[4 * w + 1];
        double inv_mo = water_params[4 * w + 2];
        double inv_mh = water_params[4 * w + 3];

        double ox = positions[3 * o],     oy = positions[3 * o + 1],     oz = positions[3 * o + 2];
        double dax = positions[3 * ha] - ox, day = positions[3 * ha + 1] - oy, daz = positions[3 * ha + 2] - oz;
        double dbx = positions[3 * hb] - ox, dby = positions[3 * hb + 1] - oy, dbz = positions[3 * hb + 2] - oz;
        apply_pbc(dax, day, daz, cell, fc);
        apply_pbc(dbx, dby, dbz, cell, fc);

        double free_p[3][3];
        free_p[0][0] = ox;        free_p[0][1] = oy;        free_p[0][2] = oz;
        free_p[1][0] = ox + dax;  free_p[1][1] = oy + day;  free_p[1][2] = oz + daz;
        free_p[2][0] = ox + dbx;  free_p[2][1] = oy + dby;  free_p[2][2] = oz + dbz;

        double pox = prev_positions[3 * o], poy = prev_positions[3 * o + 1], poz = prev_positions[3 * o + 2];
        double ba_x = prev_positions[3 * ha] - pox, ba_y = prev_positions[3 * ha + 1] - poy, ba_z = prev_positions[3 * ha + 2] - poz;
        double bb_x = prev_positions[3 * hb] - pox, bb_y = prev_positions[3 * hb + 1] - poy, bb_z = prev_positions[3 * hb + 2] - poz;
        apply_pbc(ba_x, ba_y, ba_z, prev_cell, pfc);
        apply_pbc(bb_x, bb_y, bb_z, prev_cell, pfc);
        double bh_x = ba_x - bb_x, bh_y = ba_y - bb_y, bh_z = ba_z - bb_z;

        double ba2 = ba_x * ba_x + ba_y * ba_y + ba_z * ba_z;
        double bb2 = bb_x * bb_x + bb_y * bb_y + bb_z * bb_z;
        double bh2 = bh_x * bh_x + bh_y * bh_y + bh_z * bh_z;

        if (!(ba2 >= 1e-16 && bb2 >= 1e-16 && bh2 >= 1e-16) || !(r_oh > 0.0 && r_hh > 0.0)) {
            atomicOr(status, 1);
        } else {
            double cols[3][3][3];
            // mode 0: O-Ha
            cols[0][0][0] = -ba_x * inv_mo; cols[0][0][1] = -ba_y * inv_mo; cols[0][0][2] = -ba_z * inv_mo;
            cols[0][1][0] =  ba_x * inv_mh; cols[0][1][1] =  ba_y * inv_mh; cols[0][1][2] =  ba_z * inv_mh;
            cols[0][2][0] = 0.0;            cols[0][2][1] = 0.0;            cols[0][2][2] = 0.0;
            // mode 1: O-Hb
            cols[1][0][0] = -bb_x * inv_mo; cols[1][0][1] = -bb_y * inv_mo; cols[1][0][2] = -bb_z * inv_mo;
            cols[1][1][0] = 0.0;            cols[1][1][1] = 0.0;            cols[1][1][2] = 0.0;
            cols[1][2][0] =  bb_x * inv_mh; cols[1][2][1] =  bb_y * inv_mh; cols[1][2][2] =  bb_z * inv_mh;
            // mode 2: Ha-Hb
            cols[2][0][0] = 0.0;            cols[2][0][1] = 0.0;            cols[2][0][2] = 0.0;
            cols[2][1][0] =  bh_x * inv_mh; cols[2][1][1] =  bh_y * inv_mh; cols[2][1][2] =  bh_z * inv_mh;
            cols[2][2][0] = -bh_x * inv_mh; cols[2][2][1] = -bh_y * inv_mh; cols[2][2][2] = -bh_z * inv_mh;

            const int pairs_l[3] = {0, 0, 1};
            const int pairs_r[3] = {1, 2, 2};
            const double lengths[3] = {r_oh, r_oh, r_hh};
            const double targets[3] = {r_oh * r_oh, r_oh * r_oh, r_hh * r_hh};

            double lam[3] = {0.0, 0.0, 0.0};
            bool converged = false;
            double trial[3][3];
            for (int iter = 0; iter < 16; ++iter) {
                for (int a = 0; a < 3; ++a) {
                    for (int d = 0; d < 3; ++d) {
                        trial[a][d] = free_p[a][d]
                            + cols[0][a][d] * lam[0]
                            + cols[1][a][d] * lam[1]
                            + cols[2][a][d] * lam[2];
                    }
                }
                double residual[3];
                double jac[3][3];
                double worst = 0.0;
                for (int row = 0; row < 3; ++row) {
                    int l = pairs_l[row], r = pairs_r[row];
                    double sx = trial[l][0] - trial[r][0];
                    double sy = trial[l][1] - trial[r][1];
                    double sz = trial[l][2] - trial[r][2];
                    double s2 = sx * sx + sy * sy + sz * sz;
                    double dist = sqrt(s2);
                    double err = fabs(dist - lengths[row]) / lengths[row];
                    if (err > worst) worst = err;
                    residual[row] = s2 - targets[row];
                    for (int mode = 0; mode < 3; ++mode) {
                        double dxm = cols[mode][l][0] - cols[mode][r][0];
                        double dym = cols[mode][l][1] - cols[mode][r][1];
                        double dzm = cols[mode][l][2] - cols[mode][r][2];
                        jac[row][mode] = 2.0 * (sx * dxm + sy * dym + sz * dzm);
                    }
                }
                if (isfinite(worst) && worst < shake_tol) {
                    converged = true;
                    break;
                }
                double step[3];
                if (!solve3(jac, residual, step)) {
                    break;
                }
                lam[0] -= step[0];
                lam[1] -= step[1];
                lam[2] -= step[2];
            }

            if (!converged) {
                atomicOr(status, 1);
            } else {
                positions[3 * o]      += trial[0][0] - free_p[0][0];
                positions[3 * o + 1]  += trial[0][1] - free_p[0][1];
                positions[3 * o + 2]  += trial[0][2] - free_p[0][2];
                positions[3 * ha]     += trial[1][0] - free_p[1][0];
                positions[3 * ha + 1] += trial[1][1] - free_p[1][1];
                positions[3 * ha + 2] += trial[1][2] - free_p[1][2];
                positions[3 * hb]     += trial[2][0] - free_p[2][0];
                positions[3 * hb + 1] += trial[2][1] - free_p[2][1];
                positions[3 * hb + 2] += trial[2][2] - free_p[2][2];

                // Exact post-projection PBC distance audit matching CPU monitor_positions.
                const int chk_i[3] = {o, o, ha};
                const int chk_j[3] = {ha, hb, hb};
                for (int k = 0; k < 3; ++k) {
                    int ai = chk_i[k], aj = chk_j[k];
                    double dx = positions[3 * ai]     - positions[3 * aj];
                    double dy = positions[3 * ai + 1] - positions[3 * aj + 1];
                    double dz = positions[3 * ai + 2] - positions[3 * aj + 2];
                    apply_pbc(dx, dy, dz, cell, fc);
                    double dist = sqrt(dx * dx + dy * dy + dz * dz);
                    double err = fabs(dist - lengths[k]) / lengths[k];
                    if (!isfinite(dist) || !isfinite(err) || err > monitor_tol) {
                        atomicOr(status, 2);
                    } else if (err > local_max) {
                        local_max = err;
                    }
                }
            }
        }
    }

    block_reduce_max(local_max, block_max);
}

extern "C" __global__ void gpu_shake_clusters(
    const int* __restrict__ cluster_offsets,
    const int* __restrict__ bond_atoms,
    const double* __restrict__ bond_params,
    const double* __restrict__ prev_positions,
    double* __restrict__ positions,
    const double* __restrict__ cell,
    const double* __restrict__ prev_cell,
    const int n_clusters,
    const double shake_tol,
    const double monitor_tol,
    double* __restrict__ block_max,
    int* __restrict__ status
) {
    int c = blockIdx.x * blockDim.x + threadIdx.x;
    double local_max = 0.0;

    if (c < n_clusters) {
        FastCell fc = load_fast_cell(cell);
        FastCell pfc = load_fast_cell(prev_cell);
        int start = cluster_offsets[c];
        int end = cluster_offsets[c + 1];
        bool converged = (start == end);

        for (int iter = 0; iter < 100 && !converged; ++iter) {
            bool bad = false;
            for (int b = start; b < end; ++b) {
                int i = bond_atoms[2 * b];
                int j = bond_atoms[2 * b + 1];
                double dist   = bond_params[3 * b];
                double inv_mi = bond_params[3 * b + 1];
                double inv_mj = bond_params[3 * b + 2];

                double dir_x = prev_positions[3 * i]     - prev_positions[3 * j];
                double dir_y = prev_positions[3 * i + 1] - prev_positions[3 * j + 1];
                double dir_z = prev_positions[3 * i + 2] - prev_positions[3 * j + 2];
                apply_pbc(dir_x, dir_y, dir_z, prev_cell, pfc);

                double sep_x = positions[3 * i]     - positions[3 * j];
                double sep_y = positions[3 * i + 1] - positions[3 * j + 1];
                double sep_z = positions[3 * i + 2] - positions[3 * j + 2];
                apply_pbc(sep_x, sep_y, sep_z, cell, fc);

                double sep2 = sep_x * sep_x + sep_y * sep_y + sep_z * sep_z;
                double denom = 2.0 * (inv_mi + inv_mj) * (dir_x * sep_x + dir_y * sep_y + dir_z * sep_z);
                if (!isfinite(denom) || fabs(denom) <= 1e-18) {
                    atomicOr(status, 4);
                    bad = true;
                    break;
                }
                double lam = (dist * dist - sep2) / denom;
                double ci = lam * inv_mi;
                double cj = lam * inv_mj;
                positions[3 * i]     += dir_x * ci;
                positions[3 * i + 1] += dir_y * ci;
                positions[3 * i + 2] += dir_z * ci;
                positions[3 * j]     -= dir_x * cj;
                positions[3 * j + 1] -= dir_y * cj;
                positions[3 * j + 2] -= dir_z * cj;
            }
            if (bad) break;

            double worst = 0.0;
            for (int b = start; b < end; ++b) {
                int i = bond_atoms[2 * b];
                int j = bond_atoms[2 * b + 1];
                double dist = bond_params[3 * b];
                double sep_x = positions[3 * i]     - positions[3 * j];
                double sep_y = positions[3 * i + 1] - positions[3 * j + 1];
                double sep_z = positions[3 * i + 2] - positions[3 * j + 2];
                apply_pbc(sep_x, sep_y, sep_z, cell, fc);
                double len = sqrt(sep_x * sep_x + sep_y * sep_y + sep_z * sep_z);
                double err = fabs(len - dist) / dist;
                if (!isfinite(len) || !isfinite(err)) {
                    atomicOr(status, 4);
                    bad = true;
                    break;
                }
                if (err > worst) worst = err;
            }
            if (bad) break;
            if (worst < shake_tol) {
                converged = true;
                local_max = worst;
                break;
            }
        }

        if (!converged || !isfinite(local_max) || local_max > monitor_tol) {
            atomicOr(status, 8);
        }
    }

    block_reduce_max(local_max, block_max);
}

__device__ __forceinline__ bool rattle_bond(
    const double* __restrict__ positions,
    double* __restrict__ velocities,
    const double* __restrict__ cell,
    const FastCell& fc,
    int i,
    int j,
    double inv_mi,
    double inv_mj
) {
    double dx = positions[3 * i]     - positions[3 * j];
    double dy = positions[3 * i + 1] - positions[3 * j + 1];
    double dz = positions[3 * i + 2] - positions[3 * j + 2];
    apply_pbc(dx, dy, dz, cell, fc);
    double d2 = dx * dx + dy * dy + dz * dz;
    double denom = (inv_mi + inv_mj) * d2;
    if (!isfinite(denom) || denom <= 1e-18) {
        return false;
    }
    double rvx = velocities[3 * i]     - velocities[3 * j];
    double rvy = velocities[3 * i + 1] - velocities[3 * j + 1];
    double rvz = velocities[3 * i + 2] - velocities[3 * j + 2];
    double kappa = -(rvx * dx + rvy * dy + rvz * dz) / denom;
    if (!isfinite(kappa)) {
        return false;
    }
    double ci = kappa * inv_mi;
    double cj = kappa * inv_mj;
    velocities[3 * i]     += dx * ci;
    velocities[3 * i + 1] += dy * ci;
    velocities[3 * i + 2] += dz * ci;
    velocities[3 * j]     -= dx * cj;
    velocities[3 * j + 1] -= dy * cj;
    velocities[3 * j + 2] -= dz * cj;
    return true;
}

__device__ __forceinline__ double radial_vel_bond(
    const double* __restrict__ positions,
    const double* __restrict__ velocities,
    const double* __restrict__ cell,
    const FastCell& fc,
    int i,
    int j
) {
    double dx = positions[3 * i]     - positions[3 * j];
    double dy = positions[3 * i + 1] - positions[3 * j + 1];
    double dz = positions[3 * i + 2] - positions[3 * j + 2];
    apply_pbc(dx, dy, dz, cell, fc);
    double norm = sqrt(dx * dx + dy * dy + dz * dz);
    if (!isfinite(norm) || norm < 1e-14) {
        return 1e300;
    }
    double rvx = velocities[3 * i]     - velocities[3 * j];
    double rvy = velocities[3 * i + 1] - velocities[3 * j + 1];
    double rvz = velocities[3 * i + 2] - velocities[3 * j + 2];
    return fabs(rvx * dx + rvy * dy + rvz * dz) / norm;
}

extern "C" __global__ void gpu_rattle_waters(
    const int* __restrict__ water_atoms,
    const double* __restrict__ water_params,
    const double* __restrict__ positions,
    double* __restrict__ velocities,
    const double* __restrict__ cell,
    const int n_waters,
    const double radial_tol,
    int* __restrict__ status
) {
    int w = blockIdx.x * blockDim.x + threadIdx.x;
    if (w >= n_waters) return;

    FastCell fc = load_fast_cell(cell);
    int o  = water_atoms[3 * w];
    int ha = water_atoms[3 * w + 1];
    int hb = water_atoms[3 * w + 2];
    double inv_mo = water_params[4 * w + 2];
    double inv_mh = water_params[4 * w + 3];

    for (int iter = 0; iter < 100; ++iter) {
        if (!rattle_bond(positions, velocities, cell, fc, o, ha, inv_mo, inv_mh)
            || !rattle_bond(positions, velocities, cell, fc, o, hb, inv_mo, inv_mh)
            || !rattle_bond(positions, velocities, cell, fc, ha, hb, inv_mh, inv_mh))
        {
            atomicOr(status, 1);
            return;
        }
        double w0 = radial_vel_bond(positions, velocities, cell, fc, o, ha);
        double w1 = radial_vel_bond(positions, velocities, cell, fc, o, hb);
        double w2 = radial_vel_bond(positions, velocities, cell, fc, ha, hb);
        double worst = fmax(w0, fmax(w1, w2));
        if (isfinite(worst) && worst < radial_tol) {
            return;
        }
    }
    atomicOr(status, 1);
}

extern "C" __global__ void gpu_rattle_clusters(
    const int* __restrict__ cluster_offsets,
    const int* __restrict__ bond_atoms,
    const double* __restrict__ bond_params,
    const double* __restrict__ positions,
    double* __restrict__ velocities,
    const double* __restrict__ cell,
    const int n_clusters,
    const double radial_tol,
    int* __restrict__ status
) {
    int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c >= n_clusters) return;

    FastCell fc = load_fast_cell(cell);
    int start = cluster_offsets[c];
    int end = cluster_offsets[c + 1];
    if (start == end) return;

    for (int iter = 0; iter < 100; ++iter) {
        for (int b = start; b < end; ++b) {
            int i = bond_atoms[2 * b];
            int j = bond_atoms[2 * b + 1];
            double inv_mi = bond_params[3 * b + 1];
            double inv_mj = bond_params[3 * b + 2];
            if (!rattle_bond(positions, velocities, cell, fc, i, j, inv_mi, inv_mj)) {
                atomicOr(status, 1);
                return;
            }
        }
        double worst = 0.0;
        for (int b = start; b < end; ++b) {
            int i = bond_atoms[2 * b];
            int j = bond_atoms[2 * b + 1];
            double rv = radial_vel_bond(positions, velocities, cell, fc, i, j);
            if (!isfinite(rv)) {
                atomicOr(status, 1);
                return;
            }
            if (rv > worst) worst = rv;
        }
        if (worst < radial_tol) {
            return;
        }
    }
    atomicOr(status, 1);
}

extern "C" __global__ void gpu_monitor_constraints(
    const int* __restrict__ water_atoms,
    const double* __restrict__ water_params,
    const int* __restrict__ bond_atoms,
    const double* __restrict__ bond_params,
    const double* __restrict__ positions,
    const double* __restrict__ cell,
    const int n_waters,
    const int n_bonds,
    const double monitor_tol,
    double* __restrict__ block_max,
    int* __restrict__ status
) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    double local_max = 0.0;

    if (idx < n_waters) {
        FastCell fc = load_fast_cell(cell);
        int o  = water_atoms[3 * idx];
        int ha = water_atoms[3 * idx + 1];
        int hb = water_atoms[3 * idx + 2];
        double r_oh = water_params[4 * idx];
        double r_hh = water_params[4 * idx + 1];
        const int ai[3] = {o, o, ha};
        const int aj[3] = {ha, hb, hb};
        const double tgt[3] = {r_oh, r_oh, r_hh};
        for (int k = 0; k < 3; ++k) {
            double t = tgt[k];
            if (!isfinite(t) || t <= 0.0) {
                atomicOr(status, 1);
                break;
            }
            double dx = positions[3 * ai[k]]     - positions[3 * aj[k]];
            double dy = positions[3 * ai[k] + 1] - positions[3 * aj[k] + 1];
            double dz = positions[3 * ai[k] + 2] - positions[3 * aj[k] + 2];
            apply_pbc(dx, dy, dz, cell, fc);
            double dist = sqrt(dx * dx + dy * dy + dz * dz);
            double err = fabs(dist - t) / t;
            if (!isfinite(dist) || !isfinite(err) || err > monitor_tol) {
                atomicOr(status, 1);
                break;
            }
            if (err > local_max) local_max = err;
        }
    } else if (idx < n_waters + n_bonds) {
        FastCell fc = load_fast_cell(cell);
        int b = idx - n_waters;
        int i = bond_atoms[2 * b];
        int j = bond_atoms[2 * b + 1];
        double t = bond_params[3 * b];
        if (!isfinite(t) || t <= 0.0) {
            atomicOr(status, 1);
        } else {
            double dx = positions[3 * i]     - positions[3 * j];
            double dy = positions[3 * i + 1] - positions[3 * j + 1];
            double dz = positions[3 * i + 2] - positions[3 * j + 2];
            apply_pbc(dx, dy, dz, cell, fc);
            double dist = sqrt(dx * dx + dy * dy + dz * dz);
            double err = fabs(dist - t) / t;
            if (!isfinite(dist) || !isfinite(err) || err > monitor_tol) {
                atomicOr(status, 1);
            } else {
                local_max = err;
            }
        }
    }

    block_reduce_max(local_max, block_max);
}
"#;

fn load_constraint_kernels(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func(MODULE_NAME, "gpu_settle_waters")
        && device.has_func(MODULE_NAME, "gpu_shake_clusters")
        && device.has_func(MODULE_NAME, "gpu_rattle_waters")
        && device.has_func(MODULE_NAME, "gpu_rattle_clusters")
        && device.has_func(MODULE_NAME, "gpu_monitor_constraints")
    {
        return Ok(());
    }
    let ptx = compile_kernel_for_profile(CONSTRAINT_KERNEL_SRC, profile)?;
    device
        .load_ptx(
            ptx,
            MODULE_NAME,
            &[
                "gpu_settle_waters",
                "gpu_shake_clusters",
                "gpu_rattle_waters",
                "gpu_rattle_clusters",
                "gpu_monitor_constraints",
            ],
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Power-of-two block size for shared-memory reduction kernels.
fn reduction_block_size(profile: &GpuProfile) -> u32 {
    let clamped = profile.block_size.clamp(32, 256);
    1_u32 << (31 - clamped.leading_zeros())
}

fn upload_exact<T: DeviceRepr + Clone>(
    device: &Arc<CudaDevice>,
    slot: &mut Option<CudaSlice<T>>,
    values: &[T],
) -> Result<(), GpuError> {
    match slot {
        Some(buf) if buf.len() == values.len() => device
            .htod_sync_copy_into(values, buf)
            .map_err(|e| GpuError::Driver(e.to_string())),
        _ => {
            *slot =
                Some(device.htod_sync_copy(values).map_err(|e| GpuError::Driver(e.to_string()))?);
            Ok(())
        }
    }
}

fn ensure_exact_zeros<T: DeviceRepr + cudarc::driver::ValidAsZeroBits>(
    device: &Arc<CudaDevice>,
    slot: &mut Option<CudaSlice<T>>,
    len: usize,
) -> Result<(), GpuError> {
    if slot.as_ref().is_none_or(|b| b.len() != len) {
        *slot = Some(device.alloc_zeros::<T>(len).map_err(|_| GpuError::MemoryAllocationFailed)?);
    }
    Ok(())
}

fn pack_vectors(src: &[Vector3D], dst: &mut Vec<f64>) {
    dst.resize(3 * src.len(), 0.0);
    for (v, chunk) in src.iter().zip(dst.chunks_exact_mut(3)) {
        chunk[0] = v[0];
        chunk[1] = v[1];
        chunk[2] = v[2];
    }
}

fn unpack_vectors(src: &[f64], dst: &mut [Vector3D]) {
    for (chunk, out) in src.chunks_exact(3).zip(dst.iter_mut()) {
        *out = Vector3D::new(chunk[0], chunk[1], chunk[2]);
    }
}

struct CachedTopology {
    revision: u64,
    natoms: usize,
    n_waters: usize,
    n_bonds: usize,
    n_clusters: usize,
    d_water_atoms: CudaSlice<i32>,
    d_water_params: CudaSlice<f64>,
    d_cluster_offsets: CudaSlice<i32>,
    d_bond_atoms: CudaSlice<i32>,
    d_bond_params: CudaSlice<f64>,
}

/// Persistent CUDA buffers for constraint projection and monitoring.
#[derive(Default)]
pub(crate) struct GpuConstraintState {
    topology: Option<CachedTopology>,
    host_prev_pos: Vec<f64>,
    host_pos: Vec<f64>,
    host_vel: Vec<f64>,
    host_block_max: Vec<f64>,
    d_prev_pos: Option<CudaSlice<f64>>,
    d_pos: Option<CudaSlice<f64>>,
    d_vel: Option<CudaSlice<f64>>,
    d_cell: Option<CudaSlice<f64>>,
    cached_cell: Option<[f64; CELL_MATRIX_LEN]>,
    d_prev_cell: Option<CudaSlice<f64>>,
    d_water_block_max: Option<CudaSlice<f64>>,
    d_cluster_block_max: Option<CudaSlice<f64>>,
    d_monitor_block_max: Option<CudaSlice<f64>>,
    d_status: Option<CudaSlice<i32>>,
}

impl GpuConstraintState {
    fn sync_topology(
        &mut self,
        device: &Arc<CudaDevice>,
        desc: &ConstraintTopologyDesc,
    ) -> Result<(), GpuError> {
        let n_clusters = desc.cluster_offsets.len().saturating_sub(1);
        let matches = self.topology.as_ref().is_some_and(|t| {
            t.revision == desc.topology_revision
                && t.natoms == desc.natoms
                && t.n_waters == desc.waters.len()
                && t.n_bonds == desc.bonds.len()
                && t.n_clusters == n_clusters
        });
        if matches {
            return Ok(());
        }
        if desc.natoms > (i32::MAX / 3) as usize
            || desc.waters.len() > (i32::MAX / 4) as usize
            || desc.bonds.len() > (i32::MAX / 3) as usize
            || n_clusters > i32::MAX as usize
        {
            return Err(GpuError::DeviceNotSupported);
        }

        let mut water_atoms = Vec::with_capacity((3 * desc.waters.len()).max(3));
        let mut water_params = Vec::with_capacity((4 * desc.waters.len()).max(4));
        if desc.waters.is_empty() {
            water_atoms.extend_from_slice(&[0_i32; 3]);
            water_params.extend_from_slice(&[0.0_f64; 4]);
        } else {
            for w in &desc.waters {
                water_atoms.push(w.oxygen as i32);
                water_atoms.push(w.hydrogen_a as i32);
                water_atoms.push(w.hydrogen_b as i32);
                water_params.push(w.oxygen_hydrogen);
                water_params.push(w.hydrogen_hydrogen);
                water_params.push(w.inv_mass_oxygen);
                water_params.push(w.inv_mass_hydrogen);
            }
        }

        let mut cluster_offsets: Vec<i32> = if desc.cluster_offsets.is_empty() {
            vec![0_i32]
        } else {
            desc.cluster_offsets.iter().map(|&o| o as i32).collect()
        };
        if cluster_offsets.len() == 1 {
            cluster_offsets.push(0);
        }

        let mut bond_atoms = Vec::with_capacity((2 * desc.bonds.len()).max(2));
        let mut bond_params = Vec::with_capacity((3 * desc.bonds.len()).max(3));
        if desc.bonds.is_empty() {
            bond_atoms.extend_from_slice(&[0_i32; 2]);
            bond_params.extend_from_slice(&[0.0_f64; 3]);
        } else {
            for b in &desc.bonds {
                bond_atoms.push(b.i as i32);
                bond_atoms.push(b.j as i32);
                bond_params.push(b.distance);
                bond_params.push(b.inv_mass_i);
                bond_params.push(b.inv_mass_j);
            }
        }

        let d_water_atoms = device
            .htod_sync_copy(&water_atoms)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let d_water_params = device
            .htod_sync_copy(&water_params)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let d_cluster_offsets = device
            .htod_sync_copy(&cluster_offsets)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let d_bond_atoms = device
            .htod_sync_copy(&bond_atoms)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let d_bond_params = device
            .htod_sync_copy(&bond_params)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        self.topology = Some(CachedTopology {
            revision: desc.topology_revision,
            natoms: desc.natoms,
            n_waters: desc.waters.len(),
            n_bonds: desc.bonds.len(),
            n_clusters,
            d_water_atoms,
            d_water_params,
            d_cluster_offsets,
            d_bond_atoms,
            d_bond_params,
        });
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn constrain_positions(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        desc: &ConstraintTopologyDesc,
        cell: &UnitCell,
        previous_cell: &UnitCell,
        previous_positions: &[Vector3D],
        positions: &mut [Vector3D],
        shake_tol: f64,
        monitor_tol: f64,
    ) -> Result<Option<f64>, GpuError> {
        let _timer = gumol_core::profiling::span("gpu_constraint_positions");
        let n = positions.len();
        if n == 0 || (desc.waters.is_empty() && desc.bonds.is_empty()) {
            return Ok(Some(0.0));
        }
        if n != desc.natoms || previous_positions.len() != n {
            return Ok(None);
        }

        self.sync_topology(device, desc)?;
        load_constraint_kernels(device, profile)?;

        pack_vectors(previous_positions, &mut self.host_prev_pos);
        pack_vectors(positions, &mut self.host_pos);
        upload_exact(device, &mut self.d_prev_pos, &self.host_prev_pos)?;
        upload_exact(device, &mut self.d_pos, &self.host_pos)?;

        let cell_params = pack_cell_params(cell);
        let prev_cell_params = pack_cell_params(previous_cell);
        debug_assert_eq!(cell_params.len(), CELL_MATRIX_LEN);
        self.sync_cell(device, &cell_params)?;
        upload_exact(device, &mut self.d_prev_cell, &prev_cell_params)?;
        upload_exact(device, &mut self.d_status, &[0_i32])?;

        let block = reduction_block_size(profile);
        let shared_bytes = block * std::mem::size_of::<f64>() as u32;
        let topo = self.topology.as_ref().expect("topology synced");

        let water_grid = if topo.n_waters > 0 {
            let g = (topo.n_waters as u32).div_ceil(block);
            ensure_exact_zeros(device, &mut self.d_water_block_max, g as usize)?;
            let func = device
                .get_func(MODULE_NAME, "gpu_settle_waters")
                .ok_or(GpuError::KernelLaunchFailed)?;
            let cfg = LaunchConfig {
                grid_dim: (g, 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: shared_bytes,
            };
            let topo = self.topology.as_ref().unwrap();
            unsafe {
                func.launch(
                    cfg,
                    (
                        &topo.d_water_atoms,
                        &topo.d_water_params,
                        self.d_prev_pos.as_ref().unwrap(),
                        self.d_pos.as_mut().unwrap(),
                        self.d_cell.as_ref().unwrap(),
                        self.d_prev_cell.as_ref().unwrap(),
                        topo.n_waters as i32,
                        shake_tol,
                        monitor_tol,
                        self.d_water_block_max.as_mut().unwrap(),
                        self.d_status.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            g as usize
        } else {
            0
        };

        let topo = self.topology.as_ref().unwrap();
        let cluster_grid = if topo.n_clusters > 0 {
            let g = (topo.n_clusters as u32).div_ceil(block);
            ensure_exact_zeros(device, &mut self.d_cluster_block_max, g as usize)?;
            let func = device
                .get_func(MODULE_NAME, "gpu_shake_clusters")
                .ok_or(GpuError::KernelLaunchFailed)?;
            let cfg = LaunchConfig {
                grid_dim: (g, 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: shared_bytes,
            };
            let topo = self.topology.as_ref().unwrap();
            unsafe {
                func.launch(
                    cfg,
                    (
                        &topo.d_cluster_offsets,
                        &topo.d_bond_atoms,
                        &topo.d_bond_params,
                        self.d_prev_pos.as_ref().unwrap(),
                        self.d_pos.as_mut().unwrap(),
                        self.d_cell.as_ref().unwrap(),
                        self.d_prev_cell.as_ref().unwrap(),
                        topo.n_clusters as i32,
                        shake_tol,
                        monitor_tol,
                        self.d_cluster_block_max.as_mut().unwrap(),
                        self.d_status.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            g as usize
        } else {
            0
        };

        let mut status = [0_i32];
        device
            .dtoh_sync_copy_into(self.d_status.as_ref().unwrap(), &mut status)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        if status[0] != 0 {
            // Leave host positions untouched so CPU runs exact SHAKE fallback / error path.
            return Ok(None);
        }

        let mut max_err = 0.0_f64;
        if water_grid > 0 {
            self.host_block_max.resize(water_grid, 0.0);
            device
                .dtoh_sync_copy_into(
                    self.d_water_block_max.as_ref().unwrap(),
                    &mut self.host_block_max,
                )
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            for &v in &self.host_block_max {
                if !v.is_finite() || v > monitor_tol {
                    return Ok(None);
                }
                max_err = max_err.max(v);
            }
        }
        if cluster_grid > 0 {
            self.host_block_max.resize(cluster_grid, 0.0);
            device
                .dtoh_sync_copy_into(
                    self.d_cluster_block_max.as_ref().unwrap(),
                    &mut self.host_block_max,
                )
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            for &v in &self.host_block_max {
                if !v.is_finite() || v > monitor_tol {
                    return Ok(None);
                }
                max_err = max_err.max(v);
            }
        }

        device
            .dtoh_sync_copy_into(self.d_pos.as_ref().unwrap(), &mut self.host_pos)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        unpack_vectors(&self.host_pos, positions);
        Ok(Some(max_err))
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn constrain_velocities(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        desc: &ConstraintTopologyDesc,
        cell: &UnitCell,
        positions: &[Vector3D],
        velocities: &mut [Vector3D],
        radial_tol: f64,
    ) -> Result<Option<()>, GpuError> {
        let _timer = gumol_core::profiling::span("gpu_constraint_velocities");
        let n = velocities.len();
        if n == 0 || (desc.waters.is_empty() && desc.bonds.is_empty()) {
            return Ok(Some(()));
        }
        if n != desc.natoms || positions.len() != n {
            return Ok(None);
        }

        self.sync_topology(device, desc)?;
        load_constraint_kernels(device, profile)?;

        pack_vectors(positions, &mut self.host_pos);
        pack_vectors(velocities, &mut self.host_vel);
        upload_exact(device, &mut self.d_pos, &self.host_pos)?;
        upload_exact(device, &mut self.d_vel, &self.host_vel)?;

        let cell_params = pack_cell_params(cell);
        upload_exact(device, &mut self.d_cell, &cell_params)?;
        upload_exact(device, &mut self.d_status, &[0_i32])?;

        let block = profile.block_size.clamp(32, 256);
        let topo = self.topology.as_ref().unwrap();

        if topo.n_waters > 0 {
            let g = (topo.n_waters as u32).div_ceil(block);
            let func = device
                .get_func(MODULE_NAME, "gpu_rattle_waters")
                .ok_or(GpuError::KernelLaunchFailed)?;
            let cfg = LaunchConfig {
                grid_dim: (g, 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: 0,
            };
            unsafe {
                func.launch(
                    cfg,
                    (
                        &topo.d_water_atoms,
                        &topo.d_water_params,
                        self.d_pos.as_ref().unwrap(),
                        self.d_vel.as_mut().unwrap(),
                        self.d_cell.as_ref().unwrap(),
                        topo.n_waters as i32,
                        radial_tol,
                        self.d_status.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        }

        if topo.n_clusters > 0 {
            let g = (topo.n_clusters as u32).div_ceil(block);
            let func = device
                .get_func(MODULE_NAME, "gpu_rattle_clusters")
                .ok_or(GpuError::KernelLaunchFailed)?;
            let cfg = LaunchConfig {
                grid_dim: (g, 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: 0,
            };
            unsafe {
                func.launch(
                    cfg,
                    (
                        &topo.d_cluster_offsets,
                        &topo.d_bond_atoms,
                        &topo.d_bond_params,
                        self.d_pos.as_ref().unwrap(),
                        self.d_vel.as_mut().unwrap(),
                        self.d_cell.as_ref().unwrap(),
                        topo.n_clusters as i32,
                        radial_tol,
                        self.d_status.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        }

        let mut status = [0_i32];
        device
            .dtoh_sync_copy_into(self.d_status.as_ref().unwrap(), &mut status)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        if status[0] != 0 {
            return Ok(None);
        }

        device
            .dtoh_sync_copy_into(self.d_vel.as_ref().unwrap(), &mut self.host_vel)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        unpack_vectors(&self.host_vel, velocities);
        Ok(Some(()))
    }

    pub(crate) fn monitor_constraints(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        desc: &ConstraintTopologyDesc,
        cell: &UnitCell,
        positions: &[Vector3D],
        monitor_tol: f64,
    ) -> Result<Option<f64>, GpuError> {
        let _timer = gumol_core::profiling::span("gpu_constraint_monitor");
        let n = positions.len();
        let total = desc.waters.len().saturating_add(desc.bonds.len());
        if n == 0 || total == 0 {
            return Ok(Some(0.0));
        }
        if n != desc.natoms || total > i32::MAX as usize {
            return Ok(None);
        }

        self.sync_topology(device, desc)?;
        load_constraint_kernels(device, profile)?;

        pack_vectors(positions, &mut self.host_pos);
        upload_exact(device, &mut self.d_pos, &self.host_pos)?;

        let cell_params = pack_cell_params(cell);
        upload_exact(device, &mut self.d_cell, &cell_params)?;
        upload_exact(device, &mut self.d_status, &[0_i32])?;

        let block = reduction_block_size(profile);
        let shared_bytes = block * std::mem::size_of::<f64>() as u32;
        let g = (total as u32).div_ceil(block);
        ensure_exact_zeros(device, &mut self.d_monitor_block_max, g as usize)?;

        let func = device
            .get_func(MODULE_NAME, "gpu_monitor_constraints")
            .ok_or(GpuError::KernelLaunchFailed)?;
        let cfg = LaunchConfig {
            grid_dim: (g, 1, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: shared_bytes,
        };
        let topo = self.topology.as_ref().unwrap();
        unsafe {
            func.launch(
                cfg,
                (
                    &topo.d_water_atoms,
                    &topo.d_water_params,
                    &topo.d_bond_atoms,
                    &topo.d_bond_params,
                    self.d_pos.as_ref().unwrap(),
                    self.d_cell.as_ref().unwrap(),
                    topo.n_waters as i32,
                    topo.n_bonds as i32,
                    monitor_tol,
                    self.d_monitor_block_max.as_mut().unwrap(),
                    self.d_status.as_mut().unwrap(),
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        let mut status = [0_i32];
        device
            .dtoh_sync_copy_into(self.d_status.as_ref().unwrap(), &mut status)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        if status[0] != 0 {
            return Ok(None);
        }

        self.host_block_max.resize(g as usize, 0.0);
        device
            .dtoh_sync_copy_into(
                self.d_monitor_block_max.as_ref().unwrap(),
                &mut self.host_block_max,
            )
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let mut max_err = 0.0_f64;
        for &v in &self.host_block_max {
            if !v.is_finite() || v > monitor_tol {
                return Ok(None);
            }
            max_err = max_err.max(v);
        }
        Ok(Some(max_err))
    }

    fn sync_cell(
        &mut self,
        device: &Arc<CudaDevice>,
        cell_params: &[f64; CELL_MATRIX_LEN],
    ) -> Result<(), GpuError> {
        let same = self.cached_cell.as_ref().is_some_and(|prev| {
            prev.iter().zip(cell_params.iter()).all(|(a, b)| a.to_bits() == b.to_bits())
        });
        if !same || self.d_cell.is_none() {
            upload_exact(device, &mut self.d_cell, cell_params)?;
            self.cached_cell = Some(*cell_params);
        }
        Ok(())
    }

    /// In-place fixed-cell GPU SETTLE + SHAKE position projection directly on
    /// device buffers (`d_prev_pos`, `d_pos`), avoiding all host position copies.
    ///
    /// Returns `Ok(Some(max_rel_err))` when all constraints converge within
    /// `monitor_tol`, or `Ok(None)` when the caller should roll back and fall
    /// back to the CPU solver.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn constrain_positions_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        desc: &ConstraintTopologyDesc,
        cell: &UnitCell,
        d_prev_pos: &CudaSlice<f64>,
        d_pos: &mut CudaSlice<f64>,
        shake_tol: f64,
        monitor_tol: f64,
    ) -> Result<Option<f64>, GpuError> {
        let _timer = gumol_core::profiling::span("gpu_constraint_positions");
        if desc.natoms == 0 || (desc.waters.is_empty() && desc.bonds.is_empty()) {
            return Ok(Some(0.0));
        }
        if d_pos.len() != 3 * desc.natoms || d_prev_pos.len() != 3 * desc.natoms {
            return Ok(None);
        }

        self.sync_topology(device, desc)?;
        load_constraint_kernels(device, profile)?;

        let cell_params = pack_cell_params(cell);
        self.sync_cell(device, &cell_params)?;
        if self.d_status.as_ref().is_none_or(|b| b.len() != 1) {
            self.d_status =
                Some(device.alloc_zeros::<i32>(1).map_err(|e| GpuError::Driver(e.to_string()))?);
        } else {
            device
                .memset_zeros(self.d_status.as_mut().unwrap())
                .map_err(|e| GpuError::Driver(e.to_string()))?;
        }

        let block = reduction_block_size(profile);
        let shared_bytes = block * std::mem::size_of::<f64>() as u32;
        let topo = self.topology.as_ref().expect("topology synced");

        let water_grid = if topo.n_waters > 0 {
            let g = (topo.n_waters as u32).div_ceil(block);
            ensure_exact_zeros(device, &mut self.d_water_block_max, g as usize)?;
            let func = device
                .get_func(MODULE_NAME, "gpu_settle_waters")
                .ok_or(GpuError::KernelLaunchFailed)?;
            let cfg = LaunchConfig {
                grid_dim: (g, 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: shared_bytes,
            };
            let topo = self.topology.as_ref().unwrap();
            unsafe {
                func.launch(
                    cfg,
                    (
                        &topo.d_water_atoms,
                        &topo.d_water_params,
                        d_prev_pos,
                        &mut *d_pos,
                        self.d_cell.as_ref().unwrap(),
                        self.d_cell.as_ref().unwrap(),
                        topo.n_waters as i32,
                        shake_tol,
                        monitor_tol,
                        self.d_water_block_max.as_mut().unwrap(),
                        self.d_status.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            g as usize
        } else {
            0
        };

        let topo = self.topology.as_ref().unwrap();
        let cluster_grid = if topo.n_clusters > 0 {
            let g = (topo.n_clusters as u32).div_ceil(block);
            ensure_exact_zeros(device, &mut self.d_cluster_block_max, g as usize)?;
            let func = device
                .get_func(MODULE_NAME, "gpu_shake_clusters")
                .ok_or(GpuError::KernelLaunchFailed)?;
            let cfg = LaunchConfig {
                grid_dim: (g, 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: shared_bytes,
            };
            let topo = self.topology.as_ref().unwrap();
            unsafe {
                func.launch(
                    cfg,
                    (
                        &topo.d_cluster_offsets,
                        &topo.d_bond_atoms,
                        &topo.d_bond_params,
                        d_prev_pos,
                        &mut *d_pos,
                        self.d_cell.as_ref().unwrap(),
                        self.d_cell.as_ref().unwrap(),
                        topo.n_clusters as i32,
                        shake_tol,
                        monitor_tol,
                        self.d_cluster_block_max.as_mut().unwrap(),
                        self.d_status.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            g as usize
        } else {
            0
        };

        let mut status = [0_i32];
        device
            .dtoh_sync_copy_into(self.d_status.as_ref().unwrap(), &mut status)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        if status[0] != 0 {
            return Ok(None);
        }

        let mut max_err = 0.0_f64;
        if water_grid > 0 {
            self.host_block_max.resize(water_grid, 0.0);
            device
                .dtoh_sync_copy_into(
                    self.d_water_block_max.as_ref().unwrap(),
                    &mut self.host_block_max,
                )
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            for &v in &self.host_block_max {
                if !v.is_finite() || v > monitor_tol {
                    return Ok(None);
                }
                max_err = max_err.max(v);
            }
        }
        if cluster_grid > 0 {
            self.host_block_max.resize(cluster_grid, 0.0);
            device
                .dtoh_sync_copy_into(
                    self.d_cluster_block_max.as_ref().unwrap(),
                    &mut self.host_block_max,
                )
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            for &v in &self.host_block_max {
                if !v.is_finite() || v > monitor_tol {
                    return Ok(None);
                }
                max_err = max_err.max(v);
            }
        }
        Ok(Some(max_err))
    }

    /// In-place GPU RATTLE velocity projection directly on device buffers
    /// (`d_pos`, `d_vel`), avoiding all host position/velocity copies.
    ///
    /// Launches asynchronously without stalling; call [`Self::check_status`]
    /// after any subsequent device work (such as kinetic-energy reduction) to
    /// inspect convergence in a single synchronization.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn launch_constrain_velocities_on_device(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        desc: &ConstraintTopologyDesc,
        cell: &UnitCell,
        d_pos: &CudaSlice<f64>,
        d_vel: &mut CudaSlice<f64>,
        radial_tol: f64,
    ) -> Result<bool, GpuError> {
        let _timer = gumol_core::profiling::span("gpu_constraint_velocities");
        if desc.natoms == 0 || (desc.waters.is_empty() && desc.bonds.is_empty()) {
            return Ok(true);
        }
        if d_pos.len() != 3 * desc.natoms || d_vel.len() != 3 * desc.natoms {
            return Ok(false);
        }

        self.sync_topology(device, desc)?;
        load_constraint_kernels(device, profile)?;

        let cell_params = pack_cell_params(cell);
        self.sync_cell(device, &cell_params)?;
        if self.d_status.as_ref().is_none_or(|b| b.len() != 1) {
            self.d_status =
                Some(device.alloc_zeros::<i32>(1).map_err(|e| GpuError::Driver(e.to_string()))?);
        } else {
            device
                .memset_zeros(self.d_status.as_mut().unwrap())
                .map_err(|e| GpuError::Driver(e.to_string()))?;
        }

        let block = profile.block_size.clamp(32, 256);
        let topo = self.topology.as_ref().unwrap();

        if topo.n_waters > 0 {
            let g = (topo.n_waters as u32).div_ceil(block);
            let func = device
                .get_func(MODULE_NAME, "gpu_rattle_waters")
                .ok_or(GpuError::KernelLaunchFailed)?;
            let cfg = LaunchConfig {
                grid_dim: (g, 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: 0,
            };
            unsafe {
                func.launch(
                    cfg,
                    (
                        &topo.d_water_atoms,
                        &topo.d_water_params,
                        d_pos,
                        &mut *d_vel,
                        self.d_cell.as_ref().unwrap(),
                        topo.n_waters as i32,
                        radial_tol,
                        self.d_status.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        }

        if topo.n_clusters > 0 {
            let g = (topo.n_clusters as u32).div_ceil(block);
            let func = device
                .get_func(MODULE_NAME, "gpu_rattle_clusters")
                .ok_or(GpuError::KernelLaunchFailed)?;
            let cfg = LaunchConfig {
                grid_dim: (g, 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: 0,
            };
            unsafe {
                func.launch(
                    cfg,
                    (
                        &topo.d_cluster_offsets,
                        &topo.d_bond_atoms,
                        &topo.d_bond_params,
                        d_pos,
                        &mut *d_vel,
                        self.d_cell.as_ref().unwrap(),
                        topo.n_clusters as i32,
                        radial_tol,
                        self.d_status.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        }
        Ok(true)
    }

    pub(crate) fn read_status_ok(&self, device: &Arc<CudaDevice>) -> Result<bool, GpuError> {
        let Some(d_status) = self.d_status.as_ref() else {
            return Ok(true);
        };
        let mut status = [0_i32];
        device
            .dtoh_sync_copy_into(d_status, &mut status)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        Ok(status[0] == 0)
    }
}
