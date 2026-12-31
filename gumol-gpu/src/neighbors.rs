// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Deterministic fully-on-device CUDA Verlet cell-list CSR builder (O5).
//!
//! Builds spatial cell bins and the per-atom CSR adjacency `(offsets, neighbors)`
//! directly on the device from GPU-resident coordinates, avoiding both host
//! position downloads / host binning and multi-hundred-MB PCIe adjacency transfers.
//!
//! Determinism invariant: each row `neighbors[offsets[i]..offsets[i+1]]` is sorted
//! in strict ascending order of `j` via a warp-cooperative shared-memory Bitonic
//! Sort (`len <= 1024`, with automatic global-memory Shellsort fallback for
//! ultra-dense rows `len > 1024`). Consequently, active pairs (`r < cutoff`) are
//! summed in the exact same order regardless of cell scatter order or rebuild
//! timing, preserving bit-for-bit fresh-process restarts under deterministic PME.

use std::sync::Arc;

use cudarc::driver::{CudaDevice, CudaSlice, DeviceRepr, DeviceSlice, LaunchAsync, LaunchConfig};
use gumol_core::{System, UnitCell};

use crate::kernels::compile_kernel_for_profile;
use crate::memory::{pack_cell_params, CELL_MATRIX_LEN};
use crate::profile::GpuProfile;
use crate::GpuError;

const WARPS_PER_BLOCK: u32 = 4;
const WARP_BLOCK_THREADS: u32 = WARPS_PER_BLOCK * 32;

const NEIGHBOR_KERNEL_SRC: &str = r#"
#define NL_WARPS_PER_BLOCK 4
#define NL_SHARED_SORT_MAX 1024

// Exact orthorhombic and triclinic minimum-image PBC matching UnitCell::vector_image,
// using precomputed reciprocals for orthorhombic boxes to avoid inner-loop divisions.
__device__ __forceinline__ void apply_cell_pbc_fast(
    double& dx,
    double& dy,
    double& dz,
    const double* __restrict__ cell,
    const bool is_triclinic,
    const double cell_a,
    const double cell_b,
    const double cell_c,
    const double inv_a,
    const double inv_b,
    const double inv_c
) {
    if (is_triclinic) {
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
        if (inv_a > 0.0) dx -= round(dx * inv_a) * cell_a;
        if (inv_b > 0.0) dy -= round(dy * inv_b) * cell_b;
        if (inv_c > 0.0) dz -= round(dz * inv_c) * cell_c;
    }
}

__device__ __forceinline__ int unique_axis_cells(int center, int count, int out[3]) {
    if (count <= 1) {
        out[0] = 0;
        return 1;
    }
    if (count == 2) {
        out[0] = 0;
        out[1] = 1;
        return 2;
    }
    out[0] = (center == 0) ? (count - 1) : (center - 1);
    out[1] = center;
    out[2] = (center + 1 == count) ? 0 : (center + 1);
    return 3;
}

__device__ __forceinline__ double wrap_unit(double u) {
    u -= floor(u);
    return (u >= 0.0 && u < 1.0) ? u : 0.0;
}

// Assign each atom to its periodic spatial bin directly from GPU-resident
// positions and accumulate per-bin counts (orthorhombic, triclinic, infinite).
extern "C" __global__ void nl_assign_and_count_cells(
    const double* __restrict__ positions,
    const double* __restrict__ cell_matrix,
    const int* __restrict__ grid_dims,
    int* __restrict__ atom_cell,
    int* __restrict__ cell_counts
) {
    int nx = grid_dims[0];
    int ny = grid_dims[1];
    int nz = grid_dims[2];
    int n_atoms = grid_dims[3];
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    double cell_a = cell_matrix[0];
    double cell_b = cell_matrix[1];
    double cell_c = cell_matrix[2];
    bool is_infinite = !isfinite(cell_a) || !isfinite(cell_b) || !isfinite(cell_c)
        || cell_a <= 0.0 || cell_b <= 0.0 || cell_c <= 0.0;

    int c = 0;
    if (!is_infinite) {
        long long base = (long long)i * 3LL;
        double x = positions[base];
        double y = positions[base + 1];
        double z = positions[base + 2];
        double u0, u1, u2;
        if (cell_matrix[3] > 0.5) {
            u0 = cell_matrix[13] * x + cell_matrix[14] * y + cell_matrix[15] * z;
            u1 = cell_matrix[16] * x + cell_matrix[17] * y + cell_matrix[18] * z;
            u2 = cell_matrix[19] * x + cell_matrix[20] * y + cell_matrix[21] * z;
        } else {
            u0 = x / cell_a;
            u1 = y / cell_b;
            u2 = z / cell_c;
        }
        int ix = (int)(wrap_unit(u0) * (double)nx);
        int iy = (int)(wrap_unit(u1) * (double)ny);
        int iz = (int)(wrap_unit(u2) * (double)nz);
        if (ix < 0) ix = 0;
        if (ix >= nx) ix = nx - 1;
        if (iy < 0) iy = 0;
        if (iy >= ny) iy = ny - 1;
        if (iz < 0) iz = 0;
        if (iz >= nz) iz = nz - 1;
        c = (iz * ny + iy) * nx + ix;
    }

    atom_cell[i] = c;
    atomicAdd(&cell_counts[c], 1);
}

// Single-block (256-thread) chunked exclusive prefix sum over spatial cell counts.
// Populates both `cell_offsets[0..=n_cells]` and `cell_cursor[0..n_cells]`.
extern "C" __global__ void nl_prefix_sum_cells(
    const int* __restrict__ cell_counts,
    int* __restrict__ cell_offsets,
    int* __restrict__ cell_cursor,
    const int n_cells
) {
    __shared__ int s_data[256];
    __shared__ int s_carry;
    int tid = threadIdx.x;
    if (tid == 0) {
        s_carry = 0;
    }
    __syncthreads();

    for (long long base = 0; base < (long long)n_cells; base += 256LL) {
        long long idx = base + (long long)tid;
        int val = (idx < (long long)n_cells) ? cell_counts[idx] : 0;
        s_data[tid] = val;
        __syncthreads();

        for (int offset = 1; offset < 256; offset <<= 1) {
            int add = (tid >= offset) ? s_data[tid - offset] : 0;
            __syncthreads();
            s_data[tid] += add;
            __syncthreads();
        }

        int carry = s_carry;
        int excl = carry + s_data[tid] - val;
        if (idx < (long long)n_cells) {
            cell_offsets[idx] = excl;
            cell_cursor[idx] = excl;
        }
        __syncthreads();
        if (tid == 255) {
            s_carry = carry + s_data[255];
        }
        __syncthreads();
    }

    if (tid == 0) {
        cell_offsets[n_cells] = s_carry;
    }
}

// Fused scatter of atoms into per-cell slots and SoA position packing
// (`sorted_pos[0..n]` = x, `[n..2n)` = y, `[2n..3n)` = z) for coalesced warp loads.
extern "C" __global__ void nl_scatter_cell_atoms_soa(
    const double* __restrict__ positions,
    const int* __restrict__ atom_cell,
    int* __restrict__ cell_cursor,
    int* __restrict__ cell_atoms,
    double* __restrict__ sorted_pos,
    const int n_atoms
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;
    int c = atom_cell[i];
    int slot = atomicAdd(&cell_cursor[c], 1);
    cell_atoms[slot] = i;
    long long pbase = (long long)i * 3LL;
    long long n_ll = (long long)n_atoms;
    long long s_ll = (long long)slot;
    sorted_pos[s_ll]            = positions[pbase];
    sorted_pos[n_ll + s_ll]     = positions[pbase + 1];
    sorted_pos[2LL * n_ll + s_ll] = positions[pbase + 2];
}

// Warp-per-atom (32 lanes/atom) coalesced candidate scan for exact CSR degrees.
extern "C" __global__ void nl_count_neighbors_warp(
    const double* __restrict__ positions,
    const double* __restrict__ sorted_pos,
    const int* __restrict__ atom_cell,
    const int* __restrict__ cell_offsets,
    const int* __restrict__ cell_atoms,
    const double* __restrict__ cell_matrix,
    const int* __restrict__ grid_dims,
    const double r_eff2,
    int* __restrict__ degrees
) {
    int nx = grid_dims[0];
    int ny = grid_dims[1];
    int nz = grid_dims[2];
    int n_atoms = grid_dims[3];

    int warp_in_block = threadIdx.x >> 5;
    int lane = threadIdx.x & 31;
    int i = blockIdx.x * NL_WARPS_PER_BLOCK + warp_in_block;
    if (i >= n_atoms) return;

    long long pbase = (long long)i * 3LL;
    double xi = positions[pbase];
    double yi = positions[pbase + 1];
    double zi = positions[pbase + 2];

    int c_self = atom_cell[i];
    int nxy = nx * ny;
    int ix = c_self % nx;
    int iy = (c_self / nx) % ny;
    int iz = c_self / nxy;

    int xs[3], ys[3], zs[3];
    int nx_u = unique_axis_cells(ix, nx, xs);
    int ny_u = unique_axis_cells(iy, ny, ys);
    int nz_u = unique_axis_cells(iz, nz, zs);

    bool is_triclinic = cell_matrix[3] > 0.5;
    double cell_a = cell_matrix[0];
    double cell_b = cell_matrix[1];
    double cell_c = cell_matrix[2];
    double inv_a = (!is_triclinic && cell_a > 1e-10 && isfinite(cell_a)) ? (1.0 / cell_a) : 0.0;
    double inv_b = (!is_triclinic && cell_b > 1e-10 && isfinite(cell_b)) ? (1.0 / cell_b) : 0.0;
    double inv_c = (!is_triclinic && cell_c > 1e-10 && isfinite(cell_c)) ? (1.0 / cell_c) : 0.0;

    long long n_ll = (long long)n_atoms;
    const double* sx = sorted_pos;
    const double* sy = sorted_pos + n_ll;
    const double* sz = sorted_pos + 2LL * n_ll;

    int count = 0;
    for (int oz = 0; oz < nz_u; ++oz) {
        int z_off = zs[oz] * nxy;
        for (int oy = 0; oy < ny_u; ++oy) {
            int yz_off = z_off + ys[oy] * nx;
            for (int ox = 0; ox < nx_u; ++ox) {
                int c = yz_off + xs[ox];
                int start = cell_offsets[c];
                int end = cell_offsets[c + 1];
                for (int slot_base = start; slot_base < end; slot_base += 32) {
                    int slot = slot_base + lane;
                    if (slot < end) {
                        int j = cell_atoms[slot];
                        if (j != i) {
                            double dx = xi - sx[slot];
                            double dy = yi - sy[slot];
                            double dz = zi - sz[slot];
                            apply_cell_pbc_fast(
                                dx, dy, dz, cell_matrix, is_triclinic,
                                cell_a, cell_b, cell_c, inv_a, inv_b, inv_c
                            );
                            double r2 = dx * dx + dy * dy + dz * dz;
                            if (r2 < r_eff2) {
                                ++count;
                            }
                        }
                    }
                }
            }
        }
    }

    for (int offset = 16; offset > 0; offset >>= 1) {
        count += __shfl_down_sync(0xffffffffu, count, offset);
    }
    if (lane == 0) {
        degrees[i] = count;
    }
}

// Warp-per-atom coalesced CSR neighbor fill + shared-memory Bitonic Sort
// (`len <= 1024`, zero global memory traffic during sorting), with automatic
// global-memory Shellsort fallback for ultra-dense rows (`len > 1024`).
extern "C" __global__ void nl_fill_neighbors_warp(
    const double* __restrict__ positions,
    const double* __restrict__ sorted_pos,
    const int* __restrict__ atom_cell,
    const int* __restrict__ cell_offsets,
    const int* __restrict__ cell_atoms,
    const double* __restrict__ cell_matrix,
    const int* __restrict__ grid_dims,
    const double r_eff2,
    const int* __restrict__ offsets,
    int* __restrict__ neighbors
) {
    __shared__ int s_buf[NL_WARPS_PER_BLOCK][NL_SHARED_SORT_MAX];

    int nx = grid_dims[0];
    int ny = grid_dims[1];
    int nz = grid_dims[2];
    int n_atoms = grid_dims[3];

    int warp_in_block = threadIdx.x >> 5;
    int lane = threadIdx.x & 31;
    int i = blockIdx.x * NL_WARPS_PER_BLOCK + warp_in_block;
    if (i >= n_atoms) return;

    int base = offsets[i];
    int len = offsets[i + 1] - base;
    if (len <= 0) return;

    bool use_shared = (len <= NL_SHARED_SORT_MAX);
    int* s_row = s_buf[warp_in_block];

    long long pbase = (long long)i * 3LL;
    double xi = positions[pbase];
    double yi = positions[pbase + 1];
    double zi = positions[pbase + 2];

    int c_self = atom_cell[i];
    int nxy = nx * ny;
    int ix = c_self % nx;
    int iy = (c_self / nx) % ny;
    int iz = c_self / nxy;

    int xs[3], ys[3], zs[3];
    int nx_u = unique_axis_cells(ix, nx, xs);
    int ny_u = unique_axis_cells(iy, ny, ys);
    int nz_u = unique_axis_cells(iz, nz, zs);

    bool is_triclinic = cell_matrix[3] > 0.5;
    double cell_a = cell_matrix[0];
    double cell_b = cell_matrix[1];
    double cell_c = cell_matrix[2];
    double inv_a = (!is_triclinic && cell_a > 1e-10 && isfinite(cell_a)) ? (1.0 / cell_a) : 0.0;
    double inv_b = (!is_triclinic && cell_b > 1e-10 && isfinite(cell_b)) ? (1.0 / cell_b) : 0.0;
    double inv_c = (!is_triclinic && cell_c > 1e-10 && isfinite(cell_c)) ? (1.0 / cell_c) : 0.0;

    long long n_ll = (long long)n_atoms;
    const double* sx = sorted_pos;
    const double* sy = sorted_pos + n_ll;
    const double* sz = sorted_pos + 2LL * n_ll;

    unsigned int lane_mask = (1u << lane) - 1u;
    int k = 0;
    for (int oz = 0; oz < nz_u; ++oz) {
        int z_off = zs[oz] * nxy;
        for (int oy = 0; oy < ny_u; ++oy) {
            int yz_off = z_off + ys[oy] * nx;
            for (int ox = 0; ox < nx_u; ++ox) {
                int c = yz_off + xs[ox];
                int start = cell_offsets[c];
                int end = cell_offsets[c + 1];
                for (int slot_base = start; slot_base < end; slot_base += 32) {
                    int slot = slot_base + lane;
                    bool hit = false;
                    int j = 0;
                    if (slot < end) {
                        j = cell_atoms[slot];
                        if (j != i) {
                            double dx = xi - sx[slot];
                            double dy = yi - sy[slot];
                            double dz = zi - sz[slot];
                            apply_cell_pbc_fast(
                                dx, dy, dz, cell_matrix, is_triclinic,
                                cell_a, cell_b, cell_c, inv_a, inv_b, inv_c
                            );
                            double r2 = dx * dx + dy * dy + dz * dz;
                            hit = (r2 < r_eff2);
                        }
                    }
                    unsigned int mask = __ballot_sync(0xffffffffu, hit);
                    if (hit) {
                        int dst = k + __popc(mask & lane_mask);
                        if (dst < len) {
                            if (use_shared) {
                                s_row[dst] = j;
                            } else {
                                neighbors[base + dst] = j;
                            }
                        }
                    }
                    k += __popc(mask);
                }
            }
        }
    }

    if (use_shared) {
        if (len > 1) {
            int pow2 = 2;
            while (pow2 < len) {
                pow2 <<= 1;
            }
            for (int p = len + lane; p < pow2; p += 32) {
                s_row[p] = 2147483647;
            }
            __syncwarp();

            for (int size = 2; size <= pow2; size <<= 1) {
                for (int stride = size >> 1; stride > 0; stride >>= 1) {
                    int lo_mask = stride - 1;
                    int hi_mask = ~lo_mask;
                    int half_n = pow2 >> 1;
                    for (int pair_idx = lane; pair_idx < half_n; pair_idx += 32) {
                        int a = ((pair_idx & hi_mask) << 1) | (pair_idx & lo_mask);
                        int b = a | stride;
                        bool ascending = ((a & size) == 0);
                        int va = s_row[a];
                        int vb = s_row[b];
                        if (ascending ? (va > vb) : (va < vb)) {
                            s_row[a] = vb;
                            s_row[b] = va;
                        }
                    }
                    __syncwarp();
                }
            }
        } else {
            __syncwarp();
        }

        for (int p = lane; p < len; p += 32) {
            neighbors[base + p] = s_row[p];
        }
    } else {
        // Fallback for ultra-dense rows exceeding shared-memory sort capacity (>1024).
        __syncwarp();
        if (lane == 0) {
            int h = 1;
            while (h < len / 3) {
                h = 3 * h + 1;
            }
            while (h >= 1) {
                for (int p = h; p < len; ++p) {
                    int val = neighbors[base + p];
                    int q = p;
                    while (q >= h && neighbors[base + q - h] > val) {
                        neighbors[base + q] = neighbors[base + q - h];
                        q -= h;
                    }
                    neighbors[base + q] = val;
                }
                h /= 3;
            }
        }
    }
}

// Device-side Verlet displacement check against reference positions captured at
// the last rebuild. Uses an integer boolean flag (zero FP atomics) so rebuild
// decisions remain bit-deterministic even while positions stay GPU-resident.
extern "C" __global__ void nl_check_displacement(
    const double* __restrict__ positions,
    const double* __restrict__ ref_positions,
    const double half_skin2,
    const int n,
    int* __restrict__ rebuild_flag
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    long long base = (long long)i * 3LL;
    double dx = positions[base]     - ref_positions[base];
    double dy = positions[base + 1] - ref_positions[base + 1];
    double dz = positions[base + 2] - ref_positions[base + 2];
    double d2 = dx * dx + dy * dy + dz * dz;
    if (!(d2 < half_skin2)) {
        atomicOr(rebuild_flag, 1);
    }
}
"#;

const MODULE_NAME: &str = "gumol_neighbors";

fn load_neighbor_kernels(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func(MODULE_NAME, "nl_assign_and_count_cells")
        && device.has_func(MODULE_NAME, "nl_prefix_sum_cells")
        && device.has_func(MODULE_NAME, "nl_scatter_cell_atoms_soa")
        && device.has_func(MODULE_NAME, "nl_count_neighbors_warp")
        && device.has_func(MODULE_NAME, "nl_fill_neighbors_warp")
        && device.has_func(MODULE_NAME, "nl_check_displacement")
    {
        return Ok(());
    }
    let ptx = compile_kernel_for_profile(NEIGHBOR_KERNEL_SRC, profile)?;
    device
        .load_ptx(
            ptx,
            MODULE_NAME,
            &[
                "nl_assign_and_count_cells",
                "nl_prefix_sum_cells",
                "nl_scatter_cell_atoms_soa",
                "nl_count_neighbors_warp",
                "nl_fill_neighbors_warp",
                "nl_check_displacement",
            ],
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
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

/// Device-resident Verlet CSR neighbor list built 100% on CUDA.
#[derive(Default)]
pub(crate) struct GpuVerletList {
    natoms: usize,
    cutoff: f64,
    skin: f64,
    reference_cell: Option<UnitCell>,
    host_degrees: Vec<i32>,
    host_offsets: Vec<i32>,
    d_ref_positions: Option<CudaSlice<f64>>,
    d_rebuild_flag: Option<CudaSlice<i32>>,
    d_cell_matrix: Option<CudaSlice<f64>>,
    d_grid_dims: Option<CudaSlice<i32>>,
    d_atom_cell: Option<CudaSlice<i32>>,
    d_cell_counts: Option<CudaSlice<i32>>,
    d_cell_cursor: Option<CudaSlice<i32>>,
    d_cell_offsets: Option<CudaSlice<i32>>,
    d_cell_atoms: Option<CudaSlice<i32>>,
    d_sorted_pos: Option<CudaSlice<f64>>,
    d_degrees: Option<CudaSlice<i32>>,
    d_offsets: Option<CudaSlice<i32>>,
    d_neighbors: Option<CudaSlice<i32>>,
    rebuilds: u64,
}

impl GpuVerletList {
    /// Total CUDA Verlet cell-list rebuilds completed by this cache.
    pub(crate) fn rebuilds(&self) -> u64 {
        self.rebuilds
    }

    /// Return device `(offsets, neighbors)` covering `(system, required_cutoff)`,
    /// rebuilding on CUDA only when geometry, cutoff, skin, or device-side
    /// displacement against `positions_dev` requires it.
    pub(crate) fn for_system(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        system: &System,
        required_cutoff: f64,
    ) -> Result<(&CudaSlice<i32>, &CudaSlice<i32>), GpuError> {
        let n = system.size();
        if n > (i32::MAX / 3) as usize {
            return Err(GpuError::DeviceNotSupported);
        }
        if !required_cutoff.is_finite() || required_cutoff <= 0.0 {
            return Err(GpuError::Driver("GPU Verlet cutoff must be finite and positive".into()));
        }

        let nl_meta = system.neighbor_list();
        let target_skin = nl_meta.map_or_else(|| (required_cutoff * 0.3).min(2.0), |nl| nl.skin());
        let nl_cutoff = nl_meta.map_or(required_cutoff, |nl| nl.cutoff());
        let sys_max_cutoff = system
            .maximum_cutoff()
            .filter(|c| c.is_finite() && *c > 0.0)
            .unwrap_or(required_cutoff);
        let needed_cutoff = required_cutoff.max(nl_cutoff);
        let target_cutoff = needed_cutoff.max(sys_max_cutoff);

        let half_skin2 = (0.5 * self.skin).powi(2);
        let meta_valid = self.d_offsets.is_some()
            && self.d_neighbors.is_some()
            && self.natoms == n
            && self.cutoff >= needed_cutoff
            && self.skin == target_skin
            && self.reference_cell.as_ref() == Some(&system.cell)
            && (n == 0 || self.d_ref_positions.as_ref().is_some_and(|b| b.len() == 3 * n));

        let needs_rebuild = if !meta_valid {
            true
        } else if n == 0 {
            false
        } else {
            if positions_dev.len() < 3 * n {
                return Err(GpuError::Driver("device positions buffer smaller than system".into()));
            }
            load_neighbor_kernels(device, profile)?;
            ensure_exact_zeros(device, &mut self.d_rebuild_flag, 1)?;
            device
                .memset_zeros(self.d_rebuild_flag.as_mut().unwrap())
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            let block = profile.block_size.clamp(64, 512);
            let cfg = LaunchConfig {
                grid_dim: ((n as u32).div_ceil(block).max(1), 1, 1),
                block_dim: (block, 1, 1),
                shared_mem_bytes: 0,
            };
            let check_fn = device
                .get_func(MODULE_NAME, "nl_check_displacement")
                .ok_or(GpuError::KernelLaunchFailed)?;
            unsafe {
                check_fn.launch(
                    cfg,
                    (
                        positions_dev,
                        self.d_ref_positions.as_ref().unwrap(),
                        half_skin2,
                        n as i32,
                        self.d_rebuild_flag.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
            let mut flag = [0_i32];
            device
                .dtoh_sync_copy_into(self.d_rebuild_flag.as_ref().unwrap(), &mut flag)
                .map_err(|e| GpuError::Driver(e.to_string()))?;
            flag[0] != 0
        };

        if needs_rebuild {
            self.rebuild(device, profile, positions_dev, system, target_cutoff, target_skin)?;
        }

        Ok((
            self.d_offsets.as_ref().expect("GPU Verlet offsets populated"),
            self.d_neighbors.as_ref().expect("GPU Verlet neighbors populated"),
        ))
    }

    fn rebuild(
        &mut self,
        device: &Arc<CudaDevice>,
        profile: &GpuProfile,
        positions_dev: &CudaSlice<f64>,
        system: &System,
        cutoff: f64,
        skin: f64,
    ) -> Result<(), GpuError> {
        let _timer = gumol_core::profiling::span("gpu_neighbor_list_build");
        let n = system.size();

        // Invalidate cache metadata BEFORE any fallible buffer/kernel operation so a
        // mid-rebuild failure can never leave stale or mismatched CSR eligible for reuse.
        self.reference_cell = None;
        self.natoms = 0;

        if n == 0 {
            upload_exact(device, &mut self.d_offsets, &[0_i32])?;
            ensure_exact_zeros(device, &mut self.d_neighbors, 1)?;
            self.reference_cell = Some(system.cell);
            self.natoms = 0;
            self.cutoff = cutoff;
            self.skin = skin;
            self.rebuilds += 1;
            return Ok(());
        }

        if positions_dev.len() < 3 * n {
            return Err(GpuError::Driver("device positions buffer smaller than system".into()));
        }

        // Snapshot reference coordinates purely device-to-device (zero host roundtrip).
        ensure_exact_zeros(device, &mut self.d_ref_positions, 3 * n)?;
        device
            .dtod_copy(&positions_dev.slice(0..3 * n), self.d_ref_positions.as_mut().unwrap())
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        let r_eff = cutoff + skin;
        let r_eff2 = r_eff * r_eff;
        let [nx, ny, nz] = gumol_core::sys::cell_bin_dimensions(&system.cell, r_eff);
        let n_cells = nx
            .checked_mul(ny)
            .and_then(|v| v.checked_mul(nz))
            .ok_or_else(|| GpuError::Driver("neighbor cell grid dimensions overflow".into()))?;
        if n_cells == 0 || n_cells >= i32::MAX as usize {
            return Err(GpuError::Driver(format!(
                "neighbor cell count {n_cells} outside supported i32 range"
            )));
        }

        let cell_params = pack_cell_params(&system.cell);
        debug_assert_eq!(cell_params.len(), CELL_MATRIX_LEN);
        let grid_dims = [nx as i32, ny as i32, nz as i32, n as i32];
        upload_exact(device, &mut self.d_cell_matrix, &cell_params)?;
        upload_exact(device, &mut self.d_grid_dims, &grid_dims)?;

        ensure_exact_zeros(device, &mut self.d_atom_cell, n)?;
        ensure_exact_zeros(device, &mut self.d_cell_counts, n_cells)?;
        ensure_exact_zeros(device, &mut self.d_cell_cursor, n_cells)?;
        ensure_exact_zeros(device, &mut self.d_cell_offsets, n_cells + 1)?;
        ensure_exact_zeros(device, &mut self.d_cell_atoms, n)?;
        ensure_exact_zeros(device, &mut self.d_sorted_pos, 3 * n)?;
        ensure_exact_zeros(device, &mut self.d_degrees, n)?;

        device
            .memset_zeros(self.d_cell_counts.as_mut().unwrap())
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        load_neighbor_kernels(device, profile)?;
        let atom_block = profile.block_size.clamp(64, 512);
        let atom_cfg = LaunchConfig {
            grid_dim: ((n as u32).div_ceil(atom_block).max(1), 1, 1),
            block_dim: (atom_block, 1, 1),
            shared_mem_bytes: 0,
        };
        let prefix_cfg = LaunchConfig {
            grid_dim: (1, 1, 1),
            block_dim: (256, 1, 1),
            shared_mem_bytes: 0,
        };
        let warp_cfg = LaunchConfig {
            grid_dim: ((n as u32).div_ceil(WARPS_PER_BLOCK).max(1), 1, 1),
            block_dim: (WARP_BLOCK_THREADS, 1, 1),
            shared_mem_bytes: 0,
        };

        // 1. On-device spatial bin assignment & counting directly from `positions_dev`.
        let assign_fn = device
            .get_func(MODULE_NAME, "nl_assign_and_count_cells")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            assign_fn.launch(
                atom_cfg,
                (
                    positions_dev,
                    self.d_cell_matrix.as_ref().unwrap(),
                    self.d_grid_dims.as_ref().unwrap(),
                    self.d_atom_cell.as_mut().unwrap(),
                    self.d_cell_counts.as_mut().unwrap(),
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        // 2. On-device exclusive prefix sum over spatial bins (`cell_offsets` & `cell_cursor`).
        let prefix_fn = device
            .get_func(MODULE_NAME, "nl_prefix_sum_cells")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            prefix_fn.launch(
                prefix_cfg,
                (
                    self.d_cell_counts.as_ref().unwrap(),
                    self.d_cell_offsets.as_mut().unwrap(),
                    self.d_cell_cursor.as_mut().unwrap(),
                    n_cells as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        // 3. Fused scatter of atom IDs and SoA coordinates into per-cell contiguous slots.
        let scatter_fn = device
            .get_func(MODULE_NAME, "nl_scatter_cell_atoms_soa")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            scatter_fn.launch(
                atom_cfg,
                (
                    positions_dev,
                    self.d_atom_cell.as_ref().unwrap(),
                    self.d_cell_cursor.as_mut().unwrap(),
                    self.d_cell_atoms.as_mut().unwrap(),
                    self.d_sorted_pos.as_mut().unwrap(),
                    n as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        // 4. Warp-per-atom coalesced neighbor degree count.
        let count_fn = device
            .get_func(MODULE_NAME, "nl_count_neighbors_warp")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            count_fn.launch(
                warp_cfg,
                (
                    positions_dev,
                    self.d_sorted_pos.as_ref().unwrap(),
                    self.d_atom_cell.as_ref().unwrap(),
                    self.d_cell_offsets.as_ref().unwrap(),
                    self.d_cell_atoms.as_ref().unwrap(),
                    self.d_cell_matrix.as_ref().unwrap(),
                    self.d_grid_dims.as_ref().unwrap(),
                    r_eff2,
                    self.d_degrees.as_mut().unwrap(),
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        // Host checked prefix sum over `degrees` (also checks total edge count & buffer capacity).
        self.host_degrees.resize(n, 0);
        device
            .dtoh_sync_copy_into(self.d_degrees.as_ref().unwrap(), &mut self.host_degrees)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        self.host_offsets.clear();
        self.host_offsets.resize(n + 1, 0);
        let mut total_edges: usize = 0;
        for (i, &deg) in self.host_degrees.iter().enumerate() {
            let d = usize::try_from(deg)
                .map_err(|_| GpuError::Driver("negative GPU neighbor degree".into()))?;
            total_edges = total_edges.checked_add(d).ok_or(GpuError::MemoryAllocationFailed)?;
            if total_edges > i32::MAX as usize {
                return Err(GpuError::MemoryAllocationFailed);
            }
            self.host_offsets[i + 1] = total_edges as i32;
        }

        upload_exact(device, &mut self.d_offsets, &self.host_offsets)?;

        let required_cap = total_edges.max(1);
        if self.d_neighbors.as_ref().is_none_or(|b| b.len() < required_cap) {
            let grown_cap = (required_cap.saturating_add(required_cap / 4)).max(1024);
            self.d_neighbors = Some(
                device
                    .alloc_zeros::<i32>(grown_cap)
                    .map_err(|_| GpuError::MemoryAllocationFailed)?,
            );
        }

        // 5. Warp-per-atom coalesced CSR neighbor fill + shared-memory Bitonic Sort.
        if total_edges > 0 {
            let fill_fn = device
                .get_func(MODULE_NAME, "nl_fill_neighbors_warp")
                .ok_or(GpuError::KernelLaunchFailed)?;
            unsafe {
                fill_fn.launch(
                    warp_cfg,
                    (
                        positions_dev,
                        self.d_sorted_pos.as_ref().unwrap(),
                        self.d_atom_cell.as_ref().unwrap(),
                        self.d_cell_offsets.as_ref().unwrap(),
                        self.d_cell_atoms.as_ref().unwrap(),
                        self.d_cell_matrix.as_ref().unwrap(),
                        self.d_grid_dims.as_ref().unwrap(),
                        r_eff2,
                        self.d_offsets.as_ref().unwrap(),
                        self.d_neighbors.as_mut().unwrap(),
                    ),
                )
            }
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        }

        // Publish cache metadata only after final rebuild kernel launch submission
        // succeeds (invalidated at entry so any earlier error cannot reuse stale CSR).
        self.reference_cell = Some(system.cell);
        self.natoms = n;
        self.cutoff = cutoff;
        self.skin = skin;
        self.rebuilds += 1;
        Ok(())
    }
}
