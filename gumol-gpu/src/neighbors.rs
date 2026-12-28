// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Deterministic CUDA Verlet cell-list CSR builder.
//!
//! Builds the per-atom CSR adjacency `(offsets, neighbors)` directly on the
//! device from GPU-resident coordinates, avoiding both host pair construction
//! and multi-hundred-MB PCIe adjacency transfers.
//!
//! Determinism invariant: atoms inside every spatial bin are packed in
//! ascending atom-ID order and each row `neighbors[offsets[i]..offsets[i+1]]`
//! is sorted in strict ascending order of `j` on the GPU. Consequently, active
//! pairs (`r < cutoff`) are summed in the exact same order regardless of when
//! a rebuild occurred, preserving bit-for-bit fresh-process restarts under
//! deterministic reciprocal PME.

use std::sync::Arc;

use cudarc::driver::{CudaDevice, CudaSlice, DeviceRepr, DeviceSlice, LaunchAsync, LaunchConfig};
use gumol_core::{System, UnitCell, Vector3D};

use crate::kernels::compile_kernel_for_profile;
use crate::memory::{pack_cell_params, CELL_MATRIX_LEN};
use crate::profile::GpuProfile;
use crate::GpuError;

const NEIGHBOR_KERNEL_SRC: &str = r#"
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

extern "C" __global__ void nl_gather_sorted_positions(
    const double* __restrict__ positions,
    const int* __restrict__ cell_atoms,
    double* __restrict__ sorted_pos,
    const int n_atoms
) {
    int slot = blockIdx.x * blockDim.x + threadIdx.x;
    if (slot >= n_atoms) return;
    int atom = cell_atoms[slot];
    sorted_pos[3 * slot]     = positions[3 * atom];
    sorted_pos[3 * slot + 1] = positions[3 * atom + 1];
    sorted_pos[3 * slot + 2] = positions[3 * atom + 2];
}

extern "C" __global__ void nl_count_neighbors(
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
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    double xi = positions[3 * i];
    double yi = positions[3 * i + 1];
    double zi = positions[3 * i + 2];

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

    int count = 0;
    for (int oz = 0; oz < nz_u; ++oz) {
        int z_off = zs[oz] * nxy;
        for (int oy = 0; oy < ny_u; ++oy) {
            int yz_off = z_off + ys[oy] * nx;
            for (int ox = 0; ox < nx_u; ++ox) {
                int c = yz_off + xs[ox];
                int start = cell_offsets[c];
                int end = cell_offsets[c + 1];
                for (int slot = start; slot < end; ++slot) {
                    int j = cell_atoms[slot];
                    if (j == i) continue;
                    double dx = xi - sorted_pos[3 * slot];
                    double dy = yi - sorted_pos[3 * slot + 1];
                    double dz = zi - sorted_pos[3 * slot + 2];
                    apply_cell_pbc_fast(dx, dy, dz, cell_matrix, is_triclinic, cell_a, cell_b, cell_c, inv_a, inv_b, inv_c);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < r_eff2) {
                        ++count;
                    }
                }
            }
        }
    }
    degrees[i] = count;
}

extern "C" __global__ void nl_fill_neighbors(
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
    int nx = grid_dims[0];
    int ny = grid_dims[1];
    int nz = grid_dims[2];
    int n_atoms = grid_dims[3];
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_atoms) return;

    int base = offsets[i];
    int len = offsets[i + 1] - base;
    if (len <= 0) return;

    double xi = positions[3 * i];
    double yi = positions[3 * i + 1];
    double zi = positions[3 * i + 2];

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

    int k = 0;
    for (int oz = 0; oz < nz_u; ++oz) {
        int z_off = zs[oz] * nxy;
        for (int oy = 0; oy < ny_u; ++oy) {
            int yz_off = z_off + ys[oy] * nx;
            for (int ox = 0; ox < nx_u; ++ox) {
                int c = yz_off + xs[ox];
                int start = cell_offsets[c];
                int end = cell_offsets[c + 1];
                for (int slot = start; slot < end; ++slot) {
                    int j = cell_atoms[slot];
                    if (j == i) continue;
                    double dx = xi - sorted_pos[3 * slot];
                    double dy = yi - sorted_pos[3 * slot + 1];
                    double dz = zi - sorted_pos[3 * slot + 2];
                    apply_cell_pbc_fast(dx, dy, dz, cell_matrix, is_triclinic, cell_a, cell_b, cell_c, inv_a, inv_b, inv_c);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < r_eff2) {
                        neighbors[base + k] = j;
                        ++k;
                    }
                }
            }
        }
    }

    // In-place Knuth-gap shellsort keeps every atom's neighbor list strictly
    // sorted by atom index j, guaranteeing identical floating-point summation
    // order across rebuilds and fresh-process restarts.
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
    if device.has_func(MODULE_NAME, "nl_gather_sorted_positions")
        && device.has_func(MODULE_NAME, "nl_count_neighbors")
        && device.has_func(MODULE_NAME, "nl_fill_neighbors")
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
                "nl_gather_sorted_positions",
                "nl_count_neighbors",
                "nl_fill_neighbors",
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

/// Device-resident Verlet CSR neighbor list built directly on CUDA.
#[derive(Default)]
pub(crate) struct GpuVerletList {
    natoms: usize,
    cutoff: f64,
    skin: f64,
    reference_cell: Option<UnitCell>,
    reference_positions: Vec<Vector3D>,
    host_pos_flat: Vec<f64>,
    host_atom_cell: Vec<i32>,
    host_cell_offsets: Vec<i32>,
    host_cell_atoms: Vec<i32>,
    host_degrees: Vec<i32>,
    host_offsets: Vec<i32>,
    d_ref_positions: Option<CudaSlice<f64>>,
    d_rebuild_flag: Option<CudaSlice<i32>>,
    d_cell_matrix: Option<CudaSlice<f64>>,
    d_grid_dims: Option<CudaSlice<i32>>,
    d_atom_cell: Option<CudaSlice<i32>>,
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

        self.reference_cell = Some(system.cell);
        self.natoms = n;
        self.cutoff = cutoff;
        self.skin = skin;

        if n == 0 {
            self.reference_positions.clear();
            upload_exact(device, &mut self.d_offsets, &[0_i32])?;
            ensure_exact_zeros(device, &mut self.d_neighbors, 1)?;
            self.rebuilds += 1;
            return Ok(());
        }

        if positions_dev.len() < 3 * n {
            return Err(GpuError::Driver("device positions buffer smaller than system".into()));
        }

        // Snapshot current device positions so cell binning and reference
        // coordinates match `positions_dev` even when host positions are
        // deferred under GPU-resident integration.
        self.host_pos_flat.resize(3 * n, 0.0);
        device
            .dtoh_sync_copy_into(&positions_dev.slice(0..3 * n), &mut self.host_pos_flat)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        self.reference_positions.clear();
        self.reference_positions.reserve(n);
        for &[x, y, z] in self.host_pos_flat.as_chunks::<3>().0 {
            self.reference_positions.push(Vector3D::new(x, y, z));
        }
        ensure_exact_zeros(device, &mut self.d_ref_positions, 3 * n)?;
        device
            .dtod_copy(&positions_dev.slice(0..3 * n), self.d_ref_positions.as_mut().unwrap())
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        let r_eff = cutoff + skin;
        let r_eff2 = r_eff * r_eff;
        let [nx, ny, nz] = gumol_core::sys::build_cell_bins(
            &system.cell,
            &self.reference_positions,
            r_eff,
            &mut self.host_atom_cell,
            &mut self.host_cell_offsets,
            &mut self.host_cell_atoms,
        )
        .map_err(GpuError::Driver)?;

        let cell_params = pack_cell_params(&system.cell);
        debug_assert_eq!(cell_params.len(), CELL_MATRIX_LEN);
        let grid_dims = [nx as i32, ny as i32, nz as i32, n as i32];
        upload_exact(device, &mut self.d_cell_matrix, &cell_params)?;
        upload_exact(device, &mut self.d_grid_dims, &grid_dims)?;
        upload_exact(device, &mut self.d_atom_cell, &self.host_atom_cell)?;
        upload_exact(device, &mut self.d_cell_offsets, &self.host_cell_offsets)?;
        upload_exact(device, &mut self.d_cell_atoms, &self.host_cell_atoms)?;

        ensure_exact_zeros(device, &mut self.d_sorted_pos, 3 * n)?;
        ensure_exact_zeros(device, &mut self.d_degrees, n)?;

        load_neighbor_kernels(device, profile)?;
        let block = profile.block_size;
        let cfg = LaunchConfig {
            grid_dim: ((n as u32).div_ceil(block).max(1), 1, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: 0,
        };

        let gather_fn = device
            .get_func(MODULE_NAME, "nl_gather_sorted_positions")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            gather_fn.launch(
                cfg,
                (
                    positions_dev,
                    self.d_cell_atoms.as_ref().unwrap(),
                    self.d_sorted_pos.as_mut().unwrap(),
                    n as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        let count_fn = device
            .get_func(MODULE_NAME, "nl_count_neighbors")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            count_fn.launch(
                cfg,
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

        if total_edges > 0 {
            let fill_fn = device
                .get_func(MODULE_NAME, "nl_fill_neighbors")
                .ok_or(GpuError::KernelLaunchFailed)?;
            unsafe {
                fill_fn.launch(
                    cfg,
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

        self.rebuilds += 1;
        Ok(())
    }
}
