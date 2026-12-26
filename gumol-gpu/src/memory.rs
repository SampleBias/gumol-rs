// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! GPU memory management for simulation data.
//!
//! Handles allocation and transfer of positions, forces, and potential
//! parameters between CPU and GPU.

use gumol_core::Vector3D;
use std::sync::Arc;

use cudarc::driver::{CudaDevice, CudaSlice, DeviceSlice, DriverError};

/// Parameters for uploading neighbor list to GPU
pub struct NeighborListParams {
    /// Cell head pointers
    pub cell_head: Vec<i32>,

    /// Linked list for particles
    pub next: Vec<i32>,

    /// Number of cells in each dimension
    pub ncells: [usize; 3],

    /// Cell size
    pub cell_size: f64,
}

/// Packed unit-cell descriptor uploaded to CUDA kernels:
/// `[a, b, c, is_triclinic, H00..H22 (row-major 9), Hinv00..Hinv22 (row-major 9)]`.
pub const CELL_MATRIX_LEN: usize = 22;

/// Encode a `UnitCell` into the 22-double descriptor consumed by CUDA PBC helpers.
pub fn pack_cell_params(cell: &gumol_core::UnitCell) -> [f64; CELL_MATRIX_LEN] {
    let lengths = cell.lengths();
    let mut out = [0.0; CELL_MATRIX_LEN];
    out[0] = lengths[0];
    out[1] = lengths[1];
    out[2] = lengths[2];
    if cell.shape() == gumol_core::CellShape::Triclinic {
        out[3] = 1.0;
        let h = cell.matrix();
        let h_inv = h.inverse();
        for r in 0..3 {
            for c in 0..3 {
                out[4 + 3 * r + c] = h[r][c];
                out[13 + 3 * r + c] = h_inv[r][c];
            }
        }
    }
    out
}

/// GPU-resident system state for pair force computation.
///
/// Stores positions (3*N), forces (3*N), and orthorhombic/triclinic cell parameters.
pub struct GpuSystemState {
    position_staging: Vec<f64>,
    force_staging: Vec<f64>,
    host_cell: [f64; 3],
    host_cell_matrix: [f64; CELL_MATRIX_LEN],
    /// Number of atoms
    pub n_atoms: usize,

    /// Device positions: [x0,y0,z0, x1,y1,z1, ...] (3*N f64)
    pub positions: CudaSlice<f64>,

    /// Device forces: [fx0,fy0,fz0, fx1,fy1,fz1, ...] (3*N f64)
    pub forces: CudaSlice<f64>,

    /// Device cell lengths [a, b, c] for legacy orthorhombic kernels
    pub cell_lengths: CudaSlice<f64>,

    /// Device 22-double cell descriptor supporting both orthorhombic and triclinic PBC
    pub cell_matrix: CudaSlice<f64>,

    // Neighbor list data structures
    /// Cell parameters for neighbor list, laid out as
    /// `[cell_a, cell_b, cell_c, cell_size, ncells_x, ncells_y, ncells_z]`.
    pub neighbor_cell_params: Option<CudaSlice<f64>>,

    /// Cell head pointers for cell-linked list
    pub neighbor_cell_head: Option<CudaSlice<i32>>,

    /// Linked list for particles in cells
    pub neighbor_next: Option<CudaSlice<i32>>,

    /// Number of cells in each dimension [nx, ny, nz]
    pub neighbor_ncells: [usize; 3],

    /// Cell size for neighbor list
    pub neighbor_cell_size: f64,

    /// Total number of cells
    pub neighbor_ncells_total: usize,
}

impl GpuSystemState {
    /// Allocate and upload system state to GPU.
    ///
    /// # Arguments
    /// * `device` - CUDA device
    /// * `positions` - Particle positions (N × 3)
    /// * `cell_lengths` - Unit cell lengths [a, b, c]
    pub fn upload(
        device: &Arc<CudaDevice>,
        positions: &[Vector3D],
        cell_lengths: [f64; 3],
    ) -> Result<Self, DriverError> {
        Self::upload_with_neighbor_list(device, positions, cell_lengths, None)
    }

    /// Allocate and upload system state to GPU with optional neighbor list.
    ///
    /// # Arguments
    /// * `device` - CUDA device
    /// * `positions` - Particle positions (N × 3)
    /// * `cell_lengths` - Unit cell lengths [a, b, c]
    /// * `neighbor_params` - Optional neighbor list parameters (cell_size, ncells, cell_head, next)
    pub fn upload_with_neighbor_list(
        device: &Arc<CudaDevice>,
        positions: &[Vector3D],
        cell_lengths: [f64; 3],
        neighbor_params: Option<NeighborListParams>,
    ) -> Result<Self, DriverError> {
        let n_atoms = positions.len();

        // Flatten positions to [x0,y0,z0, x1,y1,z1, ...]
        let pos_flat: Vec<f64> = positions.iter().flat_map(|v| [v[0], v[1], v[2]]).collect();

        let positions_dev = device.htod_sync_copy(&pos_flat)?;
        let forces_dev = device.alloc_zeros::<f64>(3 * n_atoms)?;
        let cell_dev = device.htod_sync_copy(&cell_lengths)?;
        let mut cell_matrix_host = [0.0; CELL_MATRIX_LEN];
        cell_matrix_host[0] = cell_lengths[0];
        cell_matrix_host[1] = cell_lengths[1];
        cell_matrix_host[2] = cell_lengths[2];
        let cell_matrix_dev = device.htod_sync_copy(&cell_matrix_host)?;

        // Initialize neighbor list structures if provided
        let (
            neighbor_cell_params,
            neighbor_cell_head,
            neighbor_next,
            neighbor_ncells,
            neighbor_cell_size,
            neighbor_ncells_total,
        ) = if let Some(params) = neighbor_params {
            let cell_head_dev = device.htod_sync_copy(&params.cell_head)?;
            let next_dev = device.htod_sync_copy(&params.next)?;
            let ncells_total = params.ncells[0] * params.ncells[1] * params.ncells[2];

            // Cell parameters: [cell_a, cell_b, cell_c, cell_size, ncells_x, ncells_y, ncells_z]
            let cell_params: Vec<f64> = vec![
                cell_lengths[0],
                cell_lengths[1],
                cell_lengths[2],
                params.cell_size,
                params.ncells[0] as f64,
                params.ncells[1] as f64,
                params.ncells[2] as f64,
            ];
            let cell_params_dev = device.htod_sync_copy(&cell_params)?;

            (
                Some(cell_params_dev),
                Some(cell_head_dev),
                Some(next_dev),
                params.ncells,
                params.cell_size,
                ncells_total,
            )
        } else {
            (None, None, None, [0, 0, 0], 0.0, 0)
        };

        Ok(Self {
            position_staging: pos_flat,
            force_staging: vec![0.0; 3 * n_atoms],
            host_cell: cell_lengths,
            host_cell_matrix: cell_matrix_host,
            n_atoms,
            positions: positions_dev,
            forces: forces_dev,
            cell_lengths: cell_dev,
            cell_matrix: cell_matrix_dev,
            neighbor_cell_params,
            neighbor_cell_head,
            neighbor_next,
            neighbor_ncells,
            neighbor_cell_size,
            neighbor_ncells_total,
        })
    }

    /// Download forces from GPU to host.
    pub fn download_forces(&self, device: &Arc<CudaDevice>) -> Result<Vec<Vector3D>, DriverError> {
        let flat = device.dtoh_sync_copy(&self.forces)?;
        let forces: Vec<Vector3D> =
            flat.chunks_exact(3).map(|c| Vector3D::new(c[0], c[1], c[2])).collect();
        Ok(forces)
    }

    /// Download into reusable staging and output buffers. The synchronous copy
    /// waits for the force kernel, so no separate device-wide barrier is needed.
    pub fn download_forces_into(
        &mut self,
        device: &Arc<CudaDevice>,
        forces: &mut Vec<Vector3D>,
    ) -> Result<(), DriverError> {
        device.dtoh_sync_copy_into(&self.forces, &mut self.force_staging)?;
        forces.clear();
        forces.extend(self.force_staging.chunks_exact(3).map(|c| Vector3D::new(c[0], c[1], c[2])));
        Ok(())
    }

    /// Update positions on GPU (e.g. after integration step).
    pub fn update_positions(
        &mut self,
        device: &Arc<CudaDevice>,
        positions: &[Vector3D],
    ) -> Result<(), DriverError> {
        self.position_staging.clear();
        self.position_staging.extend(positions.iter().flat_map(|v| [v[0], v[1], v[2]]));
        device.htod_sync_copy_into(&self.position_staging, &mut self.positions)?;
        Ok(())
    }

    /// Update the cell lengths on GPU in place.
    pub fn update_cell_lengths(
        &mut self,
        device: &Arc<CudaDevice>,
        cell_lengths: [f64; 3],
    ) -> Result<(), DriverError> {
        if self.host_cell != cell_lengths {
            device.htod_sync_copy_into(&cell_lengths, &mut self.cell_lengths)?;
            self.host_cell = cell_lengths;
        }
        Ok(())
    }

    /// Update the full orthorhombic/triclinic unit-cell descriptor on GPU in place.
    pub fn update_cell(
        &mut self,
        device: &Arc<CudaDevice>,
        cell: &gumol_core::UnitCell,
    ) -> Result<(), DriverError> {
        let lengths = cell.lengths();
        self.update_cell_lengths(device, [lengths[0], lengths[1], lengths[2]])?;
        let packed = pack_cell_params(cell);
        if self.host_cell_matrix != packed {
            device.htod_sync_copy_into(&packed, &mut self.cell_matrix)?;
            self.host_cell_matrix = packed;
        }
        Ok(())
    }

    /// Whether this state was allocated for `n_atoms` particles and can be
    /// reused (positions/forces buffers have the right size).
    pub fn matches_size(&self, n_atoms: usize) -> bool {
        self.n_atoms == n_atoms
    }

    /// Re-upload the neighbor list arrays into this state, reusing the
    /// existing device allocations when their sizes match. This lets the
    /// caller keep a single persistent state across MD steps and only push
    /// the (small) cell-list data that actually changed.
    pub fn refresh_neighbor_list(
        &mut self,
        device: &Arc<CudaDevice>,
        cell_lengths: [f64; 3],
        params: &NeighborListParams,
    ) -> Result<(), DriverError> {
        let ncells_total = params.ncells[0] * params.ncells[1] * params.ncells[2];
        let cell_params: Vec<f64> = vec![
            cell_lengths[0],
            cell_lengths[1],
            cell_lengths[2],
            params.cell_size,
            params.ncells[0] as f64,
            params.ncells[1] as f64,
            params.ncells[2] as f64,
        ];

        // Cell head buffer (size = number of cells, which can change on rebuild)
        match &mut self.neighbor_cell_head {
            Some(buf) if buf.len() == params.cell_head.len() => {
                device.htod_sync_copy_into(&params.cell_head, buf)?;
            }
            _ => {
                self.neighbor_cell_head = Some(device.htod_sync_copy(&params.cell_head)?);
            }
        }

        // Linked list buffer (size = number of atoms, constant across steps)
        match &mut self.neighbor_next {
            Some(buf) if buf.len() == params.next.len() => {
                device.htod_sync_copy_into(&params.next, buf)?;
            }
            _ => {
                self.neighbor_next = Some(device.htod_sync_copy(&params.next)?);
            }
        }

        match &mut self.neighbor_cell_params {
            Some(buf) if buf.len() == cell_params.len() => {
                device.htod_sync_copy_into(&cell_params, buf)?;
            }
            _ => {
                self.neighbor_cell_params = Some(device.htod_sync_copy(&cell_params)?);
            }
        }

        self.neighbor_ncells = params.ncells;
        self.neighbor_cell_size = params.cell_size;
        self.neighbor_ncells_total = ncells_total;
        Ok(())
    }
}
