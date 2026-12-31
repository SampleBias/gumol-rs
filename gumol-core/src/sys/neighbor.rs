// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Cell-linked list algorithm for efficient neighbor searching.
//!
//! This module implements a cell-linked list data structure for O(N) neighbor
//! pair discovery, followed by sorting the candidate pairs. The space is
//! divided into cells of size >= cutoff, and each particle is assigned to a
//! cell. Neighbors are found by checking particles in adjacent cells only.

use rayon::prelude::*;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::{Configuration, System};
use crate::{UnitCell, Vector3D};
use log::trace;

static NEXT_GENERATION: AtomicU64 = AtomicU64::new(1);

const DEFAULT_MAX_SKIN: f64 = 2.0;
const PARALLEL_THRESHOLD: usize = 4096;

#[inline]
fn default_skin(cutoff: f64) -> f64 {
    (cutoff * 0.3).min(DEFAULT_MAX_SKIN)
}

#[inline]
fn unique_axis_cells(center: usize, count: usize) -> ([usize; 3], usize) {
    match count {
        0 | 1 => ([0, 0, 0], 1),
        2 => ([0, 1, 0], 2),
        _ => {
            let prev = if center == 0 { count - 1 } else { center - 1 };
            let next = if center + 1 == count { 0 } else { center + 1 };
            ([prev, center, next], 3)
        }
    }
}

/// Compute the maximum squared unwrapped displacement between `current` and `reference`.
///
/// Parallelizes automatically with Rayon for large atom counts.
pub fn max_displacement_squared(current: &[Vector3D], reference: &[Vector3D]) -> f64 {
    debug_assert_eq!(current.len(), reference.len());
    let n = current.len().min(reference.len());
    if n >= PARALLEL_THRESHOLD {
        current[..n]
            .par_chunks(PARALLEL_THRESHOLD)
            .zip(reference[..n].par_chunks(PARALLEL_THRESHOLD))
            .map(|(cur, old)| {
                let mut local_max = 0.0_f64;
                for (a, b) in cur.iter().zip(old.iter()) {
                    local_max = local_max.max((*a - *b).norm2());
                }
                local_max
            })
            .reduce(|| 0.0_f64, f64::max)
    } else {
        let mut max_d2 = 0.0_f64;
        for (a, b) in current[..n].iter().zip(reference[..n].iter()) {
            max_d2 = max_d2.max((*a - *b).norm2());
        }
        max_d2
    }
}

/// Compute spatial cell-bin grid dimensions `[nx, ny, nz]` for `cell` and
/// `cell_size` using perpendicular face separations so a cutoff sphere spans
/// at most one neighboring bin per fractional axis (including skewed cells).
pub fn cell_bin_dimensions(cell: &UnitCell, cell_size: f64) -> [usize; 3] {
    super::spatial_bins::dimensions(cell, cell_size)
}

/// Partition `positions` into deterministic periodic spatial bins sized for `cell_size`.
///
/// Populates:
/// - `atom_cell` (`N`): flattened cell index for each atom
/// - `cell_offsets` (`ncells_total + 1`): exclusive prefix offsets per bin
/// - `cell_atoms` (`N`): atom indices packed per bin in ascending atom order
///
/// Returns `[nx, ny, nz]`. Shared by CPU and CUDA Verlet builders so both use
/// identical fractional binning across orthorhombic, triclinic, and infinite cells.
pub fn build_cell_bins(
    cell: &UnitCell,
    positions: &[Vector3D],
    cell_size: f64,
    atom_cell: &mut Vec<i32>,
    cell_offsets: &mut Vec<i32>,
    cell_atoms: &mut Vec<i32>,
) -> Result<[usize; 3], String> {
    let natoms = positions.len();
    if natoms > i32::MAX as usize {
        return Err(format!("atom count {natoms} exceeds i32::MAX"));
    }
    let ncells = super::spatial_bins::dimensions(cell, cell_size);
    let [nx, ny, nz] = ncells;
    let ncells_total = nx
        .checked_mul(ny)
        .and_then(|v| v.checked_mul(nz))
        .ok_or_else(|| "neighbor cell grid dimensions overflow usize".to_string())?;
    if ncells_total > i32::MAX as usize {
        return Err(format!("neighbor cell count {ncells_total} exceeds i32::MAX"));
    }

    atom_cell.resize(natoms, 0);
    cell_offsets.clear();
    cell_offsets.resize(ncells_total + 1, 0);
    cell_atoms.resize(natoms, 0);

    if natoms == 0 {
        return Ok(ncells);
    }

    let nxy = nx * ny;
    let infinite = cell.is_infinite();
    let assign = |pos: &Vector3D| -> i32 {
        if infinite {
            0
        } else {
            let fractional = cell.fractional(pos);
            let ix = ((fractional[0].rem_euclid(1.0) * nx as f64) as usize).min(nx - 1);
            let iy = ((fractional[1].rem_euclid(1.0) * ny as f64) as usize).min(ny - 1);
            let iz = ((fractional[2].rem_euclid(1.0) * nz as f64) as usize).min(nz - 1);
            (iz * nxy + iy * nx + ix) as i32
        }
    };

    if natoms >= PARALLEL_THRESHOLD {
        atom_cell
            .par_iter_mut()
            .zip(positions.par_iter())
            .for_each(|(dst, pos)| *dst = assign(pos));
    } else {
        for (dst, pos) in atom_cell.iter_mut().zip(positions.iter()) {
            *dst = assign(pos);
        }
    }

    for &c in atom_cell.iter() {
        cell_offsets[c as usize + 1] += 1;
    }
    for c in 0..ncells_total {
        cell_offsets[c + 1] += cell_offsets[c];
    }

    let mut cursor = cell_offsets[..ncells_total].to_vec();
    for (i, &c) in atom_cell.iter().enumerate() {
        let cu = c as usize;
        let slot = cursor[cu] as usize;
        cell_atoms[slot] = i as i32;
        cursor[cu] += 1;
    }

    Ok(ncells)
}

/// Neighbor list using cell-linked list algorithm
///
/// The algorithm divides space into a regular grid of cells, where each cell
/// has size equal to or larger than the cutoff distance. Particles are
/// assigned to cells, and neighbor pairs are found by checking particles in
/// adjacent cells only.
///
/// # Complexity
///
/// - Building: O(N) where N is the number of particles
/// - Storage: O(N + N_cells)
/// - Neighbor check per particle: O(1) on average (constant number of adjacent cells)
///
/// # Example
///
/// ```
/// use gumol_core::System;
/// use gumol_core::sys::NeighborList;
///
/// let system = System::new();
/// // ... add particles to system ...
///
/// let mut neighbor_list = NeighborList::new(10.0); // 10.0 Å cutoff
/// neighbor_list.update(&system);
///
/// // Iterate over all pairs
/// for (i, j) in neighbor_list.pairs() {
///     // Compute interaction between particles i and j
/// }
/// ```
#[derive(Clone)]
pub struct NeighborList {
    /// Cutoff distance for neighbor interactions (in Å)
    cutoff: f64,

    /// Skin distance - additional margin to reduce rebuild frequency
    skin: f64,

    /// Whether the caller explicitly chose a custom skin distance
    custom_skin: bool,

    /// Effective cutoff including skin
    effective_cutoff: f64,

    /// Cell size (must be >= effective_cutoff)
    cell_size: f64,

    /// Number of cells in each dimension [nx, ny, nz]
    ncells: [usize; 3],

    /// Cell head pointers: head[icell] = index of first particle in cell icell,
    /// or -1 if cell is empty
    head: Vec<i32>,

    /// Linked list: next[iparticle] = index of next particle in same cell,
    /// or -1 if iparticle is last in its cell
    next: Vec<i32>,

    /// Number of particles
    natoms: usize,

    /// Cell index for each particle
    particle_cell: Vec<[i32; 3]>,

    /// Flattened cell index for each particle (reused across rebuilds)
    atom_cell_idx: Vec<usize>,

    /// Contiguous per-cell atom storage for cache-friendly parallel scans
    cell_offsets: Vec<usize>,
    cell_atoms: Vec<usize>,
    cell_sorted_pos: Vec<Vector3D>,

    /// Last system step when neighbor list was updated
    last_step: u64,

    /// Update frequency (rebuild every N steps; `u64::MAX` means pure displacement trigger)
    update_frequency: u64,

    /// Maximum displacement since last rebuild (for skin-based updates)
    max_displacement: f64,

    /// Particle positions at the time of the last rebuild, used to detect
    /// when particles moved more than half the skin distance.
    reference_positions: Vec<Vector3D>,

    reference_cell: Option<UnitCell>,
    host_stale: bool,
    generation: u64,

    /// Pairs currently in the neighbor list
    pairs: Vec<(usize, usize)>,

    /// Per-atom adjacency list: `adjacency[i]` contains ALL neighbors of atom i
    /// (both j > i and j < i). This enables contention-free parallel force
    /// computation where each thread handles a single atom.
    neighbor_offsets: Vec<usize>,
    neighbors: Vec<usize>,
}

impl NeighborList {
    /// Create a new displacement-driven neighbor list with the specified cutoff.
    ///
    /// Rebuilds trigger automatically when any atom moves by at least half the
    /// skin (`min(0.3 * cutoff, 2.0)` Å) or when the cell or atom count changes.
    pub fn new(cutoff: f64) -> Self {
        Self::with_options_internal(cutoff, default_skin(cutoff), false, u64::MAX)
    }

    /// Create a displacement-driven neighbor list with an explicit skin margin.
    pub fn with_skin(cutoff: f64, skin: f64) -> Self {
        Self::with_options_internal(cutoff, skin, true, u64::MAX)
    }

    /// Create a new neighbor list with specified cutoff and periodic rebuild frequency.
    pub fn with_update_frequency(cutoff: f64, update_frequency: u64) -> Self {
        Self::with_options_internal(cutoff, default_skin(cutoff), false, update_frequency)
    }

    /// Create a neighbor list with explicit cutoff, skin distance, and step cadence.
    pub fn with_options(cutoff: f64, skin: f64, update_frequency: u64) -> Self {
        Self::with_options_internal(cutoff, skin, true, update_frequency)
    }

    fn with_options_internal(
        cutoff: f64,
        skin: f64,
        custom_skin: bool,
        update_frequency: u64,
    ) -> Self {
        assert!(
            cutoff.is_finite() && cutoff > 0.0,
            "neighbor cutoff must be finite and positive"
        );
        assert!(skin.is_finite() && skin > 0.0, "neighbor skin must be finite and positive");
        let effective_cutoff = cutoff + skin;

        NeighborList {
            cutoff,
            skin,
            custom_skin,
            effective_cutoff,
            cell_size: effective_cutoff,
            ncells: [0, 0, 0],
            head: Vec::new(),
            next: Vec::new(),
            natoms: 0,
            particle_cell: Vec::new(),
            atom_cell_idx: Vec::new(),
            cell_offsets: Vec::new(),
            cell_atoms: Vec::new(),
            cell_sorted_pos: Vec::new(),
            last_step: 0,
            update_frequency,
            max_displacement: 0.0,
            reference_positions: Vec::new(),
            reference_cell: None,
            host_stale: false,
            generation: 0,
            pairs: Vec::new(),
            neighbor_offsets: Vec::new(),
            neighbors: Vec::new(),
        }
    }

    /// Get the cutoff distance
    pub fn cutoff(&self) -> f64 {
        self.cutoff
    }

    /// Set the cutoff distance
    pub fn set_cutoff(&mut self, cutoff: f64) {
        assert!(
            cutoff.is_finite() && cutoff > 0.0,
            "neighbor cutoff must be finite and positive"
        );
        self.cutoff = cutoff;
        if !self.custom_skin {
            self.skin = default_skin(cutoff);
        }
        self.effective_cutoff = cutoff + self.skin;
        self.cell_size = self.effective_cutoff;
        self.reference_cell = None;
    }

    /// Get the Verlet skin margin (in Å)
    pub fn skin(&self) -> f64 {
        self.skin
    }

    /// Set an explicit Verlet skin margin (in Å), invalidating the current list.
    pub fn set_skin(&mut self, skin: f64) {
        assert!(skin.is_finite() && skin > 0.0, "neighbor skin must be finite and positive");
        self.skin = skin;
        self.custom_skin = true;
        self.effective_cutoff = self.cutoff + skin;
        self.cell_size = self.effective_cutoff;
        self.reference_cell = None;
    }

    /// Mark the host pair/adjacency buffers as deferred because an external
    /// force provider (such as CUDA) maintains its own neighbor list.
    pub fn mark_host_stale(&mut self) {
        self.host_stale = true;
        self.reference_cell = None;
    }

    /// Whether host pair/adjacency buffers were deferred for a device neighbor list.
    pub fn is_host_stale(&self) -> bool {
        self.host_stale
    }

    /// Get the update frequency
    pub fn update_frequency(&self) -> u64 {
        self.update_frequency
    }

    /// Set the update frequency
    pub fn set_update_frequency(&mut self, freq: u64) {
        self.update_frequency = freq;
    }

    /// Check if the neighbor list needs updating
    pub fn needs_update(&self, current_step: u64) -> bool {
        self.host_stale
            || self.reference_cell.is_none()
            || current_step < self.last_step
            || current_step.saturating_sub(self.last_step) >= self.update_frequency
            || self.max_displacement >= self.skin * 0.5
    }

    /// Get the maximum displacement since last rebuild
    pub fn max_displacement(&self) -> f64 {
        self.max_displacement
    }

    /// Reset the maximum displacement tracking
    pub fn reset_displacement(&mut self) {
        self.max_displacement = 0.0;
    }

    /// Update the neighbor list from a system's particle positions
    ///
    /// Rebuilds the cell-linked list when atom count or cell geometry changes,
    /// when any particle moves by at least half the skin distance, or when an
    /// explicit update frequency is exceeded.
    pub fn update<T>(&mut self, system: &T)
    where
        T: NeighborListSource + Sync,
    {
        if self.host_stale
            || self.natoms != system.natoms()
            || self.reference_cell.as_ref() != Some(system.cell())
        {
            self.resize(system.natoms());
            self.rebuild(system);
            self.last_step = system.step();
            self.max_displacement = 0.0;
            return;
        }

        // Refresh the maximum displacement since the last rebuild, so that
        // fast moving particles trigger a rebuild before the skin is
        // exhausted, even between scheduled updates.
        self.refresh_max_displacement(system);

        let current_step = system.step();
        if self.needs_update(current_step) {
            self.rebuild(system);
            self.last_step = current_step;
            self.max_displacement = 0.0;
        }
    }

    /// Compute the maximum displacement of any particle relative to its
    /// position at the last rebuild. Uses squared distances internally, with
    /// a single sqrt at the end.
    fn refresh_max_displacement<T>(&mut self, system: &T)
    where
        T: NeighborListSource + Sync,
    {
        if self.reference_positions.len() != self.natoms {
            return;
        }
        let max_d2 = if self.natoms >= PARALLEL_THRESHOLD {
            self.reference_positions
                .par_chunks(PARALLEL_THRESHOLD)
                .enumerate()
                .map(|(chunk_idx, refs)| {
                    let base = chunk_idx * PARALLEL_THRESHOLD;
                    let mut local_max = 0.0_f64;
                    for (offset, old) in refs.iter().enumerate() {
                        let d2 = (*system.position(base + offset) - *old).norm2();
                        local_max = local_max.max(d2);
                    }
                    local_max
                })
                .reduce(|| 0.0_f64, f64::max)
        } else {
            let mut local_max = 0.0_f64;
            for (i, old) in self.reference_positions.iter().enumerate() {
                let d2 = (*system.position(i) - *old).norm2();
                local_max = local_max.max(d2);
            }
            local_max
        };
        self.max_displacement = max_d2.sqrt();
    }

    /// Resize internal arrays for a new number of particles.
    /// Cell dimensions are computed from the actual UnitCell in `rebuild()`.
    fn resize(&mut self, natoms: usize) {
        self.natoms = natoms;
        self.next.resize(natoms, -1);
        self.particle_cell.resize(natoms, [0, 0, 0]);
        self.atom_cell_idx.resize(natoms, 0);
        self.cell_atoms.resize(natoms, 0);
        self.cell_sorted_pos.resize(natoms, Vector3D::zero());
    }

    /// Compute cell grid dimensions from the actual unit cell geometry.
    fn resize_cells(&mut self, cell: &UnitCell) {
        self.ncells = super::spatial_bins::dimensions(cell, self.cell_size);

        let ncells_total = self.ncells[0] * self.ncells[1] * self.ncells[2];
        self.head.resize(ncells_total, -1);

        trace!(
            "Neighbor list cells: cell_size={:.2}, {} cells ({}×{}×{})",
            self.cell_size,
            ncells_total,
            self.ncells[0],
            self.ncells[1],
            self.ncells[2]
        );
    }

    /// Rebuild the entire cell-linked list, sorted pairs, and CSR adjacency.
    fn rebuild<T>(&mut self, system: &T)
    where
        T: NeighborListSource + Sync,
    {
        self.host_stale = false;
        let cell = *system.cell();
        self.reference_cell = Some(cell);
        self.resize_cells(&cell);

        self.reference_positions.clear();
        self.reference_positions.extend((0..self.natoms).map(|i| *system.position(i)));

        self.head.fill(-1);
        let ncells_total = self.head.len();
        self.cell_offsets.clear();
        self.cell_offsets.resize(ncells_total + 1, 0);

        if self.natoms == 0 {
            self.pairs.clear();
            self.neighbor_offsets.clear();
            self.neighbor_offsets.push(0);
            self.neighbors.clear();
            self.generation = NEXT_GENERATION.fetch_add(1, Ordering::Relaxed);
            return;
        }

        let [nx, ny, nz] = self.ncells;
        let nxy = nx * ny;
        let infinite = cell.is_infinite();

        // Assign each atom to its 3D and flattened periodic bin in parallel.
        let assign_atom = |i: usize, pcell: &mut [i32; 3], flat: &mut usize| {
            let pos = &self.reference_positions[i];
            if infinite {
                *pcell = [0, 0, 0];
                *flat = 0;
            } else {
                let fractional = cell.fractional(pos);
                let ix = ((fractional[0].rem_euclid(1.0) * nx as f64) as usize).min(nx - 1);
                let iy = ((fractional[1].rem_euclid(1.0) * ny as f64) as usize).min(ny - 1);
                let iz = ((fractional[2].rem_euclid(1.0) * nz as f64) as usize).min(nz - 1);
                *pcell = [ix as i32, iy as i32, iz as i32];
                *flat = iz * nxy + iy * nx + ix;
            }
        };

        if self.natoms >= PARALLEL_THRESHOLD {
            self.particle_cell
                .par_iter_mut()
                .zip(self.atom_cell_idx.par_iter_mut())
                .enumerate()
                .for_each(|(i, (pcell, flat))| assign_atom(i, pcell, flat));
        } else {
            for (i, (pcell, flat)) in
                self.particle_cell.iter_mut().zip(self.atom_cell_idx.iter_mut()).enumerate()
            {
                assign_atom(i, pcell, flat);
            }
        }

        // Populate legacy linked list (`head`/`next`) and count atoms per bin.
        for (i, &cell_idx) in self.atom_cell_idx.iter().enumerate() {
            self.next[i] = self.head[cell_idx];
            self.head[cell_idx] = i as i32;
            self.cell_offsets[cell_idx + 1] += 1;
        }
        for c in 0..ncells_total {
            self.cell_offsets[c + 1] += self.cell_offsets[c];
        }

        // Pack atoms contiguously per cell in ascending atom-ID order with
        // contiguous coordinates (wrapped to [0, L) for orthorhombic cells so
        // minimum-image PBC in the hot loop is branchless with zero divisions).
        let ortho_lengths = if cell.shape() == crate::CellShape::Orthorhombic {
            let l = cell.lengths();
            Some([l[0], l[1], l[2]])
        } else {
            None
        };
        let mut cursor = self.cell_offsets[..ncells_total].to_vec();
        for (i, &cell_idx) in self.atom_cell_idx.iter().enumerate() {
            let slot = cursor[cell_idx];
            self.cell_atoms[slot] = i;
            let mut pos = self.reference_positions[i];
            if let Some([lx, ly, lz]) = ortho_lengths {
                let wx = pos[0].rem_euclid(lx);
                let wy = pos[1].rem_euclid(ly);
                let wz = pos[2].rem_euclid(lz);
                pos = Vector3D::new(
                    if wx >= lx { 0.0 } else { wx },
                    if wy >= ly { 0.0 } else { wy },
                    if wz >= lz { 0.0 } else { wz },
                );
            }
            self.cell_sorted_pos[slot] = pos;
            cursor[cell_idx] = slot + 1;
        }

        self.build_pairs_and_adjacency(&cell, ortho_lengths);
        self.generation = NEXT_GENERATION.fetch_add(1, Ordering::Relaxed);

        trace!("Neighbor list rebuilt: {} pairs, {} cells", self.pairs.len(), self.head.len());
    }

    /// Scan all unique candidate pairs `(i < j)` once via half-shell periodic bins.
    fn collect_cell_pairs(
        &self,
        cell: &UnitCell,
        ortho_lengths: Option<[f64; 3]>,
        r2_cut: f64,
    ) -> Vec<Vec<(u32, u32)>> {
        let [nx, ny, nz] = self.ncells;
        let nxy = nx * ny;
        let ncells_total = self.head.len();
        let half_ortho = ortho_lengths.map(|[lx, ly, lz]| [0.5 * lx, 0.5 * ly, 0.5 * lz]);

        (0..ncells_total)
            .into_par_iter()
            .map(|center| {
                let start_c = self.cell_offsets[center];
                let end_c = self.cell_offsets[center + 1];
                if start_c == end_c {
                    return Vec::new();
                }
                let ix = center % nx;
                let iy = (center / nx) % ny;
                let iz = center / nxy;
                let (x_bins, x_len) = unique_axis_cells(ix, nx);
                let (y_bins, y_len) = unique_axis_cells(iy, ny);
                let (z_bins, z_len) = unique_axis_cells(iz, nz);
                let mut pairs = Vec::new();

                for &nz_i in &z_bins[..z_len] {
                    let z_off = nz_i * nxy;
                    for &ny_i in &y_bins[..y_len] {
                        let yz_off = z_off + ny_i * nx;
                        for &nx_i in &x_bins[..x_len] {
                            let neighbor = yz_off + nx_i;
                            if neighbor < center {
                                continue;
                            }
                            let start_n = self.cell_offsets[neighbor];
                            let end_n = self.cell_offsets[neighbor + 1];
                            if start_n == end_n {
                                continue;
                            }
                            self.scan_cell_pair(
                                cell,
                                ortho_lengths,
                                half_ortho,
                                r2_cut,
                                center == neighbor,
                                start_c..end_c,
                                start_n..end_n,
                                &mut pairs,
                            );
                        }
                    }
                }
                pairs
            })
            .collect()
    }

    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn scan_cell_pair(
        &self,
        cell: &UnitCell,
        ortho_lengths: Option<[f64; 3]>,
        half_ortho: Option<[f64; 3]>,
        r2_cut: f64,
        same_cell: bool,
        range_c: std::ops::Range<usize>,
        range_n: std::ops::Range<usize>,
        pairs: &mut Vec<(u32, u32)>,
    ) {
        let cell_atoms = &self.cell_atoms;
        let sorted_pos = &self.cell_sorted_pos;
        if let (Some([lx, ly, lz]), Some([hx, hy, hz])) = (ortho_lengths, half_ortho) {
            for si in range_c {
                let i = cell_atoms[si] as u32;
                let pi = sorted_pos[si];
                let xi = pi[0];
                let yi = pi[1];
                let zi = pi[2];
                let j_start = if same_cell { si + 1 } else { range_n.start };
                for sj in j_start..range_n.end {
                    let pj = sorted_pos[sj];
                    let mut dx = xi - pj[0];
                    if dx > hx {
                        dx -= lx;
                    } else if dx < -hx {
                        dx += lx;
                    }
                    let mut dy = yi - pj[1];
                    if dy > hy {
                        dy -= ly;
                    } else if dy < -hy {
                        dy += ly;
                    }
                    let mut dz = zi - pj[2];
                    if dz > hz {
                        dz -= lz;
                    } else if dz < -hz {
                        dz += lz;
                    }
                    if dx * dx + dy * dy + dz * dz < r2_cut {
                        let j = cell_atoms[sj] as u32;
                        pairs.push(if i < j { (i, j) } else { (j, i) });
                    }
                }
            }
        } else {
            for si in range_c {
                let i = cell_atoms[si] as u32;
                let pi = sorted_pos[si];
                let j_start = if same_cell { si + 1 } else { range_n.start };
                for sj in j_start..range_n.end {
                    let mut dr = pi - sorted_pos[sj];
                    cell.vector_image(&mut dr);
                    if dr.norm2() < r2_cut {
                        let j = cell_atoms[sj] as u32;
                        pairs.push(if i < j { (i, j) } else { (j, i) });
                    }
                }
            }
        }
    }

    /// Half-shell parallel discovery followed by L2-cached parallel sharded scatter
    /// into sorted unique `(i < j)` pairs and sorted CSR adjacency.
    fn build_pairs_and_adjacency(&mut self, cell: &UnitCell, ortho_lengths: Option<[f64; 3]>) {
        assert!(self.natoms <= u32::MAX as usize, "atom count exceeds u32::MAX");
        let r2_cut = self.effective_cutoff * self.effective_cutoff;
        let natoms = self.natoms;
        let cell_pairs = self.collect_cell_pairs(cell, ortho_lengths, r2_cut);

        let num_shards = if natoms >= PARALLEL_THRESHOLD {
            rayon::current_num_threads().clamp(1, 32)
        } else {
            1
        };
        let shard_size = natoms.div_ceil(num_shards).max(1);
        let num_shards = natoms.div_ceil(shard_size);

        // Stage 1: partition cell pairs into per-atom-range shards in parallel.
        let chunk_size = cell_pairs.len().div_ceil(num_shards).max(1);
        let sharded: Vec<(Vec<Vec<(u32, u32)>>, Vec<Vec<(u32, u32)>>)> = cell_pairs
            .par_chunks(chunk_size)
            .map(|chunk| {
                let mut upper_buckets: Vec<Vec<(u32, u32)>> =
                    (0..num_shards).map(|_| Vec::new()).collect();
                let mut lower_buckets: Vec<Vec<(u32, u32)>> =
                    (0..num_shards).map(|_| Vec::new()).collect();
                for bucket in chunk {
                    for &(i, j) in bucket {
                        upper_buckets[(i as usize) / shard_size].push((i, j));
                        lower_buckets[(j as usize) / shard_size].push((j, i));
                    }
                }
                (upper_buckets, lower_buckets)
            })
            .collect();

        // Count per-shard totals and per-atom degrees in parallel across shards.
        let shard_counts: Vec<(Vec<usize>, Vec<usize>)> = (0..num_shards)
            .into_par_iter()
            .map(|s| {
                let lo = s * shard_size;
                let hi = ((s + 1) * shard_size).min(natoms);
                let len = hi - lo;
                let mut upper = vec![0usize; len];
                let mut adj = vec![0usize; len];
                for (u_all, l_all) in &sharded {
                    for &(i, _) in &u_all[s] {
                        let local = i as usize - lo;
                        upper[local] += 1;
                        adj[local] += 1;
                    }
                    for &(j, _) in &l_all[s] {
                        adj[j as usize - lo] += 1;
                    }
                }
                (upper, adj)
            })
            .collect();

        // Prefix sums over N atoms (< 0.3 ms for 267k atoms).
        self.neighbor_offsets.clear();
        self.neighbor_offsets.resize(natoms + 1, 0);
        let mut pair_offsets = vec![0usize; natoms + 1];
        for (s, (upper, adj)) in shard_counts.iter().enumerate() {
            let lo = s * shard_size;
            for (offset, (&u, &a)) in upper.iter().zip(adj.iter()).enumerate() {
                let i = lo + offset;
                pair_offsets[i + 1] = pair_offsets[i] + u;
                self.neighbor_offsets[i + 1] = self.neighbor_offsets[i] + a;
            }
        }
        let total_pairs = pair_offsets[natoms];
        let total_adj = self.neighbor_offsets[natoms];
        debug_assert_eq!(total_adj, 2 * total_pairs);

        self.pairs.resize(total_pairs, (0, 0));
        self.neighbors.resize(total_adj, 0);

        let mut pairs_out = std::mem::take(&mut self.pairs);
        let mut neighbors_out = std::mem::take(&mut self.neighbors);
        let mut pair_rest = pairs_out.as_mut_slice();
        let mut adj_rest = neighbors_out.as_mut_slice();
        let mut shard_slices: Vec<(usize, usize, &mut [(usize, usize)], &mut [usize])> =
            Vec::with_capacity(num_shards);
        for s in 0..num_shards {
            let lo = s * shard_size;
            let hi = ((s + 1) * shard_size).min(natoms);
            let p_len = pair_offsets[hi] - pair_offsets[lo];
            let a_len = self.neighbor_offsets[hi] - self.neighbor_offsets[lo];
            let (p_head, p_tail) = pair_rest.split_at_mut(p_len);
            let (a_head, a_tail) = adj_rest.split_at_mut(a_len);
            shard_slices.push((lo, hi, p_head, a_head));
            pair_rest = p_tail;
            adj_rest = a_tail;
        }

        // Stage 2: L2-cached parallel scatter + per-atom sort inside each shard.
        let pair_offsets_ref = &pair_offsets;
        let adj_offsets_ref = &self.neighbor_offsets;
        shard_slices
            .into_par_iter()
            .enumerate()
            .for_each(|(s, (lo, hi, p_slice, a_slice))| {
                let len = hi - lo;
                let p_base = pair_offsets_ref[lo];
                let a_base = adj_offsets_ref[lo];
                let mut a_cur: Vec<usize> = (lo..hi).map(|i| adj_offsets_ref[i] - a_base).collect();

                for (u_all, l_all) in &sharded {
                    for &(i, j) in &u_all[s] {
                        let local = i as usize - lo;
                        let ap = a_cur[local];
                        a_slice[ap] = j as usize;
                        a_cur[local] = ap + 1;
                    }
                    for &(j, i) in &l_all[s] {
                        let local = j as usize - lo;
                        let ap = a_cur[local];
                        a_slice[ap] = i as usize;
                        a_cur[local] = ap + 1;
                    }
                }

                for local in 0..len {
                    let i = lo + local;
                    let as_ = adj_offsets_ref[i] - a_base;
                    let ae = adj_offsets_ref[i + 1] - a_base;
                    let row = &mut a_slice[as_..ae];
                    if row.len() > 1 {
                        row.sort_unstable();
                    }
                    let first_upper = row.partition_point(|&j| j <= i);
                    let ps = pair_offsets_ref[i] - p_base;
                    let pe = pair_offsets_ref[i + 1] - p_base;
                    debug_assert_eq!(row.len() - first_upper, pe - ps);
                    for (dst, &j) in p_slice[ps..pe].iter_mut().zip(&row[first_upper..]) {
                        *dst = (i, j);
                    }
                }
            });

        self.pairs = pairs_out;
        self.neighbors = neighbors_out;
    }

    /// Whether the stored pairs still cover this cutoff at the supplied positions and cell.
    /// Read-only force consumers can be called between explicit neighbor-list updates.
    pub fn covers(&self, system: &System, cutoff: f64) -> bool {
        if self.host_stale
            || cutoff <= 0.0
            || cutoff > self.cutoff
            || self.reference_cell.as_ref() != Some(&system.cell)
            || self.reference_positions.len() != system.size()
        {
            return false;
        }
        let half_skin2 = (0.5 * self.skin).powi(2);
        let positions = system.particles().position;
        if self.reference_positions.len() >= PARALLEL_THRESHOLD {
            self.reference_positions
                .par_chunks(PARALLEL_THRESHOLD)
                .zip(positions.par_chunks(PARALLEL_THRESHOLD))
                .all(|(olds, news)| {
                    olds.iter()
                        .zip(news.iter())
                        .all(|(old, new)| (*new - *old).norm2() < half_skin2)
                })
        } else {
            self.reference_positions
                .iter()
                .zip(positions.iter())
                .all(|(old, new)| (*new - *old).norm2() < half_skin2)
        }
    }

    /// Unique revision of the built list, including across clones and replacements.
    pub fn generation(&self) -> u64 {
        self.generation
    }

    /// Contiguous adjacency offsets and atom indices, valid until the next rebuild.
    pub fn adjacency(&self) -> (&[usize], &[usize]) {
        (&self.neighbor_offsets, &self.neighbors)
    }

    /// Get iterator over all neighbor pairs (i < j).
    pub fn pairs(&self) -> impl Iterator<Item = &(usize, usize)> {
        self.pairs.iter()
    }

    /// Get all neighbor pairs (i < j) as a slice, enabling parallel iteration.
    #[inline]
    pub fn pairs_slice(&self) -> &[(usize, usize)] {
        &self.pairs
    }

    /// Sum in atom order so scheduling and zero-contribution skin pairs cannot regroup terms.
    pub(crate) fn sum_pairs<T, F>(&self, term: F) -> T
    where
        T: Send + std::iter::Sum,
        F: Fn(&(usize, usize)) -> T + Send + Sync,
    {
        if rayon::current_num_threads() == 1 {
            self.pairs.iter().map(term).sum()
        } else {
            // Bound the parallel scratch space while keeping one ordered sum across batches.
            const PAIRS_PER_BATCH: usize = 32 * 1024;
            self.pairs
                .chunks(PAIRS_PER_BATCH)
                .flat_map(|batch| batch.par_iter().map(&term).collect::<Vec<T>>())
                .sum()
        }
    }

    /// Get all neighbors of atom `i` (includes both j > i and j < i).
    ///
    /// This enables contention-free parallel force computation: each thread
    /// handles one atom and computes its total force independently, without
    /// needing Newton's 3rd law sharing or thread-local storage.
    #[inline]
    pub fn neighbors_of(&self, i: usize) -> &[usize] {
        &self.neighbors[self.neighbor_offsets[i]..self.neighbor_offsets[i + 1]]
    }

    /// Get number of pairs in the neighbor list
    pub fn npairs(&self) -> usize {
        self.pairs.len()
    }

    /// Track particle displacement for skin-based updates.
    ///
    /// Note: displacements are also tracked automatically by [`NeighborList::update`]
    /// using the positions recorded at the last rebuild, so calling this is
    /// only needed when feeding externally computed displacements.
    pub fn track_displacement<T>(&mut self, _system: &T, displacements: &[Vector3D])
    where
        T: NeighborListSource,
    {
        if displacements.len() != self.natoms {
            return;
        }

        // Compare squared norms, with a single sqrt at the end
        let mut max_d2 = self.max_displacement * self.max_displacement;
        for disp in displacements {
            max_d2 = max_d2.max(disp.norm2());
        }
        self.max_displacement = max_d2.sqrt();
    }

    // GPU support methods

    /// Get cell head pointers (for GPU neighbor list upload)
    pub fn head(&self) -> &[i32] {
        &self.head
    }

    /// Get particle linked list (for GPU neighbor list upload)
    pub fn next(&self) -> &[i32] {
        &self.next
    }

    /// Get number of cells in each dimension (for GPU neighbor list upload)
    pub fn ncells(&self) -> [usize; 3] {
        self.ncells
    }

    /// Get cell size (for GPU neighbor list upload)
    pub fn cell_size(&self) -> f64 {
        self.cell_size
    }
}

/// Trait for types that can provide data needed by NeighborList
pub trait NeighborListSource {
    /// Get the number of atoms
    fn natoms(&self) -> usize;

    /// Get the position of atom i
    fn position(&self, i: usize) -> &Vector3D;

    /// Get the unit cell
    fn cell(&self) -> &UnitCell;

    /// Get the current simulation step
    fn step(&self) -> u64;
}

// Implement NeighborListSource for System
impl NeighborListSource for System {
    #[inline]
    fn natoms(&self) -> usize {
        self.size()
    }

    #[inline]
    fn position(&self, i: usize) -> &Vector3D {
        &self.particles().position[i]
    }

    #[inline]
    fn cell(&self) -> &UnitCell {
        &self.cell
    }

    #[inline]
    fn step(&self) -> u64 {
        self.step
    }
}

// Implement NeighborListSource for Configuration. Configurations have no
// simulation step counter, so `step()` returns 0; a list built from a
// Configuration is meant to be rebuilt on demand each time it is used.
impl NeighborListSource for Configuration {
    #[inline]
    fn natoms(&self) -> usize {
        self.size()
    }

    #[inline]
    fn position(&self, i: usize) -> &Vector3D {
        &self.particles().position[i]
    }

    #[inline]
    fn cell(&self) -> &UnitCell {
        &self.cell
    }

    #[inline]
    fn step(&self) -> u64 {
        0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_only_coverage_checks_geometry_cutoff_and_displacement() {
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        system.add_molecule(crate::Molecule::new(crate::Particle::new("ion")));
        let mut list = NeighborList::new(10.0);
        assert!(!list.covers(&system, 10.0));
        list.update(&system);
        assert!(list.covers(&system, 10.0));
        assert!(!list.covers(&system, 10.1));
        // Default skin for cutoff 10.0 Å is 2.0 Å, so half-skin is 1.0 Å.
        system.particles_mut().position[0][0] = 0.9;
        assert!(list.covers(&system, 10.0));
        system.particles_mut().position[0][0] = 1.0;
        assert!(!list.covers(&system, 10.0));
        list.update(&system);
        assert!(list.covers(&system, 10.0));
        system.cell = UnitCell::cubic(39.0);
        assert!(!list.covers(&system, 10.0));
        list.update(&system);
        system.add_molecule(crate::Molecule::new(crate::Particle::new("ion")));
        assert!(!list.covers(&system, 10.0));
        list.update(&system);
        list.set_cutoff(11.0);
        assert!(!list.covers(&system, 10.0));
    }

    struct TestSystem {
        positions: Vec<Vector3D>,
        step: u64,
        infinite_cell: UnitCell,
    }

    impl TestSystem {
        fn new() -> Self {
            TestSystem {
                positions: Vec::new(),
                step: 0,
                infinite_cell: UnitCell::infinite(),
            }
        }

        fn add_atom(&mut self, pos: Vector3D) {
            self.positions.push(pos);
        }
    }

    impl NeighborListSource for TestSystem {
        fn natoms(&self) -> usize {
            self.positions.len()
        }

        fn position(&self, i: usize) -> &Vector3D {
            &self.positions[i]
        }

        fn cell(&self) -> &UnitCell {
            &self.infinite_cell
        }

        fn step(&self) -> u64 {
            self.step
        }
    }

    #[test]
    fn single_thread_pair_sum_preserves_active_order_across_skin_changes() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        pool.install(|| {
            let energy = |&(_, j): &(usize, usize)| match j {
                1 => 1e16,
                3 | 7 => 1.0,
                5 => -1e16,
                _ => 0.0,
            };
            let mut list = NeighborList::new(1.0);
            list.pairs = vec![(0, 1), (0, 3), (0, 5), (0, 7)];
            assert_eq!(list.sum_pairs(energy), 1.0);
            list.pairs = (1..9).map(|j| (0, j)).collect();
            assert_eq!(list.sum_pairs(energy), 1.0);
        });
    }

    #[test]
    fn parallel_pair_sum_matches_serial_order_across_batches_and_skin_changes() {
        let final_index = 131_073;
        let term = |&(_, j): &(usize, usize)| match j {
            1 => 1e16_f64,
            j if j == final_index => -1e16,
            j if j % 2 == 1 => 1.0,
            _ => 0.0,
        };
        let mut list = NeighborList::new(1.0);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for stride in [2, 1] {
            list.pairs = (1..=final_index).step_by(stride).map(|j| (0, j)).collect();
            let serial = list.pairs.iter().map(term).sum::<f64>();
            assert_eq!(serial, 0.0);
            assert_eq!(pool.install(|| list.sum_pairs(term)).to_bits(), serial.to_bits());
        }
    }

    #[test]
    fn test_neighbor_list_creation() {
        let nl = NeighborList::new(10.0);
        assert_eq!(nl.cutoff(), 10.0);
        assert_eq!(nl.skin(), 2.0);
        assert_eq!(nl.update_frequency(), u64::MAX);
    }

    #[test]
    fn displacement_driven_default_skips_timer_rebuilds() {
        let mut system = TestSystem::new();
        system.infinite_cell = UnitCell::cubic(80.0);
        system.add_atom(Vector3D::new(0.0, 0.0, 0.0));
        system.add_atom(Vector3D::new(5.0, 0.0, 0.0));

        let mut nl = NeighborList::new(10.0);
        nl.update(&system);
        let initial_gen = nl.generation();

        // Advancing many steps with sub-half-skin motion must not rebuild.
        system.positions[0] = Vector3D::new(0.5, 0.0, 0.0);
        for step in [10_u64, 50, 200] {
            system.step = step;
            nl.update(&system);
            assert_eq!(nl.generation(), initial_gen);
        }

        // Crossing half-skin (1.0 Å for default 2.0 Å skin) forces a rebuild.
        system.positions[0] = Vector3D::new(1.05, 0.0, 0.0);
        system.step = 201;
        nl.update(&system);
        assert_ne!(nl.generation(), initial_gen);
        assert_eq!(nl.last_step, 201);
        assert_eq!(nl.max_displacement(), 0.0);
    }

    #[test]
    fn custom_skin_and_host_stale_deferral_refresh_cleanly() {
        use crate::sys::compute::{AtomicVirial, Compute, Forces};
        use crate::sys::ForceProvider;
        use std::sync::Arc;

        struct DeviceOwnedProvider;
        impl ForceProvider for DeviceOwnedProvider {
            fn forces(&self, system: &System) -> Vec<Vector3D> {
                Forces.compute(system)
            }
            fn manages_own_neighbor_list(&self) -> bool {
                true
            }
        }

        let mut nl = NeighborList::with_skin(10.0, 1.5);
        assert_eq!(nl.skin(), 1.5);
        nl.set_cutoff(12.0);
        assert_eq!(nl.skin(), 1.5, "explicit custom skin survives cutoff update");
        nl.set_skin(1.8);
        assert_eq!(nl.skin(), 1.8);

        let mut system = System::with_cell(UnitCell::cubic(50.0));
        for x in [0.0, 12.0] {
            system.add_molecule(crate::Molecule::new(crate::Particle::with_position(
                "Ar",
                Vector3D::new(x, 0.0, 0.0),
            )));
        }
        system.set_pair_potential(
            ("Ar", "Ar"),
            crate::energy::PairInteraction::new(
                Box::new(crate::energy::LennardJones {
                    sigma: 3.0,
                    epsilon: 1.0,
                }),
                10.0,
            ),
        );
        system.set_force_provider(Arc::new(DeviceOwnedProvider));
        system.enable_neighbor_list();
        assert!(system.neighbor_list().unwrap().is_host_stale());
        assert!(!system.neighbor_list().unwrap().covers(&system, 10.0));

        // Move atom 1 inside the cutoff; update_neighbor_list stays deferred.
        system.particles_mut().position[1][0] = 4.0;
        system.step = 1;
        system.update_neighbor_list();
        assert!(system.neighbor_list().unwrap().is_host_stale());

        // CPU Forces / Energy / AtomicVirial must still match direct O(N²).
        let mut direct = system.clone();
        direct.clear_neighbor_list();
        assert!((system.potential_energy() - direct.potential_energy()).abs() < 1e-12);
        assert!((Forces.compute(&system)[0] - Forces.compute(&direct)[0]).norm() < 1e-12);
        assert!(
            (AtomicVirial.compute(&system).trace() - AtomicVirial.compute(&direct).trace()).abs()
                < 1e-12
        );

        // Explicit host refresh clears staleness and populates host adjacency.
        system.ensure_host_neighbor_list();
        let refreshed = system.neighbor_list().unwrap();
        assert!(!refreshed.is_host_stale());
        assert!(refreshed.covers(&system, 10.0));
        assert_eq!(refreshed.npairs(), 1);
    }

    #[test]
    fn skewed_and_thin_periodic_bins_match_all_pairs() {
        use std::collections::BTreeSet;
        for cell in [
            UnitCell::triclinic(35.0, 40.0, 45.0, 60.0, 80.0, 70.0),
            UnitCell::ortho(7.0, 50.0, 60.0),
            UnitCell::ortho(5.0, 8.0, 40.0),
        ] {
            let mut system = System::with_cell(cell);
            for i in 0..300 {
                let fractional = Vector3D::new(
                    (f64::from(i) * 0.618_033_988_75).fract(),
                    (f64::from(i) * 0.414_213_562_37).fract(),
                    (f64::from(i) * 0.732_050_807_57).fract(),
                );
                system.add_molecule(crate::Molecule::new(crate::Particle::with_position(
                    "Ar",
                    cell.cartesian(&fractional),
                )));
            }
            let mut nl = NeighborList::new(3.0);
            nl.update(&system);
            let expected: BTreeSet<_> = (0..system.size())
                .flat_map(|i| (i + 1..system.size()).map(move |j| (i, j)))
                .filter(|&(i, j)| system.nearest_image(i, j).norm2() < 3.9_f64.powi(2))
                .collect();
            assert!(nl.pairs_slice().is_sorted());
            let actual: BTreeSet<_> = nl.pairs().copied().collect();
            assert_eq!(nl.npairs(), actual.len(), "duplicate pairs");
            assert_eq!(actual, expected);
            // Verify adjacency symmetry and strict ascending order per atom.
            let (offsets, neighbors) = nl.adjacency();
            assert_eq!(offsets.len(), system.size() + 1);
            assert_eq!(neighbors.len(), 2 * nl.npairs());
            for i in 0..system.size() {
                let row = nl.neighbors_of(i);
                assert!(row.windows(2).all(|w| w[0] < w[1]), "row {i} must be strictly sorted");
            }
            // Verify shared build_cell_bins matches NeighborList partitioning identically.
            let mut atom_cell = Vec::new();
            let mut cell_offsets = Vec::new();
            let mut cell_atoms = Vec::new();
            let dims = build_cell_bins(
                &system.cell,
                system.particles().position,
                nl.cell_size(),
                &mut atom_cell,
                &mut cell_offsets,
                &mut cell_atoms,
            )
            .unwrap();
            assert_eq!(dims, nl.ncells());
            assert_eq!(cell_atoms.len(), system.size());
            for bin in 0..(dims[0] * dims[1] * dims[2]) {
                let slice = &cell_atoms[cell_offsets[bin] as usize..cell_offsets[bin + 1] as usize];
                assert!(slice.windows(2).all(|w| w[0] < w[1]));
                for &atom in slice {
                    assert_eq!(atom_cell[atom as usize] as usize, bin);
                }
            }
        }
    }

    #[test]
    fn test_neighbor_list_simple() {
        let mut system = TestSystem::new();
        system.add_atom(Vector3D::new(0.0, 0.0, 0.0));
        system.add_atom(Vector3D::new(5.0, 0.0, 0.0));
        system.add_atom(Vector3D::new(15.0, 0.0, 0.0));

        let mut nl = NeighborList::new(10.0);
        nl.update(&system);

        // The skin includes (1, 2), although its distance is at the physical cutoff.
        assert!(nl.pairs().any(|&(i, j)| (i == 0 && j == 1) || (i == 1 && j == 0)));
        assert!(nl.pairs().any(|&(i, j)| i == 1 && j == 2));
        assert!(!nl.pairs().any(|&(i, j)| i == 0 && j == 2));
    }

    #[test]
    fn test_neighbor_list_update_frequency() {
        let mut system = TestSystem::new();
        for i in 0..10 {
            system.add_atom(Vector3D::new(f64::from(i), 0.0, 0.0));
        }

        let mut nl = NeighborList::with_update_frequency(10.0, 5);
        nl.update(&system);

        assert_eq!(nl.last_step, 0);

        system.step = 3;
        nl.update(&system);
        assert_eq!(nl.last_step, 0); // No update yet

        system.step = 6;
        nl.update(&system);
        assert_eq!(nl.last_step, 6); // Updated
    }

    #[test]
    fn test_neighbor_list_skin_displacement_triggers_rebuild() {
        let mut system = TestSystem::new();
        // Large box so cell grid has >= 3 cells per dimension at cutoff 10.
        system.infinite_cell = UnitCell::cubic(100.0);
        system.add_atom(Vector3D::new(0.0, 0.0, 0.0));
        system.add_atom(Vector3D::new(5.0, 0.0, 0.0));

        let mut nl = NeighborList::with_update_frequency(10.0, 1000);
        nl.update(&system);
        let pairs_before = nl.npairs();
        assert!(pairs_before > 0);

        // Skin is 30% of cutoff = 3.0; rebuild triggers when max displacement > 1.5.
        system.positions[0] = Vector3D::new(2.0, 0.0, 0.0);
        system.step = 1;
        nl.update(&system);

        assert!(
            nl.max_displacement() <= nl.cutoff() * 0.3 * 0.5 + 1e-10,
            "displacement should reset after rebuild"
        );
        assert_eq!(nl.last_step, 1);
        assert_eq!(nl.npairs(), pairs_before);
    }
}
