// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Cell-linked list algorithm for efficient neighbor searching.
//!
//! This module implements a cell-linked list data structure for O(N) neighbor
//! list construction, replacing the O(N²) naive approach. The space is
//! divided into cells of size >= cutoff, and each particle is assigned to a
//! cell. Neighbors are found by checking particles in adjacent cells only.

use rayon::prelude::*;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::{CellShape, UnitCell, Vector3D};
use crate::{Configuration, System};
use log::trace;

static NEXT_GENERATION: AtomicU64 = AtomicU64::new(1);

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

    /// Last system step when neighbor list was updated
    last_step: u64,

    /// Update frequency (rebuild every N steps)
    update_frequency: u64,

    /// Maximum displacement since last rebuild (for skin-based updates)
    max_displacement: f64,

    /// Particle positions at the time of the last rebuild, used to detect
    /// when particles moved more than half the skin distance.
    reference_positions: Vec<Vector3D>,

    reference_cell: Option<UnitCell>,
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
    /// Create a new neighbor list with the specified cutoff
    ///
    /// # Arguments
    ///
    /// * `cutoff` - Cutoff distance in Angstroms
    ///
    /// # Example
    ///
    /// ```
    /// use gumol_core::sys::NeighborList;
    ///
    /// let neighbor_list = NeighborList::new(10.0);
    /// ```
    pub fn new(cutoff: f64) -> Self {
        NeighborList::with_update_frequency(cutoff, 10)
    }

    /// Create a new neighbor list with specified cutoff and update frequency
    ///
    /// # Arguments
    ///
    /// * `cutoff` - Cutoff distance in Angstroms
    /// * `update_frequency` - Rebuild neighbor list every N steps (default: 10)
    pub fn with_update_frequency(cutoff: f64, update_frequency: u64) -> Self {
        assert!(
            cutoff.is_finite() && cutoff > 0.0,
            "neighbor cutoff must be finite and positive"
        );
        let skin = cutoff * 0.3; // 30% skin by default
        let effective_cutoff = cutoff + skin;

        NeighborList {
            cutoff,
            skin,
            effective_cutoff,
            cell_size: effective_cutoff,
            ncells: [0, 0, 0],
            head: Vec::new(),
            next: Vec::new(),
            natoms: 0,
            particle_cell: Vec::new(),
            last_step: 0,
            update_frequency,
            max_displacement: 0.0,
            reference_positions: Vec::new(),
            reference_cell: None,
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
        self.skin = cutoff * 0.3;
        self.effective_cutoff = cutoff + self.skin;
        self.cell_size = self.effective_cutoff;
        self.reference_cell = None;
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
        self.reference_cell.is_none()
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
    /// This will rebuild the cell-linked list if the update frequency has been
    /// exceeded or if particles have moved too far.
    ///
    /// # Arguments
    ///
    /// * `system` - Reference to the system containing particle positions
    pub fn update<T>(&mut self, system: &T)
    where
        T: NeighborListSource + Sync,
    {
        if self.natoms != system.natoms() || self.reference_cell.as_ref() != Some(system.cell()) {
            // System size changed, need full rebuild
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
        T: NeighborListSource,
    {
        if self.reference_positions.len() != self.natoms {
            return;
        }
        let mut max_d2: f64 = 0.0;
        for i in 0..self.natoms {
            // Unwrapped displacement is conservative even if callers wrap positions,
            // and cannot mistake a full-box traversal for zero motion.
            let d2 = (*system.position(i) - self.reference_positions[i]).norm2();
            max_d2 = max_d2.max(d2);
        }
        self.max_displacement = max_d2.sqrt();
    }

    /// Resize internal arrays for a new number of particles.
    /// Cell dimensions are computed from the actual UnitCell in `rebuild()`.
    fn resize(&mut self, natoms: usize) {
        self.natoms = natoms;
        self.next.resize(natoms, -1);
        self.particle_cell.resize(natoms, [0, 0, 0]);
    }

    /// Compute cell grid dimensions from the actual unit cell geometry.
    fn resize_cells(&mut self, cell: &UnitCell) {
        if cell.is_infinite() {
            // For infinite cells, use a single cell (degrades to O(N²) but
            // at least doesn't crash). Neighbor list is not useful here.
            self.ncells = [1, 1, 1];
        } else {
            let lengths = cell.lengths();
            self.ncells = [
                (lengths[0] / self.cell_size).floor().max(1.0) as usize,
                (lengths[1] / self.cell_size).floor().max(1.0) as usize,
                (lengths[2] / self.cell_size).floor().max(1.0) as usize,
            ];
        }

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

    /// Rebuild the entire cell-linked list and neighbor pairs
    fn rebuild<T>(&mut self, system: &T)
    where
        T: NeighborListSource + Sync,
    {
        self.reference_cell = Some(*system.cell());
        // Recompute cell grid from actual unit cell dimensions
        self.resize_cells(system.cell());

        // Save the reference positions for skin-based displacement tracking
        self.reference_positions.clear();
        self.reference_positions.extend((0..self.natoms).map(|i| *system.position(i)));

        // Reset cell heads
        for head in &mut self.head {
            *head = -1;
        }

        // Assign particles to cells
        for i in 0..self.natoms {
            let pos = system.position(i);
            let cell = self.get_cell_index(pos);
            self.particle_cell[i] = cell;

            let cell_idx = self.flatten_cell_index(&cell);
            self.next[i] = self.head[cell_idx];
            self.head[cell_idx] = i as i32;

            trace!(
                "Particle {} at ({}, {}, {}) -> cell [{}, {}, {}] -> idx {}",
                i,
                pos[0],
                pos[1],
                pos[2],
                cell[0],
                cell[1],
                cell[2],
                cell_idx
            );
        }

        // Build neighbor pairs
        self.build_pairs(system);
        self.build_adjacency();
        self.generation = NEXT_GENERATION.fetch_add(1, Ordering::Relaxed);

        trace!("Neighbor list rebuilt: {} pairs, {} cells", self.pairs.len(), self.head.len());
    }

    /// Get cell index for a position
    fn get_cell_index(&self, pos: &Vector3D) -> [i32; 3] {
        let cell = self.reference_cell.as_ref().expect("cell set before indexing");
        if cell.is_infinite() {
            return [0; 3];
        }
        let lengths = cell.lengths();
        std::array::from_fn(|axis| {
            let fraction = (pos[axis] / lengths[axis]).rem_euclid(1.0);
            ((fraction * self.ncells[axis] as f64) as usize).min(self.ncells[axis] - 1) as i32
        })
    }

    /// Flatten 3D cell index to 1D
    fn flatten_cell_index(&self, cell: &[i32; 3]) -> usize {
        let ix = ((cell[0] % self.ncells[0] as i32 + self.ncells[0] as i32) % self.ncells[0] as i32)
            as usize;
        let iy = ((cell[1] % self.ncells[1] as i32 + self.ncells[1] as i32) % self.ncells[1] as i32)
            as usize;
        let iz = ((cell[2] % self.ncells[2] as i32 + self.ncells[2] as i32) % self.ncells[2] as i32)
            as usize;

        iz * self.ncells[0] * self.ncells[1] + iy * self.ncells[0] + ix
    }

    /// Half-shell neighbor cell offsets.
    ///
    /// For each cell, we only check 13 of the 26 neighbor cells (plus
    /// the same cell with i < j). This avoids double-counting without
    /// needing a HashSet. The 13 offsets cover exactly one half of the
    /// 3D neighbor stencil:
    ///   - All 9 cells with dz = +1
    ///   - 3 cells with dz = 0, dy = +1
    ///   - 1 cell  with dz = 0, dy = 0, dx = +1
    const HALF_SHELL_OFFSETS: [(i32, i32, i32); 13] = [
        // dz = +1: all 9 neighbors in the z+1 layer
        (-1, -1, 1),
        (0, -1, 1),
        (1, -1, 1),
        (-1, 0, 1),
        (0, 0, 1),
        (1, 0, 1),
        (-1, 1, 1),
        (0, 1, 1),
        (1, 1, 1),
        // dz = 0, dy = +1: 3 neighbors in the y+1 row
        (-1, 1, 0),
        (0, 1, 0),
        (1, 1, 0),
        // dz = 0, dy = 0, dx = +1: 1 neighbor
        (1, 0, 0),
    ];

    /// Build neighbor pairs using half-shell iteration.
    ///
    /// For same-cell pairs, use i < j to avoid duplicates.
    /// For neighbor-cell pairs, the half-shell offsets ensure each cell
    /// pair is visited exactly once.
    fn build_pairs<T>(&mut self, system: &T)
    where
        T: NeighborListSource + Sync,
    {
        self.pairs.clear();
        let r2_cut = self.effective_cutoff * self.effective_cutoff;

        // With fewer than 3 cells in any dimension, the half-shell offsets
        // wrap around and visit the same neighbor cell more than once, which
        // would double-count pairs. Fall back to a direct O(N²) build in
        // that case: it is correct, and such grids are small anyway.
        if self.ncells.iter().any(|&n| n < 3) || system.cell().shape() == CellShape::Triclinic {
            for i in 0..self.natoms {
                let pos_i = system.position(i);
                for j in (i + 1)..self.natoms {
                    let pos_j = system.position(j);
                    let r2 = self.distance2(system, pos_i, pos_j);
                    if r2 < r2_cut {
                        self.pairs.push((i, j));
                    }
                }
            }
            return;
        }

        // Distance checks are done in parallel over the cells, each cell
        // producing its own local pair list; the lists are then merged and
        // the per-atom adjacency is filled from the merged pairs.
        let (nx, ny) = (self.ncells[0], self.ncells[1]);
        let ncells_total = self.ncells[0] * self.ncells[1] * self.ncells[2];

        let cell_pairs: Vec<Vec<(usize, usize)>> = (0..ncells_total)
            .into_par_iter()
            .map(|center_idx| {
                let ix = (center_idx % nx) as i32;
                let iy = ((center_idx / nx) % ny) as i32;
                let iz = (center_idx / (nx * ny)) as i32;

                let mut local_pairs = Vec::new();

                // Same-cell pairs
                let mut i_particle = self.head[center_idx];
                while i_particle >= 0 {
                    let i = i_particle as usize;
                    let pos_i = system.position(i);

                    let mut j_particle = self.next[i_particle as usize];
                    while j_particle >= 0 {
                        let j = j_particle as usize;
                        let pos_j = system.position(j);
                        let r2 = self.distance2(system, pos_i, pos_j);
                        if r2 < r2_cut {
                            let (a, b) = if i < j { (i, j) } else { (j, i) };
                            local_pairs.push((a, b));
                        }
                        j_particle = self.next[j_particle as usize];
                    }
                    i_particle = self.next[i_particle as usize];
                }

                // Half-shell neighbor cells
                for &(dx, dy, dz) in &Self::HALF_SHELL_OFFSETS {
                    let neighbor_idx = self.flatten_cell_index(&[ix + dx, iy + dy, iz + dz]);

                    // Skip if the offset wraps around to the same cell
                    // (happens when ncells < 3 in any dimension)
                    if neighbor_idx == center_idx {
                        continue;
                    }

                    let mut i_particle = self.head[center_idx];
                    while i_particle >= 0 {
                        let i = i_particle as usize;
                        let pos_i = system.position(i);

                        let mut j_particle = self.head[neighbor_idx];
                        while j_particle >= 0 {
                            let j = j_particle as usize;
                            let pos_j = system.position(j);
                            let r2 = self.distance2(system, pos_i, pos_j);
                            if r2 < r2_cut {
                                let (a, b) = if i < j { (i, j) } else { (j, i) };
                                local_pairs.push((a, b));
                            }
                            j_particle = self.next[j_particle as usize];
                        }
                        i_particle = self.next[i_particle as usize];
                    }
                }

                local_pairs
            })
            .collect();

        for local_pairs in cell_pairs {
            for (i, j) in local_pairs {
                self.pairs.push((i, j));
            }
        }
    }

    fn build_adjacency(&mut self) {
        self.neighbor_offsets.clear();
        self.neighbor_offsets.resize(self.natoms + 1, 0);
        for &(i, j) in &self.pairs {
            self.neighbor_offsets[i + 1] += 1;
            self.neighbor_offsets[j + 1] += 1;
        }
        for i in 0..self.natoms {
            self.neighbor_offsets[i + 1] += self.neighbor_offsets[i];
        }
        self.neighbors.resize(2 * self.pairs.len(), 0);
        let mut cursor = self.neighbor_offsets[..self.natoms].to_vec();
        for &(i, j) in &self.pairs {
            self.neighbors[cursor[i]] = j;
            self.neighbors[cursor[j]] = i;
            cursor[i] += 1;
            cursor[j] += 1;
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

    /// Calculate squared distance between two positions with PBC
    fn distance2<T>(&self, system: &T, pos_i: &Vector3D, pos_j: &Vector3D) -> f64
    where
        T: NeighborListSource,
    {
        let mut dr = *pos_i - *pos_j;
        system.cell().vector_image(&mut dr);
        dr.norm2()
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

// Implement NeighborListSource for System
mod tests {
    use super::*;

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
    fn test_neighbor_list_creation() {
        let nl = NeighborList::new(10.0);
        assert_eq!(nl.cutoff(), 10.0);
        assert_eq!(nl.update_frequency(), 10);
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
            system.add_atom(Vector3D::new(i as f64, 0.0, 0.0));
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
