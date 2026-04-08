// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Cell-linked list algorithm for efficient neighbor searching.
//!
//! This module implements a cell-linked list data structure for O(N) neighbor
//! list construction, replacing the O(N²) naive approach. The space is
//! divided into cells of size >= cutoff, and each particle is assigned to a
//! cell. Neighbors are found by checking particles in adjacent cells only.

use crate::System;
use crate::{UnitCell, Vector3D};
use log::trace;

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

    /// Pairs currently in the neighbor list
    pairs: Vec<(usize, usize)>,

    /// Per-atom adjacency list: `adjacency[i]` contains ALL neighbors of atom i
    /// (both j > i and j < i). This enables contention-free parallel force
    /// computation where each thread handles a single atom.
    adjacency: Vec<Vec<usize>>,

    /// Whether periodic boundary conditions are active
    periodic: [bool; 3],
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
            pairs: Vec::new(),
            adjacency: Vec::new(),
            periodic: [true, true, true],
        }
    }

    /// Get the cutoff distance
    pub fn cutoff(&self) -> f64 {
        self.cutoff
    }

    /// Set the cutoff distance
    pub fn set_cutoff(&mut self, cutoff: f64) {
        self.cutoff = cutoff;
        self.skin = cutoff * 0.3;
        self.effective_cutoff = cutoff + self.skin;
        self.cell_size = self.effective_cutoff;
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
        current_step - self.last_step >= self.update_frequency
            || self.max_displacement > self.skin * 0.5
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
        T: NeighborListSource,
    {
        if self.natoms != system.natoms() {
            // System size changed, need full rebuild
            self.resize(system.natoms());
            self.rebuild(system);
            self.last_step = system.step();
            self.max_displacement = 0.0;
            return;
        }

        let current_step = system.step();
        if self.needs_update(current_step) {
            self.rebuild(system);
            self.last_step = current_step;
            self.max_displacement = 0.0;
        }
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
        T: NeighborListSource,
    {
        // Recompute cell grid from actual unit cell dimensions
        self.resize_cells(system.cell());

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

        trace!("Neighbor list rebuilt: {} pairs, {} cells", self.pairs.len(), self.head.len());
    }

    /// Get cell index for a position
    fn get_cell_index(&self, pos: &Vector3D) -> [i32; 3] {
        let ix = (pos[0] / self.cell_size).floor() as i32;
        let iy = (pos[1] / self.cell_size).floor() as i32;
        let iz = (pos[2] / self.cell_size).floor() as i32;
        [ix, iy, iz]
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
        T: NeighborListSource,
    {
        self.pairs.clear();
        self.adjacency.clear();
        self.adjacency.resize(self.natoms, Vec::new());
        let r2_cut = self.cutoff * self.cutoff;

        for iz in 0..self.ncells[2] {
            for iy in 0..self.ncells[1] {
                for ix in 0..self.ncells[0] {
                    let center_idx = self.flatten_cell_index(&[ix as i32, iy as i32, iz as i32]);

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
                                self.pairs.push((a, b));
                                self.adjacency[i].push(j);
                                self.adjacency[j].push(i);
                            }
                            j_particle = self.next[j_particle as usize];
                        }
                        i_particle = self.next[i_particle as usize];
                    }

                    // Half-shell neighbor cells
                    for &(dx, dy, dz) in &Self::HALF_SHELL_OFFSETS {
                        let nx = ix as i32 + dx;
                        let ny = iy as i32 + dy;
                        let nz = iz as i32 + dz;

                        let neighbor_idx = self.flatten_cell_index(&[nx, ny, nz]);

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
                                    self.pairs.push((a, b));
                                    self.adjacency[i].push(j);
                                    self.adjacency[j].push(i);
                                }
                                j_particle = self.next[j_particle as usize];
                            }
                            i_particle = self.next[i_particle as usize];
                        }
                    }
                }
            }
        }
    }

    /// Calculate squared distance between two positions with PBC
    fn distance2<T>(&self, system: &T, pos_i: &Vector3D, pos_j: &Vector3D) -> f64
    where
        T: NeighborListSource,
    {
        let mut dx = pos_i[0] - pos_j[0];
        let mut dy = pos_i[1] - pos_j[1];
        let mut dz = pos_i[2] - pos_j[2];

        // Apply minimum image convention for periodic dimensions
        let cell = system.cell();
        if self.periodic[0] && !cell.is_infinite() {
            let a = cell.a();
            if a > 0.0 {
                dx -= (dx / a).round() * a;
            }
        }
        if self.periodic[1] && !cell.is_infinite() {
            let b = cell.b();
            if b > 0.0 {
                dy -= (dy / b).round() * b;
            }
        }
        if self.periodic[2] && !cell.is_infinite() {
            let c = cell.c();
            if c > 0.0 {
                dz -= (dz / c).round() * c;
            }
        }

        dx * dx + dy * dy + dz * dz
    }

    /// Get iterator over all neighbor pairs (i < j).
    pub fn pairs(&self) -> impl Iterator<Item = &(usize, usize)> {
        self.pairs.iter()
    }

    /// Get all neighbors of atom `i` (includes both j > i and j < i).
    ///
    /// This enables contention-free parallel force computation: each thread
    /// handles one atom and computes its total force independently, without
    /// needing Newton's 3rd law sharing or thread-local storage.
    #[inline]
    pub fn neighbors_of(&self, i: usize) -> &[usize] {
        &self.adjacency[i]
    }

    /// Get number of pairs in the neighbor list
    pub fn npairs(&self) -> usize {
        self.pairs.len()
    }

    /// Track particle displacement for skin-based updates
    pub fn track_displacement<T>(&mut self, _system: &T, displacements: &[Vector3D])
    where
        T: NeighborListSource,
    {
        if displacements.len() != self.natoms {
            return;
        }

        for disp in displacements {
            let d2 = disp[0] * disp[0] + disp[1] * disp[1] + disp[2] * disp[2];
            let d = d2.sqrt();
            self.max_displacement = self.max_displacement.max(d);
        }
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

        // Should find pair (0, 1) but not (0, 2) or (1, 2)
        assert!(nl.pairs().any(|&(i, j)| (i == 0 && j == 1) || (i == 1 && j == 0)));
        assert!(!nl.pairs().any(|&(i, j)| i == 2 || j == 2));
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
}
