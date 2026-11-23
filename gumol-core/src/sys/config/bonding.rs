// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::collections::{HashMap, HashSet};
use std::hash::{Hash, Hasher};
use std::ops::Range;
use std::sync::OnceLock;

use crate::Array2;
use crate::{Angle, Bond, BondDistances, Dihedral};

#[derive(Debug, Clone)]
enum LocalPaths {
    Dense(Array2<BondDistances>),
    Sparse(HashMap<(usize, usize), BondDistances>),
}

impl LocalPaths {
    fn new(atoms: usize) -> Self {
        // Small molecules benefit from direct indexing; a protein has few short paths per atom.
        if atoms <= 64 {
            Self::Dense(Array2::default((atoms, atoms)))
        } else {
            Self::Sparse(HashMap::new())
        }
    }

    fn insert(&mut self, i: usize, j: usize, distance: BondDistances) {
        match self {
            Self::Dense(table) => {
                table[(i, j)] |= distance;
                table[(j, i)] |= distance;
            }
            Self::Sparse(table) => *table.entry((i.min(j), i.max(j))).or_default() |= distance,
        }
    }

    fn get(&self, i: usize, j: usize) -> BondDistances {
        match self {
            Self::Dense(table) => table[(i, j)],
            Self::Sparse(table) => table.get(&(i.min(j), i.max(j))).copied().unwrap_or_default(),
        }
    }
}

#[derive(Debug, Clone)]
pub(crate) struct OrderedTerms {
    pub bonds: Vec<Bond>,
    pub angles: Vec<Angle>,
    pub dihedrals: Vec<Dihedral>,
}

/// The basic building block for a topology. A `Bonding` contains data about
/// the connectivity (bonds, angles, dihedrals) between particles in a single
/// molecule.
#[derive(Debug, Clone)]
pub struct Bonding {
    /// All the bonds in the molecule.
    bonds: HashSet<Bond>,
    /// All the angles in the molecule. Rebuilt as needed from the bond list.
    angles: HashSet<Angle>,
    /// All the dihedral angles in the molecule. Rebuilt as needed from the
    /// bond list.
    dihedrals: HashSet<Dihedral>,
    ordered: OnceLock<OrderedTerms>,
    /// Short bond paths indexed relative to the start of this molecule.
    distances: LocalPaths,
    /// Range of atomic indexes in this molecule.
    range: Range<usize>,
}

impl Bonding {
    /// Create a new `Bonding` containing only the atom i
    pub fn new(i: usize) -> Bonding {
        Bonding {
            bonds: HashSet::new(),
            angles: HashSet::new(),
            dihedrals: HashSet::new(),
            ordered: OnceLock::new(),
            distances: LocalPaths::new(1),
            range: i..i + 1,
        }
    }

    pub(crate) fn from_bonds(size: usize, bonds: impl IntoIterator<Item = (usize, usize)>) -> Self {
        assert!(size > 0);
        let mut bonding = Bonding::new(0);
        bonding.range = 0..size;
        for (i, j) in bonds {
            assert!(i < size && j < size);
            let _ = bonding.bonds.insert(Bond::new(i, j));
        }
        bonding.rebuild();
        bonding
    }

    /// Get the number of atoms in the molecule
    pub fn size(&self) -> usize {
        self.range.len()
    }

    /// Get the first atom of this molecule
    pub fn start(&self) -> usize {
        self.range.start
    }

    /// Get the index of the first atom after this molecule
    pub fn end(&self) -> usize {
        self.range.end
    }

    /// Does this molecule contains the particle `i`
    pub fn contains(&self, i: usize) -> bool {
        self.range.start <= i && i < self.range.end
    }

    /// Hash the bonds in this molecule
    pub(crate) fn hash<H: Hasher + Sized>(&self, hasher: &mut H) {
        let mut bonds = self
            .bonds
            .iter()
            .map(|bond| Bond::new(bond.i() - self.start(), bond.j() - self.start()))
            .collect::<Vec<_>>();

        bonds.sort_unstable();
        for bond in &bonds {
            bond.i().hash(hasher);
            bond.j().hash(hasher);
        }
    }

    /// Rebuild the full list of angles and dihedral angles from the list of bonds
    fn rebuild(&mut self) {
        self.angles.clear();
        self.dihedrals.clear();
        let start = self.start();
        let mut neighbors = vec![Vec::new(); self.size()];
        for bond in &self.bonds {
            neighbors[bond.i() - start].push(bond.j());
            neighbors[bond.j() - start].push(bond.i());
        }
        for (center, adjacent) in neighbors.iter().enumerate() {
            for (index, &i) in adjacent.iter().enumerate() {
                for &k in &adjacent[..index] {
                    let _ = self.angles.insert(Angle::new(i, center + start, k));
                }
            }
        }
        for angle in &self.angles {
            let (i, j, k) = (angle.i(), angle.j(), angle.k());
            for &m in &neighbors[k - start] {
                if m != j {
                    let _ = self.dihedrals.insert(Dihedral::new(i, j, k, m));
                }
            }
            for &m in &neighbors[i - start] {
                // A triangular ring's closing bond already extended the k end.
                if m != j && m != k {
                    let _ = self.dihedrals.insert(Dihedral::new(m, i, j, k));
                }
            }
        }
        self.rebuild_connections();
    }

    /// Recompute the connectivity matrix from the bonds, angles and dihedrals
    /// in the system.
    fn rebuild_connections(&mut self) {
        self.ordered = OnceLock::new();
        self.distances = LocalPaths::new(self.size());
        let first = self.start();
        let distances = &mut self.distances;
        let mut add_distance_term = |i, j, term| distances.insert(i - first, j - first, term);

        for bond in &self.bonds {
            add_distance_term(bond.i(), bond.j(), BondDistances::ONE);
        }

        for angle in &self.angles {
            add_distance_term(angle.i(), angle.k(), BondDistances::TWO);
        }

        for dihedral in &self.dihedrals {
            add_distance_term(dihedral.i(), dihedral.m(), BondDistances::THREE);
        }
    }

    /// Merge this molecule with `other`. The first particle in `other` should
    /// be the particle just after the last one in `self`.
    pub fn merge_with(&mut self, other: Bonding) {
        assert_eq!(self.range.end, other.range.start);
        self.range.end = other.range.end;
        for bond in other.bonds {
            let _ = self.bonds.insert(bond);
        }

        // Get angles and dihedrals from the other molecule, there is no need to
        // rebuild these.
        for angle in other.angles {
            let _ = self.angles.insert(angle);
        }

        for dihedral in other.dihedrals {
            let _ = self.dihedrals.insert(dihedral);
        }

        self.rebuild_connections();
    }

    /// Translate all indexes in this molecule by `delta`.
    pub fn translate_by(&mut self, delta: isize) {
        self.ordered = OnceLock::new();
        if delta < 0 {
            // We should not create negative indexes
            assert!(delta.unsigned_abs() < self.start());
        }

        // The wrapping_add are necessary here, and produce the right result,
        // thanks to integer overflow and the conversion below.
        let delta = delta as usize;
        self.range.start = self.range.start.wrapping_add(delta);
        self.range.end = self.range.end.wrapping_add(delta);

        let mut new_bonds = HashSet::new();
        for bond in &self.bonds {
            let _ = new_bonds
                .insert(Bond::new(bond.i().wrapping_add(delta), bond.j().wrapping_add(delta)));
        }
        self.bonds = new_bonds;

        let mut new_angles = HashSet::new();
        for angle in &self.angles {
            let _ = new_angles.insert(Angle::new(
                angle.i().wrapping_add(delta),
                angle.j().wrapping_add(delta),
                angle.k().wrapping_add(delta),
            ));
        }
        self.angles = new_angles;

        let mut new_dihedrals = HashSet::new();
        for dihedral in &self.dihedrals {
            let _ = new_dihedrals.insert(Dihedral::new(
                dihedral.i().wrapping_add(delta),
                dihedral.j().wrapping_add(delta),
                dihedral.k().wrapping_add(delta),
                dihedral.m().wrapping_add(delta),
            ));
        }
        self.dihedrals = new_dihedrals;
    }

    /// Add a bond between the particles at indexes `i` and `j`. These particles
    /// are assumed to be in the molecule
    pub fn add_bond(&mut self, i: usize, j: usize) {
        assert!(self.contains(i));
        assert!(self.contains(j));
        assert_ne!(i, j);
        let _ = self.bonds.insert(Bond::new(i, j));
        self.rebuild();
    }

    /// Removes particle at index `i` and any associated bonds, angle or
    /// dihedral. This function also update the indexes for the
    /// bonds/angles/dihedral by remove 1 to all the values `> i`
    pub fn remove_particle(&mut self, i: usize) {
        assert!(self.contains(i));
        // Remove bonds containing the particle `i`
        let mut new_bonds = HashSet::new();
        for bond in self.bonds() {
            if bond.i() == i || bond.j() == i {
                continue;
            }

            let (mut bond_i, mut bond_j) = (bond.i(), bond.j());
            if bond_i > i {
                bond_i -= 1;
            }
            if bond_j > i {
                bond_j -= 1;
            }

            let _ = new_bonds.insert(Bond::new(bond_i, bond_j));
        }

        self.bonds = new_bonds;
        self.range.end -= 1;
        self.rebuild();
    }

    /// Floating-point sums must visit the same terms after rebuilding a topology in a new process.
    pub(crate) fn ordered_terms(&self) -> &OrderedTerms {
        self.ordered.get_or_init(|| {
            let mut bonds: Vec<_> = self.bonds.iter().copied().collect();
            let mut angles: Vec<_> = self.angles.iter().copied().collect();
            let mut dihedrals: Vec<_> = self.dihedrals.iter().copied().collect();
            bonds.sort_unstable();
            angles.sort_unstable_by_key(|a| (a.i(), a.j(), a.k()));
            dihedrals.sort_unstable_by_key(|d| (d.i(), d.j(), d.k(), d.m()));
            OrderedTerms {
                bonds,
                angles,
                dihedrals,
            }
        })
    }

    /// Get the internal list of bonds
    pub fn bonds(&self) -> &HashSet<Bond> {
        &self.bonds
    }

    /// Get the internal list of angles
    pub fn angles(&self) -> &HashSet<Angle> {
        &self.angles
    }

    /// Get the internal list of dihedrals
    pub fn dihedrals(&self) -> &HashSet<Dihedral> {
        &self.dihedrals
    }

    /// Get the all the possible bond paths the particles `i` and `j` in this molecule
    pub fn bond_distances(&self, i: usize, j: usize) -> BondDistances {
        assert!(self.contains(i) && self.contains(j));
        self.distances.get(i - self.start(), j - self.start())
    }

    /// Get the indexes of the particles in this molecule. All atoms in the
    /// returned range are inside this molecule.
    pub fn indexes(&self) -> Range<usize> {
        self.range.clone()
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::{Angle, Bond, BondDistances, Dihedral};

    #[test]
    fn ordered_terms_follow_topology_edits() {
        let mut mol = Bonding::from_bonds(4, [(2, 3), (0, 1), (1, 2)]);
        assert_eq!(mol.ordered_terms().bonds, [Bond::new(0, 1), Bond::new(1, 2), Bond::new(2, 3)]);
        assert_eq!(mol.ordered_terms().angles, [Angle::new(0, 1, 2), Angle::new(1, 2, 3)]);
        assert_eq!(mol.ordered_terms().dihedrals, [Dihedral::new(0, 1, 2, 3)]);
        mol.translate_by(2);
        assert_eq!(mol.ordered_terms().dihedrals, [Dihedral::new(2, 3, 4, 5)]);
        mol.remove_particle(5);
        assert!(mol.ordered_terms().dihedrals.is_empty());
        mol.merge_with(Bonding::new(5));
        mol.add_bond(4, 5);
        assert_eq!(mol.ordered_terms().dihedrals, [Dihedral::new(2, 3, 4, 5)]);
    }

    #[test]
    fn translate_by() {
        let mut bonding = Bonding::new(0);
        for i in 1..4 {
            bonding.merge_with(Bonding::new(i));
        }
        bonding.add_bond(0, 1);
        bonding.add_bond(1, 2);
        bonding.add_bond(2, 3);

        assert_eq!(bonding.start(), 0);
        assert_eq!(bonding.end(), 4);
        assert!(bonding.bonds().contains(&Bond::new(2, 3)));
        assert!(bonding.angles().contains(&Angle::new(1, 2, 3)));
        assert!(bonding.dihedrals().contains(&Dihedral::new(0, 1, 2, 3)));

        bonding.translate_by(5);
        assert_eq!(bonding.start(), 5);
        assert_eq!(bonding.end(), 9);
        assert!(bonding.bonds().contains(&Bond::new(7, 8)));
        assert!(bonding.angles().contains(&Angle::new(6, 7, 8)));
        assert!(bonding.dihedrals().contains(&Dihedral::new(5, 6, 7, 8)));

        bonding.translate_by(-3);
        assert_eq!(bonding.start(), 2);
        assert_eq!(bonding.end(), 6);
        assert!(bonding.bonds().contains(&Bond::new(4, 5)));
        assert!(bonding.angles().contains(&Angle::new(3, 4, 5)));
        assert!(bonding.dihedrals().contains(&Dihedral::new(2, 3, 4, 5)));
    }

    #[test]
    fn bonding() {
        // Create ethane like this
        //       H    H               4    5
        //       |    |               |    |
        //   H - C -- C - H       3 - 0 -- 1 - 6
        //       |    |               |    |
        //       H    H               2    7
        let mut bonding = Bonding::new(0);

        for i in 1..8 {
            bonding.merge_with(Bonding::new(i));
        }

        bonding.add_bond(0, 1);
        bonding.add_bond(0, 2);
        bonding.add_bond(0, 3);
        bonding.add_bond(0, 4);
        bonding.add_bond(1, 5);
        bonding.add_bond(1, 6);
        bonding.add_bond(1, 7);

        assert_eq!(bonding.start(), 0);
        assert_eq!(bonding.end(), 8);

        assert_eq!(bonding.size(), 8);

        let bonds = vec![
            Bond::new(0, 1),
            Bond::new(0, 2),
            Bond::new(0, 3),
            Bond::new(0, 4),
            Bond::new(1, 5),
            Bond::new(1, 6),
            Bond::new(1, 7),
        ];

        assert_eq!(bonding.bonds().len(), bonds.len());
        for bond in &bonds {
            assert!(bonding.bonds().contains(bond));
        }

        let angles = vec![
            Angle::new(0, 1, 5),
            Angle::new(0, 1, 6),
            Angle::new(0, 1, 7),
            Angle::new(1, 0, 2),
            Angle::new(1, 0, 3),
            Angle::new(1, 0, 4),
            Angle::new(2, 0, 3),
            Angle::new(3, 0, 4),
            Angle::new(2, 0, 4),
            Angle::new(5, 1, 6),
            Angle::new(6, 1, 7),
            Angle::new(5, 1, 7),
        ];

        assert_eq!(bonding.angles().len(), angles.len());
        for angle in &angles {
            assert!(bonding.angles().contains(angle));
        }

        let dihedrals = vec![
            Dihedral::new(2, 0, 1, 5),
            Dihedral::new(2, 0, 1, 6),
            Dihedral::new(2, 0, 1, 7),
            Dihedral::new(3, 0, 1, 5),
            Dihedral::new(3, 0, 1, 6),
            Dihedral::new(3, 0, 1, 7),
            Dihedral::new(4, 0, 1, 5),
            Dihedral::new(4, 0, 1, 6),
            Dihedral::new(4, 0, 1, 7),
        ];

        assert_eq!(bonding.dihedrals().len(), dihedrals.len());
        for dihedral in &dihedrals {
            assert!(bonding.dihedrals().contains(dihedral));
        }

        assert!(bonding.bond_distances(0, 1).contains(BondDistances::ONE));
        assert!(bonding.bond_distances(1, 0).contains(BondDistances::ONE));

        assert!(bonding.bond_distances(0, 7).contains(BondDistances::TWO));
        assert!(bonding.bond_distances(7, 0).contains(BondDistances::TWO));

        assert!(bonding.bond_distances(3, 5).contains(BondDistances::THREE));
        assert!(bonding.bond_distances(5, 3).contains(BondDistances::THREE));

        bonding.remove_particle(6);
        assert_eq!(bonding.bonds().len(), 6);
        assert_eq!(bonding.angles().len(), 9);
        assert_eq!(bonding.dihedrals().len(), 6);
    }

    #[test]
    fn cyclic() {
        //   0 -- 1
        //   |    |
        //   3 -- 2
        let mut bonding = Bonding::new(0);

        for i in 1..4 {
            bonding.merge_with(Bonding::new(i));
        }
        bonding.add_bond(0, 1);
        bonding.add_bond(1, 2);
        bonding.add_bond(2, 3);
        bonding.add_bond(3, 0);

        assert!(bonding.bond_distances(0, 3).contains(BondDistances::ONE));
        assert!(bonding.bond_distances(0, 3).contains(BondDistances::THREE));

        assert!(bonding.angles.contains(&Angle::new(0, 3, 2)));
        assert!(bonding.angles.contains(&Angle::new(0, 1, 2)));
    }

    #[test]
    fn bulk_ring_paths_and_sparse_translation() {
        // A four-membered ring, a three-membered ring, a branch and isolated particles.
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (1, 4),
            (4, 2),
            (2, 5),
            (2, 5),
        ];
        for size in [6, 65, 10_000] {
            let mut graph = Bonding::from_bonds(size, edges);
            assert_eq!(graph.bonds().len(), 7);
            assert!(graph.angles().contains(&Angle::new(3, 2, 5)));
            assert!(graph.dihedrals().contains(&Dihedral::new(0, 3, 2, 5)));
            assert!(graph.dihedrals().contains(&Dihedral::new(1, 2, 4, 1)));
            graph.translate_by(20);
            let paths = graph.bond_distances(21, 22);
            assert!(paths.contains(BondDistances::ONE | BondDistances::TWO | BondDistances::THREE));
            assert_eq!(paths.bits(), graph.bond_distances(22, 21).bits());
            if size > 6 {
                assert_eq!(graph.bond_distances(20, size + 19).bits(), BondDistances::FAR.bits());
            }
        }
    }

    #[test]
    fn remove_particle() {
        let mut bonding = Bonding::new(0);
        for i in 1..4 {
            bonding.merge_with(Bonding::new(i));
        }

        assert_eq!(bonding.bonds().len(), 0);
        assert_eq!(bonding.size(), 4);

        bonding.add_bond(0, 1);
        bonding.add_bond(2, 3);
        assert_eq!(bonding.bonds().len(), 2);
        assert_eq!(bonding.size(), 4);

        bonding.remove_particle(1);
        assert_eq!(bonding.bonds().len(), 1);
        assert_eq!(bonding.size(), 3);

        bonding.merge_with(Bonding::new(3));
        assert_eq!(bonding.bonds().len(), 1);
        assert_eq!(bonding.size(), 4);
    }
}
