// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! The `Interactions` type for storing particles types to potentials
//! associations.

use std::cmp::{max, min};
use std::collections::BTreeMap;
use std::f64;

use log::warn;

use crate::ParticleKind;
use crate::{AnglePotential, BondPotential, DihedralPotential, PairInteraction};
use crate::{CoulombicPotential, GlobalPotential};

pub type PairKind = (ParticleKind, ParticleKind);
pub type BondKind = (ParticleKind, ParticleKind);
pub type AngleKind = (ParticleKind, ParticleKind, ParticleKind);
pub type DihedralKind = (ParticleKind, ParticleKind, ParticleKind, ParticleKind);

/// Normalize pair indexes to get a canonical representation
#[inline]
fn normalize_pair((i, j): PairKind) -> PairKind {
    if i < j {
        (i, j)
    } else {
        (j, i)
    }
}

/// Normalize angle indexes to get a canonical representation
#[inline]
fn normalize_angle((i, j, k): AngleKind) -> AngleKind {
    if i < k {
        (i, j, k)
    } else {
        (k, j, i)
    }
}

/// Normalize dihedral indexes to get a canonical representation
#[inline]
fn normalize_dihedral((i, j, k, m): DihedralKind) -> DihedralKind {
    match (max(i, j), max(k, m)) {
        (ij, km) if ij == km => {
            if min(i, j) < min(k, m) {
                (i, j, k, m)
            } else {
                (m, k, j, i)
            }
        }
        (ij, km) if ij < km => (i, j, k, m),
        (_, _) => (m, k, j, i),
    }
}

/// The `Interaction` type hold all data about the potentials in the system.
///
/// Its main role is to store and provide access
#[derive(Clone)]
pub struct Interactions {
    /// Coulombic potential solver
    pub coulomb: Option<Box<dyn CoulombicPotential>>,
    /// Global potentials
    pub globals: Vec<Box<dyn GlobalPotential>>,
    /// Pair potentials
    pairs: BTreeMap<PairKind, PairInteraction>,
    /// Bond potentials
    bonds: BTreeMap<BondKind, Box<dyn BondPotential>>,
    /// Angle potentials
    angles: BTreeMap<AngleKind, Box<dyn AnglePotential>>,
    /// Dihedral angles potentials
    dihedrals: BTreeMap<DihedralKind, Box<dyn DihedralPotential>>,
    /// Bond potentials addressed by atom index, in canonical `(min, max)` order.
    indexed_bonds: BTreeMap<(usize, usize), Box<dyn BondPotential>>,
    /// Angle potentials addressed by the canonical angle atom order.
    indexed_angles: BTreeMap<(usize, usize, usize), Box<dyn AnglePotential>>,
    /// Proper-dihedral potentials addressed by the canonical dihedral atom order.
    indexed_dihedrals: BTreeMap<(usize, usize, usize, usize), Box<dyn DihedralPotential>>,
    /// Improper dihedrals. These are not part of the bond graph, so they do
    /// not create a 1–4 topological distance.
    impropers: Vec<ExplicitDihedral>,
    /// Per-pair Lennard-Jones factor. `0` excludes the pair. Absent pairs use
    /// the pair-potential restriction.
    lj_scales: BTreeMap<(usize, usize), f64>,
    /// Fast per-atom membership mask for `lj_scales` to skip BTreeMap probes on
    /// unscaled pairs (99.9%+ of pairs in solvated systems).
    lj_scale_mask: Vec<bool>,
    /// Dense O(1) lookup table for `pairs` indexed by `(kind_i * pair_table_stride + kind_j)`.
    pair_table: Vec<Option<PairInteraction>>,
    pair_table_stride: usize,
    /// Association particles names to particle kinds
    kinds: BTreeMap<String, ParticleKind>,
}

/// An improper dihedral evaluated in a fixed atom order.
///
/// The potential's angle convention is `(i, j, k, m)`. Reversing that order
/// is the caller's responsibility.
#[derive(Clone)]
pub struct ExplicitDihedral {
    /// First atom.
    pub i: usize,
    /// Second atom.
    pub j: usize,
    /// Third atom.
    pub k: usize,
    /// Fourth atom.
    pub m: usize,
    /// Potential evaluated at the dihedral angle of `(i, j, k, m)`.
    pub potential: Box<dyn DihedralPotential>,
}

impl Interactions {
    /// Create a new empty `Interactions`
    pub fn new() -> Interactions {
        Interactions {
            coulomb: None,
            globals: Vec::new(),
            pairs: BTreeMap::new(),
            bonds: BTreeMap::new(),
            angles: BTreeMap::new(),
            dihedrals: BTreeMap::new(),
            indexed_bonds: BTreeMap::new(),
            indexed_angles: BTreeMap::new(),
            indexed_dihedrals: BTreeMap::new(),
            impropers: Vec::new(),
            lj_scales: BTreeMap::new(),
            lj_scale_mask: Vec::new(),
            pair_table: Vec::new(),
            pair_table_stride: 0,
            kinds: BTreeMap::new(),
        }
    }

    fn rebuild_pair_table(&mut self) {
        let stride = self.kinds.len();
        self.pair_table_stride = stride;
        self.pair_table = vec![None; stride * stride];
        for (&(a, b), pot) in &self.pairs {
            let ia = a.0 as usize;
            let ib = b.0 as usize;
            if ia < stride && ib < stride {
                self.pair_table[ia * stride + ib] = Some(pot.clone());
                self.pair_table[ib * stride + ia] = Some(pot.clone());
            }
        }
    }

    /// Get the existing kind associated with `name` or create a new one
    pub(crate) fn get_kind(&mut self, name: &str) -> ParticleKind {
        if let Some(&kind) = self.kinds.get(name) {
            kind
        } else {
            let kind = ParticleKind(self.kinds.len() as u32);
            let _ = self.kinds.insert(String::from(name), kind);
            kind
        }
    }

    /// Set the pair interaction `potential` for atoms with types `i` and `j`
    pub fn set_pair(&mut self, (i, j): (&str, &str), potential: PairInteraction) {
        let kind = normalize_pair((self.get_kind(i), self.get_kind(j)));
        if self.pairs.insert(kind, potential).is_some() {
            warn!("replaced pair potential for ({i}, {j})");
        }
        self.rebuild_pair_table();
    }

    /// Set the bond interaction `potential` for atoms with types `i` and `j`
    pub fn set_bond(&mut self, (i, j): (&str, &str), potential: Box<dyn BondPotential>) {
        let kind = normalize_pair((self.get_kind(i), self.get_kind(j)));
        if self.bonds.insert(kind, potential).is_some() {
            warn!("replaced bond potential for ({i}, {j})");
        }
    }

    /// Set the angle interaction `potential` for atoms with types `i`, `j`, and `k`
    pub fn set_angle(&mut self, (i, j, k): (&str, &str, &str), potential: Box<dyn AnglePotential>) {
        let kind = normalize_angle((self.get_kind(i), self.get_kind(j), self.get_kind(k)));
        if self.angles.insert(kind, potential).is_some() {
            warn!("replaced angle potential for ({i}, {j}, {k})");
        }
    }

    /// Set the dihedral angle interaction `potential` for atoms with types
    /// `i`, `j`, `k`, and `m`.
    pub fn set_dihedral(
        &mut self,
        (i, j, k, m): (&str, &str, &str, &str),
        potential: Box<dyn DihedralPotential>,
    ) {
        let kind = (self.get_kind(i), self.get_kind(j), self.get_kind(k), self.get_kind(m));
        let kind = normalize_dihedral(kind);
        if self.dihedrals.insert(kind, potential).is_some() {
            warn!("replaced dihedral angle potential for ({i}, {j}, {k}, {m})");
        }
    }

    /// Set the bond potential for the atom pair `(i, j)`.
    ///
    /// The pair is stored in canonical order. This potential is used instead
    /// of the atom-type bond potential.
    pub fn set_indexed_bond(&mut self, i: usize, j: usize, potential: Box<dyn BondPotential>) {
        let key = if i < j { (i, j) } else { (j, i) };
        let _ = self.indexed_bonds.insert(key, potential);
    }

    /// Set the angle potential for atoms `(i, j, k)`, with `j` the central atom.
    ///
    /// The key uses the same end-atom order as [`crate::Angle::new`].
    pub fn set_indexed_angle(
        &mut self,
        i: usize,
        j: usize,
        k: usize,
        potential: Box<dyn AnglePotential>,
    ) {
        let (i, k) = if i < k { (i, k) } else { (k, i) };
        let _ = self.indexed_angles.insert((i, j, k), potential);
    }

    /// Set the proper-dihedral potential evaluated at the canonical atom order
    /// of `(i, j, k, m)`.
    ///
    /// Canonical order is [`crate::Dihedral::new`]. Gumol's dihedral angle is
    /// the same for that order and its reverse, so torsion phases are not
    /// changed when the atoms are stored in canonical order.
    pub fn set_indexed_dihedral(
        &mut self,
        i: usize,
        j: usize,
        k: usize,
        m: usize,
        potential: Box<dyn DihedralPotential>,
    ) {
        let _ = self.indexed_dihedrals.insert((i, j, k, m), potential);
    }

    /// Append an improper dihedral. It is not inserted into the bond graph.
    pub fn add_improper(&mut self, improper: ExplicitDihedral) {
        self.impropers.push(improper);
    }

    /// Record a Lennard-Jones scale for the unordered pair `(i, j)`.
    pub fn set_lj_scale(&mut self, i: usize, j: usize, scale: f64) {
        let key = if i < j { (i, j) } else { (j, i) };
        let _ = self.lj_scales.insert(key, scale);
        let needed = key.1 + 1;
        if self.lj_scale_mask.len() < needed {
            self.lj_scale_mask.resize(needed, false);
        }
        self.lj_scale_mask[key.0] = true;
        self.lj_scale_mask[key.1] = true;
    }
}

impl Interactions {
    /// Get the pair interactions corresponding to the `pair`, if any exists.
    #[inline]
    pub fn pair(&self, pair: PairKind) -> Option<&PairInteraction> {
        let ia = pair.0 .0 as usize;
        let ib = pair.1 .0 as usize;
        if ia < self.pair_table_stride && ib < self.pair_table_stride {
            return self.pair_table[ia * self.pair_table_stride + ib].as_ref();
        }
        let kind = normalize_pair(pair);
        self.pairs.get(&kind)
    }

    /// Get the bond interactions corresponding to the `bond`, if any exists.
    pub fn bond(&self, bond: BondKind) -> Option<&dyn BondPotential> {
        let kind = normalize_pair(bond);
        self.bonds.get(&kind).map(|potential| &**potential)
    }

    /// Get the angle interactions corresponding to the `angle`, if any exists.
    pub fn angle(&self, angle: AngleKind) -> Option<&dyn AnglePotential> {
        let kind = normalize_angle(angle);
        self.angles.get(&kind).map(|potential| &**potential)
    }

    /// Get the dihedral interactions corresponding to the `dihedral`, if any exists.
    pub fn dihedral(&self, dihedral: DihedralKind) -> Option<&dyn DihedralPotential> {
        let kind = normalize_dihedral(dihedral);
        self.dihedrals.get(&kind).map(|potential| &**potential)
    }

    /// Bond potential stored for the atom indexes `(i, j)`, if any.
    pub fn indexed_bond(&self, i: usize, j: usize) -> Option<&dyn BondPotential> {
        let key = if i < j { (i, j) } else { (j, i) };
        self.indexed_bonds.get(&key).map(|potential| &**potential)
    }

    /// Angle potential stored for the canonical atom indexes, if any.
    pub fn indexed_angle(&self, i: usize, j: usize, k: usize) -> Option<&dyn AnglePotential> {
        let (i, k) = if i < k { (i, k) } else { (k, i) };
        self.indexed_angles.get(&(i, j, k)).map(|potential| &**potential)
    }

    /// Proper-dihedral potential stored for the exact atom order `(i, j, k, m)`.
    pub fn indexed_dihedral(
        &self,
        i: usize,
        j: usize,
        k: usize,
        m: usize,
    ) -> Option<&dyn DihedralPotential> {
        self.indexed_dihedrals.get(&(i, j, k, m)).map(|potential| &**potential)
    }

    /// Improper dihedrals in insertion order.
    pub fn impropers(&self) -> &[ExplicitDihedral] {
        &self.impropers
    }

    /// Lennard-Jones scale recorded for the unordered pair, if any.
    #[inline]
    pub fn lj_scale(&self, i: usize, j: usize) -> Option<f64> {
        if i >= self.lj_scale_mask.len()
            || j >= self.lj_scale_mask.len()
            || !(self.lj_scale_mask[i] && self.lj_scale_mask[j])
        {
            return None;
        }
        let key = if i < j { (i, j) } else { (j, i) };
        self.lj_scales.get(&key).copied()
    }

    /// Atom-index pairs with an explicit Lennard-Jones scale.
    pub fn lj_scale_pairs(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.lj_scales.keys().copied()
    }

    /// Largest configured pair cutoff, or zero when there are no pair interactions.
    pub(crate) fn maximum_pair_cutoff(&self) -> f64 {
        self.pairs.values().map(|p| p.cutoff()).fold(0.0, f64::max)
    }

    /// Get maximum cutoff from `coulomb`, `pairs` and `global` interactons.
    pub fn maximum_cutoff(&self) -> Option<f64> {
        // Coulomb potential, return cutoff
        let coulomb_cutoff = match self.coulomb {
            Some(ref coulomb) => coulomb.cutoff().unwrap_or(f64::NAN),
            None => f64::NAN,
        };

        // Go through global interactions, return maximum cutoff
        let global_cutoff = self.globals.iter().filter_map(|i| i.cutoff()).fold(f64::NAN, f64::max);

        let mut maximum_cutoff = f64::max(global_cutoff, coulomb_cutoff);

        // Pair interactions, return maximum cutoff
        let pairs_cutoff = self.pairs.values().map(|pair| pair.cutoff()).fold(f64::NAN, f64::max);

        maximum_cutoff = f64::max(maximum_cutoff, pairs_cutoff);
        if maximum_cutoff.is_nan() {
            None
        } else {
            Some(maximum_cutoff)
        }
    }
}

#[cfg(test)]
mod test {
    use super::*;

    use crate::ParticleKind as Kind;
    use crate::{NullPotential, PairInteraction, Wolf};

    #[test]
    fn normalizing_pairs() {
        assert_eq!(normalize_pair((Kind(0), Kind(1))), normalize_pair((Kind(1), Kind(0))));
        assert_eq!(normalize_pair((Kind(125), Kind(0))), normalize_pair((Kind(0), Kind(125))));

        assert_eq!(normalize_pair((Kind(0), Kind(1))), (Kind(0), Kind(1)));
        assert_eq!(normalize_pair((Kind(125), Kind(0))), (Kind(0), Kind(125)));
    }

    #[test]
    fn normalizing_angles() {
        // Checking that equivalent angles are normalized to the same tuple
        assert_eq!(
            normalize_angle((Kind(1), Kind(0), Kind(2))),
            normalize_angle((Kind(2), Kind(0), Kind(1)))
        );
        assert_eq!(
            normalize_angle((Kind(15), Kind(4), Kind(8))),
            normalize_angle((Kind(8), Kind(4), Kind(15)))
        );
        assert_eq!(
            normalize_angle((Kind(0), Kind(0), Kind(1))),
            normalize_angle((Kind(1), Kind(0), Kind(0)))
        );
        assert_eq!(
            normalize_angle((Kind(10), Kind(10), Kind(1))),
            normalize_angle((Kind(1), Kind(10), Kind(10)))
        );

        // Checking the actual normalized value
        assert_eq!(normalize_angle((Kind(1), Kind(0), Kind(2))), (Kind(1), Kind(0), Kind(2)));
        assert_eq!(normalize_angle((Kind(15), Kind(4), Kind(8))), (Kind(8), Kind(4), Kind(15)));
        assert_eq!(normalize_angle((Kind(0), Kind(0), Kind(1))), (Kind(0), Kind(0), Kind(1)));
        assert_eq!(normalize_angle((Kind(10), Kind(10), Kind(1))), (Kind(1), Kind(10), Kind(10)));
    }

    #[test]
    fn normalizing_dihedrals() {
        // Checking that equivalent dihedrals are normalized to the same tuple
        assert_eq!(
            normalize_dihedral((Kind(1), Kind(0), Kind(2), Kind(3))),
            normalize_dihedral((Kind(3), Kind(2), Kind(0), Kind(1)))
        );
        assert_eq!(
            normalize_dihedral((Kind(10), Kind(8), Kind(2), Kind(3))),
            normalize_dihedral((Kind(3), Kind(2), Kind(8), Kind(10)))
        );
        assert_eq!(
            normalize_dihedral((Kind(0), Kind(0), Kind(2), Kind(3))),
            normalize_dihedral((Kind(3), Kind(2), Kind(0), Kind(0)))
        );
        assert_eq!(
            normalize_dihedral((Kind(1), Kind(5), Kind(0), Kind(0))),
            normalize_dihedral((Kind(0), Kind(0), Kind(5), Kind(1)))
        );
        assert_eq!(
            normalize_dihedral((Kind(10), Kind(10), Kind(2), Kind(3))),
            normalize_dihedral((Kind(3), Kind(2), Kind(10), Kind(10)))
        );
        assert_eq!(
            normalize_dihedral((Kind(1), Kind(5), Kind(10), Kind(10))),
            normalize_dihedral((Kind(10), Kind(10), Kind(5), Kind(1)))
        );
        assert_eq!(
            normalize_dihedral((Kind(0), Kind(0), Kind(0), Kind(3))),
            normalize_dihedral((Kind(3), Kind(0), Kind(0), Kind(0)))
        );
        assert_eq!(
            normalize_dihedral((Kind(1), Kind(5), Kind(5), Kind(5))),
            normalize_dihedral((Kind(5), Kind(5), Kind(5), Kind(1)))
        );
        assert_eq!(
            normalize_dihedral((Kind(0), Kind(0), Kind(3), Kind(0))),
            normalize_dihedral((Kind(0), Kind(3), Kind(0), Kind(0)))
        );
        assert_eq!(
            normalize_dihedral((Kind(5), Kind(1), Kind(5), Kind(5))),
            normalize_dihedral((Kind(5), Kind(5), Kind(1), Kind(5)))
        );

        // Checking the actual normalized value
        assert_eq!(
            normalize_dihedral((Kind(1), Kind(0), Kind(2), Kind(3))),
            (Kind(1), Kind(0), Kind(2), Kind(3))
        );
        assert_eq!(
            normalize_dihedral((Kind(10), Kind(8), Kind(2), Kind(3))),
            (Kind(3), Kind(2), Kind(8), Kind(10))
        );
        assert_eq!(
            normalize_dihedral((Kind(0), Kind(0), Kind(2), Kind(3))),
            (Kind(0), Kind(0), Kind(2), Kind(3))
        );
        assert_eq!(
            normalize_dihedral((Kind(1), Kind(5), Kind(0), Kind(0))),
            (Kind(0), Kind(0), Kind(5), Kind(1))
        );
        assert_eq!(
            normalize_dihedral((Kind(10), Kind(10), Kind(2), Kind(3))),
            (Kind(3), Kind(2), Kind(10), Kind(10))
        );
        assert_eq!(
            normalize_dihedral((Kind(1), Kind(5), Kind(10), Kind(10))),
            (Kind(1), Kind(5), Kind(10), Kind(10))
        );
        assert_eq!(
            normalize_dihedral((Kind(0), Kind(0), Kind(0), Kind(3))),
            (Kind(0), Kind(0), Kind(0), Kind(3))
        );
        assert_eq!(
            normalize_dihedral((Kind(1), Kind(5), Kind(5), Kind(5))),
            (Kind(1), Kind(5), Kind(5), Kind(5))
        );
        assert_eq!(
            normalize_dihedral((Kind(0), Kind(0), Kind(3), Kind(0))),
            (Kind(0), Kind(0), Kind(3), Kind(0))
        );
        assert_eq!(
            normalize_dihedral((Kind(5), Kind(1), Kind(5), Kind(5))),
            (Kind(5), Kind(1), Kind(5), Kind(5))
        );
    }

    #[test]
    fn pairs() {
        let mut interactions = Interactions::new();
        let pair = PairInteraction::new(Box::new(NullPotential), 0.0);
        interactions.set_pair(("A", "B"), pair.clone());
        assert!(interactions.pair((Kind(0), Kind(1))).is_some());
        assert!(interactions.pair((Kind(1), Kind(0))).is_some());

        assert!(interactions.pair((Kind(0), Kind(0))).is_none());
        interactions.set_pair(("A", "A"), pair);
        assert!(interactions.pair((Kind(0), Kind(0))).is_some());

        // 'out of bounds' kinds
        assert!(interactions.pair((Kind(55), Kind(55))).is_none());
    }

    #[test]
    fn bonds() {
        let mut interactions = Interactions::new();

        interactions.set_bond(("A", "B"), Box::new(NullPotential));
        assert!(interactions.bond((Kind(0), Kind(1))).is_some());
        assert!(interactions.bond((Kind(1), Kind(0))).is_some());

        assert!(interactions.bond((Kind(0), Kind(0))).is_none());
        interactions.set_bond(("A", "A"), Box::new(NullPotential));
        assert!(interactions.bond((Kind(0), Kind(0))).is_some());

        // 'out of bounds' kinds
        assert!(interactions.bond((Kind(55), Kind(55))).is_none());
    }

    #[test]
    fn angles() {
        let mut interactions = Interactions::new();

        interactions.set_angle(("A", "B", "C"), Box::new(NullPotential));
        assert!(interactions.angle((Kind(0), Kind(1), Kind(2))).is_some());
        assert!(interactions.angle((Kind(2), Kind(1), Kind(0))).is_some());

        assert!(interactions.angle((Kind(2), Kind(2), Kind(1))).is_none());
        interactions.set_angle(("C", "C", "B"), Box::new(NullPotential));
        assert!(interactions.angle((Kind(2), Kind(2), Kind(1))).is_some());
        assert!(interactions.angle((Kind(1), Kind(2), Kind(2))).is_some());

        assert!(interactions.angle((Kind(3), Kind(3), Kind(3))).is_none());
        interactions.set_angle(("D", "D", "D"), Box::new(NullPotential));
        assert!(interactions.angle((Kind(3), Kind(3), Kind(3))).is_some());

        // 'out of bounds' kinds
        assert!(interactions.angle((Kind(55), Kind(55), Kind(55))).is_none());
    }

    #[test]
    fn dihedrals() {
        let mut interactions = Interactions::new();

        interactions.set_dihedral(("A", "B", "C", "D"), Box::new(NullPotential));
        assert!(interactions.dihedral((Kind(0), Kind(1), Kind(2), Kind(3))).is_some());
        assert!(interactions.dihedral((Kind(3), Kind(2), Kind(1), Kind(0))).is_some());

        assert!(interactions.dihedral((Kind(0), Kind(0), Kind(1), Kind(2))).is_none());
        interactions.set_dihedral(("A", "A", "B", "C"), Box::new(NullPotential));
        assert!(interactions.dihedral((Kind(0), Kind(0), Kind(1), Kind(2))).is_some());
        assert!(interactions.dihedral((Kind(2), Kind(1), Kind(0), Kind(0))).is_some());

        interactions.set_dihedral(("A", "A", "B", "A"), Box::new(NullPotential));
        assert!(interactions.dihedral((Kind(0), Kind(0), Kind(1), Kind(0))).is_some());
        assert!(interactions.dihedral((Kind(0), Kind(1), Kind(0), Kind(0))).is_some());

        assert!(interactions.dihedral((Kind(4), Kind(4), Kind(4), Kind(4))).is_none());
        interactions.set_dihedral(("E", "E", "E", "E"), Box::new(NullPotential));
        assert!(interactions.dihedral((Kind(4), Kind(4), Kind(4), Kind(4))).is_some());

        // 'out of bounds' kinds
        assert!(interactions.dihedral((Kind(55), Kind(55), Kind(55), Kind(55))).is_none());
    }

    #[test]
    fn test_maximum_cutoff() {
        let mut interactions = Interactions::new();
        // No cutoff
        assert_eq!(interactions.maximum_cutoff(), None);

        // Only pairs
        let pair = PairInteraction::new(Box::new(NullPotential), 10.0);
        interactions.set_pair(("A", "B"), pair.clone());
        assert_eq!(interactions.maximum_cutoff(), Some(10.0));

        // Only globals
        let mut interactions = Interactions::new();
        interactions.globals.push(Box::new(Wolf::new(1.0)));
        assert_eq!(interactions.maximum_cutoff(), Some(1.0));

        interactions.globals.push(Box::new(Wolf::new(5.0)));
        assert_eq!(interactions.maximum_cutoff(), Some(5.0));

        // Only coulomb
        let mut interactions = Interactions::new();
        interactions.coulomb = Some(Box::new(Wolf::new(1.0)));
        assert_eq!(interactions.maximum_cutoff(), Some(1.0));

        // All potentials
        interactions.set_pair(("A", "B"), pair);
        assert_eq!(interactions.maximum_cutoff(), Some(10.0));
        interactions.globals.push(Box::new(Wolf::new(15.0)));
        assert_eq!(interactions.maximum_cutoff(), Some(15.0));
        interactions.globals.push(Box::new(Wolf::new(1.0)));
        assert_eq!(interactions.maximum_cutoff(), Some(15.0));
    }
}
