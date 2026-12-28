// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use std::f64::consts::{FRAC_2_SQRT_PI, PI};
use std::sync::RwLock;

use rayon::prelude::*;

use crate::consts::FOUR_PI_EPSILON_0;
use crate::math::erfc;
use crate::sys::NeighborList;
use crate::utils::ThreadLocalVec;
use crate::Configuration;
use crate::PairRestriction;
use crate::{Matrix3, Vector3D};

use super::{CoulombicPotential, GlobalCache, GlobalPotential};

/// Below this charged-atom count, Wolf uses the direct O(N²) path because
/// neighbor-list construction cost dominates.
const WOLF_CELL_LIST_THRESHOLD: usize = 2000;

/// Wolf summation for coulombic interactions.
///
/// This is a fast, direct, pairwise summation for coulombic potential
/// [Wolf1999].
///
/// # Examples
///
/// ```
/// # use gumol_core::sys::{Particle, Molecule, UnitCell, System};
/// # use gumol_core::energy::Wolf;
/// # use gumol_core::types::Vector3D;
///
/// // A relatively large cutoff is needed for Wolf summation
/// let wolf = Wolf::new(12.0);
///
/// // Setup a system containing a NaCl pair
/// let mut system = System::with_cell(UnitCell::cubic(30.0));
///
/// let mut na = Particle::new("Na");
/// na.charge = 1.0;
/// na.position = Vector3D::new(0.0, 0.0, 0.0);
///
/// let mut cl = Particle::new("Cl");
/// cl.charge = -1.0;
/// cl.position = Vector3D::new(2.0, 0.0, 0.0);
///
/// system.add_molecule(Molecule::new(na));
/// system.add_molecule(Molecule::new(cl));
///
/// // Use Wolf summation for electrostatic interactions
/// system.set_coulomb_potential(Box::new(wolf));
///
/// assert_eq!(system.potential_energy(), -0.0729290269539354);
/// ```
///
/// [Wolf1999]: Wolf, D. et al. J. Chem. Phys. 110, 8254 (1999).
pub struct Wolf {
    /// Splitting parameter
    alpha: f64,
    /// Cutoff radius in real space
    cutoff: f64,
    /// Energy constant for wolf computation
    energy_constant: f64,
    /// Force constant for wolf computation
    force_constant: f64,
    /// Restriction scheme
    restriction: PairRestriction,
    /// Cached neighbor list for real-space summation on large systems
    neighbor_list: RwLock<Option<NeighborList>>,
}

impl Clone for Wolf {
    fn clone(&self) -> Wolf {
        let cloned_nl =
            self.neighbor_list.read().expect("Wolf neighbor list lock is poisoned").clone();
        Wolf {
            alpha: self.alpha,
            cutoff: self.cutoff,
            energy_constant: self.energy_constant,
            force_constant: self.force_constant,
            restriction: self.restriction,
            neighbor_list: RwLock::new(cloned_nl),
        }
    }
}

impl Wolf {
    /// Create a new Wolf summation, using a real-space cutoff of `cutoff`
    /// and the default splitting parameter `α = π / r_c`.
    pub fn new(cutoff: f64) -> Wolf {
        Wolf::with_alpha(cutoff, PI / cutoff)
    }

    /// Create a new Wolf summation with an explicit real-space cutoff and
    /// splitting parameter `alpha`.
    ///
    /// Larger `alpha` improves accuracy at the cost of a sharper real-space
    /// kernel; the default `π / cutoff` follows Wolf et al. (1999).
    pub fn with_alpha(cutoff: f64, alpha: f64) -> Wolf {
        assert!(cutoff > 0.0, "Got a non-positive cutoff in Wolf summation");
        assert!(alpha > 0.0, "Got a non-positive alpha in Wolf summation");

        let alpha_cutoff = alpha * cutoff;
        let alpha_cutoff_2 = alpha_cutoff * alpha_cutoff;

        let energy_constant = erfc(alpha_cutoff) / cutoff;
        let force_constant = erfc(alpha_cutoff) / (cutoff * cutoff)
            + FRAC_2_SQRT_PI * alpha * f64::exp(-alpha_cutoff_2) / cutoff;
        Wolf {
            alpha,
            cutoff,
            energy_constant,
            force_constant,
            restriction: PairRestriction::None,
            neighbor_list: RwLock::new(None),
        }
    }

    /// Count atoms with non-zero charge.
    fn n_charged(configuration: &Configuration) -> usize {
        configuration.particles().charge.iter().filter(|&&q| q != 0.0).count()
    }

    fn uses_neighbor_list(configuration: &Configuration) -> bool {
        Self::n_charged(configuration) >= WOLF_CELL_LIST_THRESHOLD
    }

    fn with_neighbor_list<F, R>(&self, configuration: &Configuration, f: F) -> R
    where
        F: FnOnce(&NeighborList) -> R,
    {
        let mut guard = self.neighbor_list.write().expect("Wolf neighbor list lock is poisoned");
        let neighbor_list = guard.get_or_insert_with(|| NeighborList::new(self.cutoff));
        neighbor_list.update(configuration);
        f(neighbor_list)
    }

    /// Generation of the cached neighbor list, if initialized.
    #[doc(hidden)]
    pub fn neighbor_list_generation(&self) -> Option<u64> {
        self.neighbor_list
            .read()
            .expect("Wolf neighbor list lock is poisoned")
            .as_ref()
            .map(NeighborList::generation)
    }

    fn pair_energy(&self, configuration: &Configuration, i: usize, j: usize) -> f64 {
        let charges = configuration.particles().charge;
        let qi = charges[i];
        let qj = charges[j];
        if qi == 0.0 || qj == 0.0 {
            return 0.0;
        }

        let path = configuration.bond_path(i, j);
        let info = self.restriction.information(path);
        if info.excluded {
            return 0.0;
        }

        let rij = configuration.nearest_image(i, j).norm();
        info.scaling * self.energy_pair(qi * qj, rij)
    }

    fn self_energy_sum(&self, configuration: &Configuration) -> f64 {
        configuration
            .particles()
            .charge
            .par_iter()
            .filter(|&&q| q != 0.0)
            .map(|&q| -self.energy_self(q))
            .sum()
    }

    fn energy_all_pairs(&self, configuration: &Configuration) -> f64 {
        let natoms = configuration.size();
        let charges = configuration.particles().charge;

        let pair_energy: f64 = (0..natoms)
            .into_par_iter()
            .map(|i| {
                let qi = charges[i];
                if qi == 0.0 {
                    return 0.0;
                }

                let mut energy = 0.0;
                for j in i + 1..natoms {
                    energy += self.pair_energy(configuration, i, j);
                }
                energy
            })
            .sum();

        pair_energy + self.self_energy_sum(configuration)
    }

    fn energy_neighbor_list(&self, configuration: &Configuration) -> f64 {
        let pair_energy: f64 = self.with_neighbor_list(configuration, |neighbor_list| {
            neighbor_list
                .pairs_slice()
                .par_iter()
                .map(|&(i, j)| self.pair_energy(configuration, i, j))
                .sum()
        });

        pair_energy + self.self_energy_sum(configuration)
    }

    /// Direct O(N²) Wolf energy. Exposed for regression tests against the
    /// neighbor-list path.
    #[doc(hidden)]
    pub fn energy_direct(&self, configuration: &Configuration) -> f64 {
        self.energy_all_pairs(configuration)
    }

    /// Wolf energy computed via a temporary cell-linked neighbor list.
    #[doc(hidden)]
    pub fn energy_with_neighbor_list(&self, configuration: &Configuration) -> f64 {
        self.energy_neighbor_list(configuration)
    }

    fn forces_all_pairs(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        let natoms = configuration.size();
        let charges = configuration.particles().charge;
        let thread_local_forces = ThreadLocalVec::with_size(natoms);

        (0..natoms).into_par_iter().for_each(|i| {
            let mut forces = thread_local_forces.borrow_mut();

            let mut force_i = Vector3D::zero();
            let qi = charges[i];
            if qi == 0.0 {
                return;
            }
            for j in i + 1..natoms {
                let qj = charges[j];
                if qj == 0.0 {
                    continue;
                }

                let path = configuration.bond_path(i, j);
                let info = self.restriction.information(path);
                if info.excluded {
                    continue;
                }

                let rij = configuration.nearest_image(i, j);
                let force = info.scaling * self.force_pair(qi * qj, rij.norm()) * rij;
                force_i += force;
                forces[j] -= force;
            }
            forces[i] += force_i;
        });

        thread_local_forces.sum_into(forces);
    }

    fn forces_neighbor_list(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        let charges = configuration.particles().charge;

        self.with_neighbor_list(configuration, |neighbor_list| {
            forces.par_iter_mut().enumerate().for_each(|(i, force_i)| {
                let qi = charges[i];
                if qi == 0.0 {
                    return;
                }

                for &j in neighbor_list.neighbors_of(i) {
                    let qj = charges[j];
                    if qj == 0.0 {
                        continue;
                    }

                    let path = configuration.bond_path(i, j);
                    let info = self.restriction.information(path);
                    if info.excluded {
                        continue;
                    }

                    let rij = configuration.nearest_image(i, j);
                    *force_i += info.scaling * self.force_pair(qi * qj, rij.norm()) * rij;
                }
            });
        });
    }

    /// Direct O(N²) Wolf forces. Exposed for regression tests.
    #[doc(hidden)]
    pub fn forces_direct(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        self.forces_all_pairs(configuration, forces);
    }

    /// Wolf forces computed via a temporary cell-linked neighbor list.
    #[doc(hidden)]
    pub fn forces_with_neighbor_list(
        &self,
        configuration: &Configuration,
        forces: &mut [Vector3D],
    ) {
        forces.fill(Vector3D::zero());
        self.forces_neighbor_list(configuration, forces);
    }

    fn atomic_virial_all_pairs(&self, configuration: &Configuration) -> Matrix3 {
        let natoms = configuration.size();
        let charges = configuration.particles().charge;

        let virials = (0..natoms).into_par_iter().map(|i| {
            let qi = charges[i];
            if qi == 0.0 {
                return Matrix3::zero();
            }
            let mut local_virial = Matrix3::zero();

            for j in i + 1..natoms {
                let qj = charges[j];
                if qj == 0.0 {
                    continue;
                }

                let path = configuration.bond_path(i, j);
                let info = self.restriction.information(path);
                if info.excluded {
                    continue;
                }

                let rij = configuration.nearest_image(i, j);
                let force = info.scaling * self.force_pair(qi * qj, rij.norm()) * rij;
                local_virial += force.tensorial(&rij);
            }

            local_virial
        });

        virials.sum()
    }

    fn atomic_virial_neighbor_list(&self, configuration: &Configuration) -> Matrix3 {
        let charges = configuration.particles().charge;

        self.with_neighbor_list(configuration, |neighbor_list| {
            neighbor_list
                .pairs_slice()
                .par_iter()
                .map(|&(i, j)| {
                    let qi = charges[i];
                    let qj = charges[j];
                    if qi == 0.0 || qj == 0.0 {
                        return Matrix3::zero();
                    }

                    let path = configuration.bond_path(i, j);
                    let info = self.restriction.information(path);
                    if info.excluded {
                        return Matrix3::zero();
                    }

                    let rij = configuration.nearest_image(i, j);
                    let force = info.scaling * self.force_pair(qi * qj, rij.norm()) * rij;
                    force.tensorial(&rij)
                })
                .sum()
        })
    }

    /// Direct O(N²) Wolf atomic virial. Exposed for regression tests.
    #[doc(hidden)]
    pub fn atomic_virial_direct(&self, configuration: &Configuration) -> Matrix3 {
        self.atomic_virial_all_pairs(configuration)
    }

    /// Wolf atomic virial computed via a temporary cell-linked neighbor list.
    #[doc(hidden)]
    pub fn atomic_virial_with_neighbor_list(&self, configuration: &Configuration) -> Matrix3 {
        self.atomic_virial_neighbor_list(configuration)
    }

    /// Compute the energy for the pair of particles with charge `qi` and `qj`,
    /// at the distance of `rij`. The `scaling` parameter comes from the
    /// restriction associated with this potential.
    #[inline]
    fn energy_pair(&self, qiqj: f64, rij: f64) -> f64 {
        if rij > self.cutoff {
            0.0
        } else {
            qiqj * (erfc(self.alpha * rij) / rij - self.energy_constant) / FOUR_PI_EPSILON_0
        }
    }

    /// Compute the energy for self interaction of a particle with charge `qi`
    #[inline]
    fn energy_self(&self, qi: f64) -> f64 {
        qi * qi * 0.5 * (self.energy_constant + self.alpha * FRAC_2_SQRT_PI) / FOUR_PI_EPSILON_0
    }

    /// Compute the force over the distance for the pair of particles with
    /// charge `qi` and `qj`, at the distance `rij`.
    #[inline]
    fn force_pair(&self, qiqj: f64, rij: f64) -> f64 {
        if rij > self.cutoff {
            0.0
        } else {
            let rij2 = rij * rij;
            let alpha_rij = self.alpha * rij;
            let exp_alpha_rij = f64::exp(-alpha_rij * alpha_rij);
            let factor = erfc(alpha_rij) / rij2 + self.alpha * FRAC_2_SQRT_PI * exp_alpha_rij / rij;
            return qiqj * (factor - self.force_constant) / (rij * FOUR_PI_EPSILON_0);
        }
    }
}

impl GlobalCache for Wolf {
    fn move_molecule_cost(
        &self,
        configuration: &Configuration,
        molecule_id: usize,
        new_positions: &[Vector3D],
    ) -> f64 {
        let mut old_energy = 0.0;
        let mut new_energy = 0.0;

        let charges = configuration.particles().charge;
        let positions = configuration.particles().position;

        // Iterate over all interactions between a particle in the moved
        // molecule and a particle in another molecule
        let molecule = configuration.molecule(molecule_id);
        for (i, part_i) in molecule.indexes().enumerate() {
            let qi = charges[part_i];
            if qi == 0.0 {
                continue;
            }

            for (_, other_molecule) in
                configuration.molecules().enumerate().filter(|(id, _)| molecule_id != *id)
            {
                for part_j in other_molecule.indexes() {
                    let qj = charges[part_j];
                    if qj == 0.0 {
                        continue;
                    }

                    let path = configuration.bond_path(part_i, part_j);
                    let info = self.restriction.information(path);
                    if info.excluded {
                        continue;
                    }

                    let old_r = configuration.distance(part_i, part_j);
                    let new_r = configuration.cell.distance(&new_positions[i], &positions[part_j]);

                    old_energy += info.scaling * self.energy_pair(qi * qj, old_r);
                    new_energy += info.scaling * self.energy_pair(qi * qj, new_r);
                }
            }
        }

        return new_energy - old_energy;
    }

    fn update(&self) {
        // Nothing to do
    }
}

impl GlobalPotential for Wolf {
    fn cutoff(&self) -> Option<f64> {
        Some(self.cutoff)
    }

    fn energy(&self, configuration: &Configuration) -> f64 {
        if Self::uses_neighbor_list(configuration) {
            self.energy_neighbor_list(configuration)
        } else {
            self.energy_all_pairs(configuration)
        }
    }

    fn forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        assert_eq!(forces.len(), configuration.size());

        if Self::uses_neighbor_list(configuration) {
            self.forces_neighbor_list(configuration, forces);
        } else {
            self.forces_all_pairs(configuration, forces);
        }
    }

    fn atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
        if Self::uses_neighbor_list(configuration) {
            self.atomic_virial_neighbor_list(configuration)
        } else {
            self.atomic_virial_all_pairs(configuration)
        }
    }

    fn molecular_virial(&self, configuration: &Configuration) -> Matrix3 {
        let charges = configuration.particles().charge;
        let virials = configuration.molecules().enumerate().par_bridge().map(|(i, molecule_i)| {
            let mut local_virial = Matrix3::zero();
            let ri = molecule_i.center_of_mass();

            for molecule_j in configuration.molecules().skip(i + 1) {
                let rj = molecule_j.center_of_mass();
                let mut r_ij = ri - rj;
                configuration.cell.vector_image(&mut r_ij);

                for part_a in molecule_i.indexes() {
                    let q_a = charges[part_a];
                    if q_a == 0.0 {
                        continue;
                    }

                    for part_b in molecule_j.indexes() {
                        let q_b = charges[part_b];
                        if q_b == 0.0 {
                            continue;
                        }

                        let path = configuration.bond_path(part_a, part_b);
                        let info = self.restriction.information(path);
                        if info.excluded {
                            continue;
                        }

                        let r_ab = configuration.nearest_image(part_a, part_b);
                        let force = info.scaling * self.force_pair(q_a * q_b, r_ab.norm()) * r_ab;
                        let w_ab = force.tensorial(&r_ab);
                        local_virial += w_ab * (r_ab * r_ij) / r_ab.norm2();
                    }
                }
            }
            return local_virial;
        });
        return virials.sum();
    }
}

impl CoulombicPotential for Wolf {
    fn set_restriction(&mut self, restriction: PairRestriction) {
        self.restriction = restriction;
    }

    fn real_space_kernel(&self) -> Option<crate::energy::RealSpaceKernel> {
        Some(crate::energy::RealSpaceKernel::Wolf {
            alpha: self.alpha,
            cutoff: self.cutoff,
            energy_shift: self.energy_constant,
            force_shift: self.force_constant,
        })
    }

    fn coulomb_scale(&self, configuration: &Configuration, i: usize, j: usize) -> f64 {
        let info = self.restriction.information(configuration.bond_path(i, j));
        if info.excluded {
            0.0
        } else {
            info.scaling
        }
    }

    #[allow(clippy::float_cmp)]
    fn real_space_scale_delta(&self, qiqj: f64, distance: f64, scale: f64) -> (f64, f64) {
        if scale == 1.0 {
            return (0.0, 0.0);
        }
        let energy = self.energy_pair(qiqj, distance);
        let force = self.force_pair(qiqj, distance);
        ((scale - 1.0) * energy, (scale - 1.0) * force)
    }

    fn real_space_exception_pairs(
        &self,
        configuration: &Configuration,
    ) -> Option<Vec<(usize, usize)>> {
        use std::collections::BTreeSet;
        match self.restriction {
            PairRestriction::None => Some(Vec::new()),
            PairRestriction::IntraMolecular | PairRestriction::InterMolecular => None,
            PairRestriction::Exclude12
            | PairRestriction::Exclude13
            | PairRestriction::Exclude14
            | PairRestriction::Scale14(_) => {
                let mut pairs = BTreeSet::new();
                for molecule in configuration.molecules() {
                    if molecule.size() < 2 {
                        continue;
                    }
                    for bond in molecule.bonds() {
                        let (i, j) = (bond.i(), bond.j());
                        let _ = pairs.insert((i.min(j), i.max(j)));
                    }
                    if !matches!(self.restriction, PairRestriction::Exclude12) {
                        for angle in molecule.angles() {
                            let (i, j) = (angle.i(), angle.k());
                            let _ = pairs.insert((i.min(j), i.max(j)));
                        }
                    }
                    if matches!(
                        self.restriction,
                        PairRestriction::Exclude14 | PairRestriction::Scale14(_)
                    ) {
                        for dihedral in molecule.dihedrals() {
                            let (i, j) = (dihedral.i(), dihedral.m());
                            let _ = pairs.insert((i.min(j), i.max(j)));
                        }
                    }
                }
                Some(pairs.into_iter().collect())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    pub use super::*;
    use crate::utils::system_from_xyz;
    use crate::GlobalPotential;
    use crate::{Matrix3, System};

    use approx::{assert_relative_eq, assert_ulps_eq};

    pub fn testing_system() -> System {
        let mut system = system_from_xyz(
            "2
            cell: 20.0
            Cl 0.0 0.0 0.0
            Na 1.5 0.0 0.0
            ",
        );
        system.particles_mut().charge[0] = -1.0;
        system.particles_mut().charge[1] = 1.0;
        return system;
    }

    #[test]
    #[allow(clippy::unreadable_literal)]
    fn energy() {
        const E_BRUTE_FORCE: f64 = -0.09262397663346732;

        let system = testing_system();
        let wolf = Wolf::new(12.0);

        let e = wolf.energy(&system);
        // Wolf at 12 Å should track the bare Coulomb reference more closely than 8 Å.
        assert_ulps_eq!(e, E_BRUTE_FORCE, epsilon = 5e-3);
    }

    #[test]
    fn direct_and_neighbor_list_agree() {
        let system = testing_system();
        let wolf = Wolf::new(8.0);

        let e_direct = wolf.energy_direct(&system);
        let e_nl = wolf.energy_with_neighbor_list(&system);
        assert_ulps_eq!(e_direct, e_nl, epsilon = 1e-10);

        let mut forces_direct = vec![Vector3D::zero(); system.size()];
        let mut forces_nl = vec![Vector3D::zero(); system.size()];
        wolf.forces_direct(&system, &mut forces_direct);
        wolf.forces_with_neighbor_list(&system, &mut forces_nl);
        for (a, b) in forces_direct.iter().zip(forces_nl.iter()) {
            assert_ulps_eq!(a[0], b[0], epsilon = 1e-10);
            assert_ulps_eq!(a[1], b[1], epsilon = 1e-10);
            assert_ulps_eq!(a[2], b[2], epsilon = 1e-10);
        }

        let virial_direct = wolf.atomic_virial_direct(&system);
        let virial_nl = wolf.atomic_virial_with_neighbor_list(&system);
        for i in 0..3 {
            for j in 0..3 {
                assert_ulps_eq!(virial_direct[i][j], virial_nl[i][j], epsilon = 1e-10);
            }
        }
    }

    #[test]
    fn forces() {
        let mut system = testing_system();
        let wolf = Wolf::new(8.0);

        let mut forces = vec![Vector3D::zero(); system.size()];
        wolf.forces(&system, &mut forces);
        let norm = (forces[0] + forces[1]).norm();
        // Total force should be null
        assert_ulps_eq!(norm, 0.0);

        // Finite difference computation of the force
        let e = wolf.energy(&system);
        let eps = 1e-9;
        system.particles_mut().position[0][0] += eps;

        let e1 = wolf.energy(&system);
        let mut forces = vec![Vector3D::zero(); system.size()];
        wolf.forces(&system, &mut forces);
        assert_relative_eq!((e - e1) / eps, forces[0][0], epsilon = 1e-6);
    }

    #[test]
    fn atomic_virial() {
        let system = testing_system();
        let wolf = Wolf::new(8.0);

        let mut forces = vec![Vector3D::zero(); system.size()];
        wolf.forces(&system, &mut forces);
        let force = forces[0][0];
        let expected = Matrix3::new([[-force * 1.5, 0.0, 0.0], [0.0; 3], [0.0; 3]]);

        assert_eq!(wolf.atomic_virial(&system), expected);
    }

    #[test]
    fn atomic_virial_finite_differences() {
        fn scale(system: &mut System, i: usize, j: usize, eps: f64) {
            let mut scaling = Matrix3::one();
            scaling[i][j] += eps;
            let old_cell = system.cell;
            let new_cell = system.cell.scale(scaling);

            for position in system.particles_mut().position {
                *position = new_cell.cartesian(&old_cell.fractional(position));
            }
            system.cell = new_cell;
        }

        let eps = 1e-9;
        let mut system = testing_system();
        let wolf = Wolf::new(8.0);

        let virial = wolf.atomic_virial(&system);

        let mut finite_diff = Matrix3::zero();
        let energy_0 = wolf.energy(&system);

        scale(&mut system, 0, 0, eps);
        let energy_1 = wolf.energy(&system);
        finite_diff[0][0] = (energy_0 - energy_1) / eps;

        scale(&mut system, 1, 0, eps);
        let energy_2 = wolf.energy(&system);
        finite_diff[1][0] = (energy_1 - energy_2) / eps;

        scale(&mut system, 2, 0, eps);
        let energy_3 = wolf.energy(&system);
        finite_diff[2][0] = (energy_2 - energy_3) / eps;

        assert_relative_eq!(virial, finite_diff, epsilon = 1e-5);
    }

    mod cache {
        use super::*;
        use crate::utils::system_from_xyz;
        use crate::System;
        use crate::Vector3D;
        use crate::{CoulombicPotential, GlobalCache, GlobalPotential, PairRestriction};

        pub fn testing_system() -> System {
            let mut system = system_from_xyz(
                "6
                cell: 20.0
                O  0.0  0.0  0.0
                H -0.7 -0.7  0.3
                H  0.3 -0.3 -0.8
                O  2.0  2.0  0.0
                H  1.3  1.3  0.3
                H  2.3  1.7 -0.8
                ",
            );
            assert!(system.add_bond(0, 1).is_empty());
            assert!(system.add_bond(0, 2).is_empty());
            assert!(system.add_bond(3, 4).is_empty());
            assert!(system.add_bond(3, 5).is_empty());
            assert_eq!(system.molecules().count(), 2);

            for particle in system.particles_mut() {
                if particle.name == "O" {
                    *particle.charge = -0.8476;
                } else if particle.name == "H" {
                    *particle.charge = 0.4238;
                }
            }
            return system;
        }

        #[test]
        #[allow(clippy::unreadable_literal)]
        fn move_rigid_molecule() {
            let mut system = testing_system();
            let mut wolf = Wolf::new(8.0);
            wolf.set_restriction(PairRestriction::InterMolecular);

            let check = wolf.clone();

            let old_energy = check.energy(&system);

            let new_positions = &[
                Vector3D::new(4.0, 0.0, -2.0),
                Vector3D::new(3.010010191494968, 0.19045656166589708, -2.1166435218719863),
                Vector3D::new(4.0761078062722484, -0.8995901989882638, -2.0703212322750546),
            ];
            let cost = wolf.move_molecule_cost(&system, 0, new_positions);

            system.particles_mut().position[0] = new_positions[0];
            system.particles_mut().position[1] = new_positions[1];
            system.particles_mut().position[2] = new_positions[2];
            let new_energy = check.energy(&system);
            assert_ulps_eq!(cost, new_energy - old_energy);
        }
    }
}
