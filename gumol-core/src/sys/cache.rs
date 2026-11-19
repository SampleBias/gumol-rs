// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Sparse pair-energy caching for rigid-molecule Monte Carlo moves.
use super::spatial_bins::SpatialBins;
use crate::{System, Vector3D};
use std::collections::HashMap;

type UpdateCallback = Box<dyn FnOnce(&mut EnergyCache, &mut System) + Send + Sync>;
type PairRows = Vec<HashMap<usize, f64>>;

/// Energy cache. Call `init` after external changes to topology, interactions,
/// or coordinates; trial moves change the cache only when `update` is called.
pub struct EnergyCache {
    pairs_cache: PairRows,
    bins: Option<SpatialBins>,
    pairs: f64,
    pairs_tail: f64,
    bonds: f64,
    angles: f64,
    dihedrals: f64,
    coulomb: f64,
    global: f64,
    updater: Option<UpdateCallback>,
}

fn set_pair(rows: &mut PairRows, i: usize, j: usize, energy: f64) {
    if energy == 0.0 {
        let _ = rows[i].remove(&j);
        let _ = rows[j].remove(&i);
    } else {
        let _ = rows[i].insert(j, energy);
        let _ = rows[j].insert(i, energy);
    }
}

fn pair_state(system: &System) -> (PairRows, Option<SpatialBins>, f64) {
    let cutoff = system.interactions().maximum_pair_cutoff();
    let positions = system.particles().position;
    let bins = (cutoff.is_finite() && cutoff > 0.0)
        .then(|| SpatialBins::new(system.cell, positions, cutoff));
    let mut rows = vec![HashMap::new(); system.size()];
    let mut energy = 0.0;
    if cutoff > 0.0 {
        let evaluator = system.energy_evaluator();
        for i in 0..system.size() {
            let candidates = bins
                .as_ref()
                .map_or_else(|| (0..system.size()).collect(), |b| b.candidates(&positions[i]));
            for j in candidates.into_iter().filter(|&j| j > i) {
                let r = system.nearest_image(i, j).norm();
                let pair = evaluator.pair(system.bond_path(i, j), r, i, j);
                set_pair(&mut rows, i, j, pair);
                energy += pair;
            }
        }
    }
    (rows, bins, energy)
}

impl EnergyCache {
    /// Create an empty cache.
    pub fn new() -> Self {
        Self {
            pairs_cache: Vec::new(),
            bins: None,
            pairs: 0.0,
            pairs_tail: 0.0,
            bonds: 0.0,
            angles: 0.0,
            dihedrals: 0.0,
            coulomb: 0.0,
            global: 0.0,
            updater: None,
        }
    }

    /// Initialize for this system. Finite-cutoff pairs use local spatial queries.
    pub fn init(&mut self, system: &System) {
        (self.pairs_cache, self.bins, self.pairs) = pair_state(system);
        let evaluator = system.energy_evaluator();
        self.pairs_tail = evaluator.pairs_tail();
        self.bonds = evaluator.bonds();
        self.angles = evaluator.angles();
        self.dihedrals = evaluator.dihedrals();
        self.coulomb = evaluator.coulomb();
        self.global = evaluator.global();
        self.updater = None;
    }

    /// Number of nonzero unique pair energies stored (useful for memory diagnostics).
    pub fn stored_pair_count(&self) -> usize {
        self.pairs_cache.iter().map(HashMap::len).sum::<usize>() / 2
    }

    /// Total cached potential energy.
    pub fn energy(&self) -> f64 {
        self.pairs
            + self.pairs_tail
            + self.bonds
            + self.angles
            + self.dihedrals
            + self.coulomb
            + self.global
    }

    /// Commit the preceding trial after the caller has changed the system.
    pub fn update(&mut self, system: &mut System) {
        let updater = self
            .updater
            .take()
            .expect("called EnergyCache::update without call a `*_cost` function first");
        updater(self, system);
    }

    /// Arrange a full refresh on the next `update`.
    pub fn unused(&mut self) {
        self.updater = Some(Box::new(|cache, system| cache.init(system)));
    }

    /// Energy difference for a rigid trial move. Both old neighbors and neighbors
    /// at the proposed positions are included, even for jumps longer than a skin.
    pub fn move_molecule_cost(
        &mut self,
        system: &System,
        molecule_id: usize,
        new_positions: &[Vector3D],
    ) -> f64 {
        let molecule = system.molecule(molecule_id);
        assert_eq!(molecule.size(), new_positions.len());
        let evaluator = system.energy_evaluator();
        let positions = system.particles().position;
        let mut changes = Vec::new();
        let mut pairs_delta = 0.0;
        for (local, i) in molecule.indexes().enumerate() {
            let mut candidates = self.bins.as_ref().map_or_else(
                || (0..system.size()).collect(),
                |b| b.candidates(&new_positions[local]),
            );
            candidates.extend(self.pairs_cache[i].keys().copied());
            candidates.sort_unstable();
            candidates.dedup();
            for j in candidates {
                if molecule.contains(j) {
                    continue;
                }
                let r = system.cell.distance(&positions[j], &new_positions[local]);
                let energy = evaluator.pair(system.bond_path(i, j), r, i, j);
                pairs_delta += energy - self.pairs_cache[i].get(&j).copied().unwrap_or(0.0);
                changes.push((i, j, energy));
            }
        }
        let coulomb_delta = system
            .coulomb_potential()
            .map_or(0.0, |c| c.move_molecule_cost(system, molecule_id, new_positions));
        let global_delta: f64 = system
            .global_potentials()
            .iter()
            .map(|g| g.move_molecule_cost(system, molecule_id, new_positions))
            .sum();
        self.updater = Some(Box::new(move |cache, system| {
            cache.pairs += pairs_delta;
            cache.coulomb += coulomb_delta;
            cache.global += global_delta;
            for &(i, j, e) in &changes {
                set_pair(&mut cache.pairs_cache, i, j, e);
            }
            if let Some(bins) = &mut cache.bins {
                for i in system.molecule(molecule_id).indexes() {
                    bins.move_atom(i, &system.particles().position[i]);
                }
            }
            if let Some(coulomb) = system.coulomb_potential() {
                coulomb.update();
            }
            for global in system.global_potentials() {
                global.update();
            }
        }));
        pairs_delta + coulomb_delta + global_delta
    }

    /// Cost of moving all rigid molecules, e.g. a volume move. Bonded energies
    /// remain unchanged. The proposed cell gets a fresh sparse pair index.
    pub fn move_all_molecules_cost(&mut self, system: &System) -> f64 {
        let (rows, bins, pairs) = pair_state(system);
        let evaluator = system.energy_evaluator();
        let coulomb = evaluator.coulomb();
        let global = evaluator.global();
        let tail = evaluator.pairs_tail();
        let cost = pairs - self.pairs + tail - self.pairs_tail + coulomb - self.coulomb + global
            - self.global;
        self.updater = Some(Box::new(move |cache, _| {
            cache.pairs_cache = rows;
            cache.bins = bins;
            cache.pairs = pairs;
            cache.pairs_tail = tail;
            cache.coulomb = coulomb;
            cache.global = global;
        }));
        cost
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units;
    use crate::utils::system_from_xyz;
    use crate::PairInteraction;
    use crate::System;
    use crate::Vector3D;
    use crate::{Harmonic, LennardJones, NullPotential, Wolf};

    use approx::{assert_relative_eq, assert_ulps_eq};

    fn testing_system() -> System {
        let mut system = system_from_xyz(
            "8
            cell: 10.0
            H     0.895669     0.000000    -0.316667
            O     0.000000     0.000000     0.000000
            O     0.000000     0.000000     1.480000
            H    -0.895669     0.000000     1.796667
            O     3.000000     0.000000     0.000000
            O     3.000000     0.000000     1.480000
            H     3.895669     0.000000    -0.316667
            H     2.104330     0.000000     1.796667",
        );
        assert!(system.add_bond(0, 1).is_empty());
        assert!(system.add_bond(0, 2).is_empty());
        assert!(system.add_bond(1, 3).is_empty());

        assert!(system.add_bond(4, 5).is_empty());
        assert!(system.add_bond(4, 6).is_empty());
        assert!(system.add_bond(5, 7).is_empty());
        assert_eq!(system.molecules().count(), 2);

        system.set_pair_potential(
            ("H", "H"),
            PairInteraction::new(
                Box::new(LennardJones {
                    sigma: 3.0,
                    epsilon: units::from(0.5, "kJ/mol").unwrap(),
                }),
                3.0,
            ),
        );

        system.set_pair_potential(("O", "O"), PairInteraction::new(Box::new(NullPotential), 3.0));

        system.set_pair_potential(
            ("O", "H"),
            PairInteraction::new(
                Box::new(LennardJones {
                    sigma: 1.0,
                    epsilon: units::from(0.3, "kJ/mol").unwrap(),
                }),
                3.0,
            ),
        );

        system.set_bond_potential(
            ("O", "O"),
            Box::new(Harmonic {
                x0: 2.4,
                k: units::from(522.0, "kJ/mol/A^2").unwrap(),
            }),
        );

        system.set_bond_potential(
            ("O", "H"),
            Box::new(Harmonic {
                x0: 1.4,
                k: units::from(122.0, "kJ/mol/A^2").unwrap(),
            }),
        );

        system.set_angle_potential(
            ("O", "O", "H"),
            Box::new(Harmonic {
                x0: f64::to_radians(120.0),
                k: units::from(150.0, "kJ/mol/deg^2").unwrap(),
            }),
        );

        system.set_dihedral_potential(
            ("H", "O", "O", "H"),
            Box::new(Harmonic {
                x0: f64::to_radians(180.0),
                k: units::from(800.0, "kJ/mol/deg^2").unwrap(),
            }),
        );

        system.set_coulomb_potential(Box::new(Wolf::new(5.0)));

        for particle in system.particles_mut() {
            if particle.name == "O" {
                *particle.charge = -0.5;
            } else if particle.name == "H" {
                *particle.charge = 0.5;
            }
        }
        system
    }

    #[test]
    fn cache_energy() {
        let system = testing_system();
        let mut cache = EnergyCache::new();
        cache.init(&system);

        assert_ulps_eq!(cache.energy(), system.potential_energy());
    }

    #[test]
    fn long_trial_moves_rejection_and_volume_changes_match_full_energy() {
        for cell in [
            crate::UnitCell::cubic(40.0),
            crate::UnitCell::triclinic(40.0, 42.0, 44.0, 75.0, 90.0, 80.0),
            crate::UnitCell::infinite(),
        ] {
            let mut system = System::with_cell(cell);
            for i in 0..100 {
                system.add_molecule(crate::Molecule::new(crate::Particle::with_position(
                    "Ar",
                    Vector3D::new(
                        f64::from(i % 5) * 4.0,
                        f64::from(i / 5 % 5) * 4.0,
                        f64::from(i / 25) * 4.0,
                    ),
                )));
            }
            system.set_pair_potential(
                ("Ar", "Ar"),
                PairInteraction::force_shifted(
                    Box::new(LennardJones {
                        sigma: 2.0,
                        epsilon: 0.01,
                    }),
                    5.0,
                ),
            );
            let mut cache = EnergyCache::new();
            cache.init(&system);
            assert!(cache.stored_pair_count() < system.size() * 10);
            for trial in 0..20 {
                let i = trial % system.size();
                let new_position = system.particles().position[i] + Vector3D::new(17.1, 1.3, 0.5);
                let old = system.potential_energy();
                let delta = cache.move_molecule_cost(&system, i, &[new_position]);
                let mut proposed = system.clone();
                proposed.particles_mut().position[i] = new_position;
                assert_relative_eq!(delta, proposed.potential_energy() - old, epsilon = 1e-11);
                if trial % 3 != 0 {
                    system = proposed;
                    cache.update(&mut system);
                }
                assert_relative_eq!(cache.energy(), system.potential_energy(), epsilon = 1e-11);
            }
            if !cell.is_infinite() {
                let mut proposed = system.clone();
                proposed.cell.scale_mut(1.05 * crate::Matrix3::one());
                for p in proposed.particles_mut().position {
                    *p *= 1.05;
                }
                let delta = cache.move_all_molecules_cost(&proposed);
                assert_relative_eq!(
                    delta,
                    proposed.potential_energy() - system.potential_energy(),
                    epsilon = 1e-11
                );
                cache.update(&mut proposed);
                assert_relative_eq!(cache.energy(), proposed.potential_energy(), epsilon = 1e-11);
            }
        }
    }

    #[test]
    #[allow(clippy::unreadable_literal)]
    fn move_molecule() {
        let mut system = testing_system();
        let mut cache = EnergyCache::new();
        let old_energy = system.potential_energy();
        cache.init(&system);
        assert_ulps_eq!(cache.energy(), old_energy);

        let new_positions = &[
            Vector3D::new(-0.987061, 0.59401, 0.427533),
            Vector3D::new(-1.0744137409578138, 1.2111820514074991, -0.2893833856814936),
            Vector3D::new(-1.4352068561309008, 2.5425486908430286, 0.24698514382209652),
            Vector3D::new(-1.5225595970887147, 3.159720742250528, -0.46993124185939705),
        ];
        let cost = cache.move_molecule_cost(&system, 0, new_positions);

        system.particles_mut().position[0] = new_positions[0];
        system.particles_mut().position[1] = new_positions[1];
        system.particles_mut().position[2] = new_positions[2];
        system.particles_mut().position[3] = new_positions[3];
        let new_energy = system.potential_energy();
        assert_relative_eq!(cost, new_energy - old_energy, max_relative = 1e-9);

        cache.update(&mut system);
        assert_ulps_eq!(cache.energy(), new_energy);

        // Check that the cache is really updated
        let old_energy = new_energy;
        let new_positions = &[
            Vector3D::new(-0.49138099999999996, 1.08969, 0.923213),
            Vector3D::new(-1.0139188773839494, 1.7555242433058806, 1.3546291257885033),
            Vector3D::new(-2.4014453359903767, 1.2663193861239206, 1.5154051637316108),
            Vector3D::new(-2.923983213374326, 1.9321536294298012, 1.946821289520114),
        ];
        let cost = cache.move_molecule_cost(&system, 0, new_positions);
        system.particles_mut().position[0] = new_positions[0];
        system.particles_mut().position[1] = new_positions[1];
        system.particles_mut().position[2] = new_positions[2];
        system.particles_mut().position[3] = new_positions[3];
        let new_energy = system.potential_energy();
        assert_relative_eq!(cost, new_energy - old_energy, max_relative = 1e-9);
    }

    #[test]
    fn move_all_molecules() {
        let system = testing_system();
        let mut cache = EnergyCache::new();
        let old_energy = system.potential_energy();
        cache.init(&system);

        let delta = Vector3D::new(1.0, 0.5, -0.5);

        let mut new_system = system.clone();
        // translate the center of mass
        for position in new_system.molecule_mut(0).particles_mut().position {
            *position += delta;
        }
        let cost = cache.move_all_molecules_cost(&new_system);
        let new_energy = new_system.potential_energy();
        assert_ulps_eq!(cost, new_energy - old_energy, epsilon = 1e-12);
        cache.update(&mut new_system);
        assert_ulps_eq!(cache.energy(), new_energy, epsilon = 1e-12);

        // Check that the cache is really updated
        // move the other molecule
        let old_energy = new_energy;
        let delta = Vector3D::new(-0.9, 0.0, 1.8);
        let mut new_system = system;
        // translate the center of mass
        for mut molecule in new_system.molecules_mut() {
            for position in molecule.particles_mut().position {
                *position += delta;
            }
        }
        let cost = cache.move_all_molecules_cost(&new_system);
        let new_energy = new_system.potential_energy();
        assert_ulps_eq!(cost, new_energy - old_energy, epsilon = 1e-12);
    }
}
