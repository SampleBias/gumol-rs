// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Wigner-Seitz cell damage analysis for radiation cascades.
//!
//! After a cascade simulation, atoms have been displaced from their original
//! lattice sites. The Wigner-Seitz method assigns each atom to the nearest
//! original lattice site and classifies the results:
//!
//! - **Vacancy**: A lattice site with no atom assigned to it.
//! - **Interstitial**: An atom not assigned to any lattice site (extra atom
//!   at a site that already has one).
//! - **Replacement**: An atom occupying a site that originally belonged to a
//!   different species (antisites in compounds).
//! - **Undisplaced**: A same-species site occupant within the distance threshold.
//! - **Displaced**: A same-species site occupant beyond the distance threshold.
//!
//! Distances are measured to the nearest reference site, not to the atom's
//! original position. Site ownership is based on occupancy, not atom identity.

use gumol_core::{System, Vector3D};

/// Classification of a point defect.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DefectType {
    /// Lattice site is empty
    Vacancy,
    /// Extra atom at an already-occupied site
    Interstitial,
    /// Atom occupies a site of a different species
    Replacement,
    /// Same-species site occupant within the distance threshold
    Undisplaced,
    /// Atom occupies a same-species site but is beyond the distance threshold
    Displaced,
}

/// Result of a damage analysis on a single atom.
#[derive(Debug, Clone)]
pub struct AtomDefect {
    /// Atom index in the current system
    pub atom_index: usize,
    /// Nearest reference site index
    pub site_index: usize,
    /// Defect classification
    pub defect_type: DefectType,
    /// Minimum-image distance to the nearest reference site (Angstroms)
    pub displacement: f64,
    /// Atom species name
    pub species: String,
}

/// Summary report of radiation damage.
#[derive(Debug, Clone)]
pub struct DamageReport {
    /// Number of Frenkel pairs (vacancy-interstitial pairs)
    pub frenkel_pairs: usize,
    /// Number of vacancies
    pub vacancies: usize,
    /// Number of interstitials
    pub interstitials: usize,
    /// Number of replacement collisions (antisites)
    pub replacements: usize,
    /// Same-species site occupants within the distance threshold
    pub undisplaced: usize,
    /// Same-species site occupants beyond the distance threshold
    pub displaced: usize,
    /// Maximum displacement observed (Angstroms)
    pub max_displacement: f64,
    /// Mean displacement of displaced atoms (Angstroms)
    pub mean_displacement: f64,
    /// Per-atom defect details
    pub defects: Vec<AtomDefect>,
    /// Indices of vacant sites
    pub vacancy_sites: Vec<usize>,
    /// Indices of interstitial atoms
    pub interstitial_atoms: Vec<usize>,
}

/// Wigner-Seitz damage analysis engine.
///
/// Stores reference lattice positions taken at the start of a cascade,
/// then compares the current atom positions to classify defects.
///
/// # Algorithm
///
/// For each atom in the current configuration, find the nearest reference
/// site. Each site can be "claimed" by at most one atom (the nearest one).
/// Sites with no atom are vacancies; atoms that couldn't claim a site
/// (because a closer atom got there first) are interstitials.
///
/// # Example
///
/// ```ignore
/// use gumol_sim::radiation::DamageAnalysis;
///
/// let mut analysis = DamageAnalysis::new(&system);
/// // ... run cascade simulation ...
/// let report = analysis.analyze(&system);
/// println!("Frenkel pairs: {}", report.frenkel_pairs);
/// ```
pub struct DamageAnalysis {
    /// Reference positions (perfect lattice)
    reference_positions: Vec<Vector3D>,
    /// Reference species names
    reference_species: Vec<String>,
    /// Displacement threshold below which an atom is considered "at its site"
    threshold: f64,
}

impl DamageAnalysis {
    /// Create a new damage analysis, capturing the current system state as
    /// the perfect reference lattice.
    ///
    /// # Arguments
    /// * `system` - The system in its reference (undamaged) configuration
    pub fn new(system: &System) -> DamageAnalysis {
        let positions = system.particles().position.to_vec();
        let species: Vec<String> = system.particles().name.to_vec();
        DamageAnalysis {
            reference_positions: positions,
            reference_species: species,
            threshold: 0.75,
        }
    }

    /// Create a damage analysis with explicit reference positions.
    pub fn with_reference(positions: Vec<Vector3D>, species: Vec<String>) -> DamageAnalysis {
        assert_eq!(positions.len(), species.len());
        DamageAnalysis {
            reference_positions: positions,
            reference_species: species,
            threshold: 0.75,
        }
    }

    /// Set the displacement threshold (Angstroms).
    ///
    /// Atoms less than this distance from their nearest reference site are
    /// considered "undisplaced". Default: 0.75 Å (approximately half the
    /// nearest-neighbor distance in most metals).
    pub fn set_threshold(&mut self, threshold: f64) {
        assert!(threshold > 0.0, "Threshold must be positive");
        self.threshold = threshold;
    }

    /// Get the displacement threshold.
    pub fn threshold(&self) -> f64 {
        self.threshold
    }

    /// Analyze the current system state against the reference lattice.
    ///
    /// Uses minimum-image convention for periodic systems.
    pub fn analyze(&self, system: &System) -> DamageReport {
        let n_atoms = system.size();
        let n_sites = self.reference_positions.len();
        assert!(n_sites > 0 || n_atoms == 0, "damage analysis needs reference sites");
        let atom_to_nearest_site = self.nearest_sites(system);

        // Assign atoms to sites using a greedy nearest-first strategy.
        // Sort atoms by distance to their nearest site (closest first).
        let mut sorted_atoms: Vec<usize> = (0..n_atoms).collect();
        sorted_atoms.sort_by(|&a, &b| {
            atom_to_nearest_site[a].1.partial_cmp(&atom_to_nearest_site[b].1).unwrap()
        });

        // site_occupant[s] = Some(atom_index) if site s is claimed
        let mut site_occupant: Vec<Option<usize>> = vec![None; n_sites];
        // Whether each atom successfully claimed a site
        let mut atom_claimed_site: Vec<Option<usize>> = vec![None; n_atoms];

        for &atom_idx in &sorted_atoms {
            let (nearest_site, _dist) = atom_to_nearest_site[atom_idx];
            if site_occupant[nearest_site].is_none() {
                site_occupant[nearest_site] = Some(atom_idx);
                atom_claimed_site[atom_idx] = Some(nearest_site);
            }
        }

        // Classify defects
        let mut defects = Vec::new();
        let mut vacancies = 0;
        let mut interstitials = 0;
        let mut replacements = 0;
        let mut undisplaced = 0;
        let mut displaced = 0;
        let mut max_displacement = 0.0_f64;
        let mut total_displaced_dist = 0.0;
        let mut n_displaced = 0;
        let mut vacancy_sites = Vec::new();
        let mut interstitial_atoms = Vec::new();

        // Check each atom
        for i in 0..n_atoms {
            let (nearest_site, displacement) = atom_to_nearest_site[i];
            let current_species = &system.particles().name[i];

            let defect_type = if let Some(claimed_site) = atom_claimed_site[i] {
                if displacement < self.threshold {
                    if *current_species == self.reference_species[claimed_site] {
                        undisplaced += 1;
                        DefectType::Undisplaced
                    } else {
                        replacements += 1;
                        DefectType::Replacement
                    }
                } else if *current_species == self.reference_species[claimed_site] {
                    // Displaced but on a same-species site -- still counts
                    // as displaced for damage quantification
                    n_displaced += 1;
                    displaced += 1;
                    total_displaced_dist += displacement;
                    max_displacement = max_displacement.max(displacement);
                    DefectType::Displaced
                } else {
                    replacements += 1;
                    n_displaced += 1;
                    total_displaced_dist += displacement;
                    max_displacement = max_displacement.max(displacement);
                    DefectType::Replacement
                }
            } else {
                interstitials += 1;
                interstitial_atoms.push(i);
                n_displaced += 1;
                total_displaced_dist += displacement;
                max_displacement = max_displacement.max(displacement);
                DefectType::Interstitial
            };

            defects.push(AtomDefect {
                atom_index: i,
                site_index: nearest_site,
                defect_type,
                displacement,
                species: current_species.clone(),
            });
        }

        // Vacant sites
        for (s, occupant) in site_occupant.iter().enumerate() {
            if occupant.is_none() {
                vacancies += 1;
                vacancy_sites.push(s);
            }
        }

        let mean_displacement = if n_displaced > 0 {
            total_displaced_dist / f64::from(n_displaced)
        } else {
            0.0
        };

        // Frenkel pairs = min(vacancies, interstitials) for a closed system
        let frenkel_pairs = vacancies.min(interstitials);

        DamageReport {
            frenkel_pairs,
            vacancies,
            interstitials,
            replacements,
            undisplaced,
            displaced,
            max_displacement,
            mean_displacement,
            defects,
            vacancy_sites,
            interstitial_atoms,
        }
    }

    fn nearest_sites(&self, system: &System) -> Vec<(usize, f64)> {
        use rayon::prelude::*;
        let n_atoms = system.size();
        let n_sites = self.reference_positions.len();
        let site_index = super::site_index::SiteIndex::new(&self.reference_positions, &system.cell);
        let triclinic_index = if system.cell.shape() == gumol_core::CellShape::Triclinic {
            super::site_index::TriclinicSiteIndex::new(&self.reference_positions, &system.cell)
        } else {
            None
        };

        // For each atom, find the nearest reference site and the distance.
        // Exact spatial queries run in parallel over atoms; unusual coordinates
        // fall back to the exhaustive minimum-image search.
        (0..n_atoms)
            .into_par_iter()
            .map(|i| {
                let pos = &system.particles().position[i];
                if let Some(index) = &site_index {
                    return index.nearest(*pos);
                }
                if let Some(result) = triclinic_index.as_ref().and_then(|index| index.nearest(*pos))
                {
                    return result;
                }
                let mut best_site = 0;
                let mut best_dist2 = f64::MAX;

                for s in 0..n_sites {
                    let d = Self::minimum_image_distance(system, pos, &self.reference_positions[s]);
                    let dist2 = d.norm2();
                    if dist2 < best_dist2 {
                        best_dist2 = dist2;
                        best_site = s;
                    }
                }

                (best_site, best_dist2.sqrt())
            })
            .collect()
    }

    /// Compute minimum-image displacement vector between a position and
    /// a reference site.
    fn minimum_image_distance(system: &System, pos: &Vector3D, reference: &Vector3D) -> Vector3D {
        let mut d = *pos - *reference;
        system.cell.vector_image(&mut d);
        d
    }
}

impl std::fmt::Display for DamageReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "=== Radiation Damage Report ===")?;
        writeln!(f, "Frenkel pairs:    {}", self.frenkel_pairs)?;
        writeln!(f, "Vacancies:        {}", self.vacancies)?;
        writeln!(f, "Interstitials:    {}", self.interstitials)?;
        writeln!(f, "Replacements:     {}", self.replacements)?;
        writeln!(f, "Undisplaced:      {}", self.undisplaced)?;
        writeln!(f, "Displaced:        {}", self.displaced)?;
        writeln!(f, "Max displacement: {:.3} Å", self.max_displacement)?;
        writeln!(f, "Mean displacement: {:.3} Å", self.mean_displacement)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle, System, UnitCell, Vector3D};

    fn simple_lattice() -> System {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let positions = vec![
            Vector3D::new(0.0, 0.0, 0.0),
            Vector3D::new(2.5, 0.0, 0.0),
            Vector3D::new(0.0, 2.5, 0.0),
            Vector3D::new(2.5, 2.5, 0.0),
            Vector3D::new(0.0, 0.0, 2.5),
            Vector3D::new(2.5, 0.0, 2.5),
            Vector3D::new(0.0, 2.5, 2.5),
            Vector3D::new(2.5, 2.5, 2.5),
        ];
        for pos in positions {
            let p = Particle::with_position("Si", pos);
            system.add_molecule(Molecule::new(p));
        }
        system
    }

    #[test]
    fn perfect_lattice_no_damage() {
        let system = simple_lattice();
        let analysis = DamageAnalysis::new(&system);
        let report = analysis.analyze(&system);

        assert_eq!(report.frenkel_pairs, 0);
        assert_eq!(report.vacancies, 0);
        assert_eq!(report.interstitials, 0);
        assert_eq!(report.replacements, 0);
        assert_eq!(report.undisplaced, 8);
    }

    #[test]
    fn triclinic_damage_counts_match_nearest_site_occupancy() {
        let cell = UnitCell::triclinic(20.0, 18.0, 16.0, 75.0, 80.0, 70.0);
        let mut system = System::with_cell(cell);
        for x in [0.1, 0.3, 0.5] {
            let position = cell.cartesian(&Vector3D::new(x, 0.2, 0.2));
            system.add_molecule(Molecule::new(Particle::with_position("Si", position)));
        }
        let analysis = DamageAnalysis::new(&system);
        let first = system.particles().position[0];
        system.particles_mut().position[1] = first + cell.cartesian(&Vector3D::new(1.0, 0.0, 0.0));
        let report = analysis.analyze(&system);
        assert_eq!((report.vacancies, report.interstitials, report.frenkel_pairs), (1, 1, 1));
        assert_eq!(report.vacancy_sites, vec![1]);
        assert_eq!(report.defects[1].site_index, 0);
    }

    #[test]
    fn single_displacement() {
        let system = simple_lattice();
        let analysis = DamageAnalysis::new(&system);

        // Displace atom 0 far from its site
        let mut damaged = simple_lattice();
        damaged.particles_mut().position[0] = Vector3D::new(5.0, 5.0, 5.0);

        let report = analysis.analyze(&damaged);

        // Atom 0 moved far away -> interstitial, site 0 -> vacancy
        assert_eq!(report.frenkel_pairs, 1);
        assert_eq!(report.vacancies, 1);
        assert_eq!(report.interstitials, 1);
    }

    #[test]
    fn small_displacement_below_threshold() {
        let system = simple_lattice();
        let analysis = DamageAnalysis::new(&system);

        // Displace atom 0 slightly (below threshold)
        let mut damaged = simple_lattice();
        damaged.particles_mut().position[0] = Vector3D::new(0.3, 0.2, 0.1);

        let report = analysis.analyze(&damaged);

        // Small displacement -> atom claims its original site
        assert_eq!(report.frenkel_pairs, 0);
        assert_eq!(report.vacancies, 0);
        assert_eq!(report.interstitials, 0);
        assert_eq!(report.undisplaced, 8);
    }

    #[test]
    fn replacement_collision() {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        system.add_molecule(Molecule::new(Particle::with_position(
            "Si",
            Vector3D::new(0.0, 0.0, 0.0),
        )));
        system.add_molecule(Molecule::new(Particle::with_position(
            "Ge",
            Vector3D::new(2.5, 0.0, 0.0),
        )));

        let analysis = DamageAnalysis::new(&system);

        // Swap the two atoms
        let mut swapped = System::with_cell(UnitCell::cubic(20.0));
        swapped.add_molecule(Molecule::new(Particle::with_position(
            "Ge",
            Vector3D::new(0.0, 0.0, 0.0),
        )));
        swapped.add_molecule(Molecule::new(Particle::with_position(
            "Si",
            Vector3D::new(2.5, 0.0, 0.0),
        )));

        let report = analysis.analyze(&swapped);

        // Both atoms on sites but wrong species -> replacements
        assert_eq!(report.replacements, 2);
        assert_eq!(report.frenkel_pairs, 0);
    }

    #[test]
    fn damage_report_display() {
        let system = simple_lattice();
        let analysis = DamageAnalysis::new(&system);
        let report = analysis.analyze(&system);
        let display = format!("{report}");
        assert!(display.contains("Frenkel pairs:    0"));
    }

    #[test]
    fn threshold_affects_classification() {
        let system = simple_lattice();
        let mut analysis = DamageAnalysis::new(&system);

        let mut damaged = simple_lattice();
        // Displace by 1.0 Å
        damaged.particles_mut().position[0] = Vector3D::new(1.0, 0.0, 0.0);

        // Default threshold 0.75 -> this is "displaced" but still claims site
        let report = analysis.analyze(&damaged);
        assert_eq!(report.frenkel_pairs, 0);
        assert_eq!(report.displaced, 1);
        assert_eq!(report.undisplaced, 7);
        assert_eq!(report.defects[0].defect_type, DefectType::Displaced);

        // Raise threshold -> classified as undisplaced
        analysis.set_threshold(1.5);
        let report = analysis.analyze(&damaged);
        assert_eq!(report.undisplaced, 8);
        assert_eq!(report.displaced, 0);
    }
}
