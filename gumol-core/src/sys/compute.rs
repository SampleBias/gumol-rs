// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Algorithm to compute physical properties of a System

use std::f64::consts::PI;

use log_once::warn_once;
use rayon::prelude::*;
use soa_derive::soa_zip;

use crate::consts::K_BOLTZMANN;
use crate::{DegreesOfFreedom, System};
use crate::{Matrix3, Vector3D};

use crate::utils::ThreadLocalVec;

/// The `Compute` trait allow to compute properties of a system, without
/// modifying this system. The `Output` type is the type of the computed
/// property.
pub trait Compute {
    /// The data type of the property
    type Output;
    /// Compute the property
    fn compute(&self, system: &System) -> Self::Output;
}

/// Compute all the forces acting on the system, and return a vector of
/// force acting on each particles
pub struct Forces;
impl Compute for Forces {
    type Output = Vec<Vector3D>;
    fn compute(&self, system: &System) -> Vec<Vector3D> {
        let natoms = system.size();
        let (force_capping_enabled, max_force) = system.force_capping_config();

        // Use neighbor list if available, otherwise use naive O(N²) approach
        let mut forces = if let Some(neighbor_list) = system.neighbor_list() {
            // Per-atom parallel iteration: each thread computes the total pair
            // force on a single atom using the per-atom adjacency list. This
            // eliminates thread-local storage, the borrow_mut overhead per pair,
            // and the final reduction step. Each atom writes only to its own
            // output slot, so there is zero contention.
            (0..natoms)
                .into_par_iter()
                .map(|i| {
                    let mut force_i = Vector3D::zero();
                    for &j in neighbor_list.neighbors_of(i) {
                        let path = system.bond_path(i, j);
                        let d = system.nearest_image(i, j);
                        let r = d.norm();
                        if let Some(potential) = system.pair_potential(i, j) {
                            let info = potential.restriction().information(path);
                            if !info.excluded {
                                let dn = d.normalized();
                                force_i += info.scaling * potential.force(r) * dn;
                            }
                        }
                    }
                    force_i
                })
                .collect::<Vec<_>>()
        } else {
            // Original O(N²) approach with Newton's 3rd law
            let thread_local_forces = ThreadLocalVec::with_size(natoms);
            (0..natoms).into_par_iter().for_each(|i| {
                let mut forces = thread_local_forces.borrow_mut();
                let mut force_i = Vector3D::zero();
                for j in (i + 1)..system.size() {
                    let path = system.bond_path(i, j);
                    let d = system.nearest_image(i, j);
                    let dn = d.normalized();
                    let r = d.norm();
                    if let Some(potential) = system.pair_potential(i, j) {
                        let info = potential.restriction().information(path);
                        if !info.excluded {
                            let force = info.scaling * potential.force(r) * dn;
                            force_i += force;
                            forces[j] -= force;
                        }
                    }
                }
                forces[i] += force_i;
            });
            let mut forces = vec![Vector3D::zero(); natoms];
            thread_local_forces.sum_into(&mut forces);
            forces
        };

        for molecule in system.molecules() {
            for bond in molecule.bonds() {
                let (i, j) = (bond.i(), bond.j());
                let d = system.nearest_image(i, j);
                let dn = d.normalized();
                let r = d.norm();
                if let Some(potential) = system.bond_potential(i, j) {
                    let force = potential.force(r) * dn;
                    forces[i] += force;
                    forces[j] -= force;
                }
            }

            for angle in molecule.angles() {
                let (i, j, k) = (angle.i(), angle.j(), angle.k());
                let (theta, d1, d2, d3) = system.angle_and_derivatives(i, j, k);
                if let Some(potential) = system.angle_potential(i, j, k) {
                    let force = potential.force(theta);
                    forces[i] += force * d1;
                    forces[j] += force * d2;
                    forces[k] += force * d3;
                }
            }

            for dihedral in molecule.dihedrals() {
                let (i, j, k, m) = (dihedral.i(), dihedral.j(), dihedral.k(), dihedral.m());
                let (phi, d1, d2, d3, d4) = system.dihedral_and_derivatives(i, j, k, m);
                if let Some(potential) = system.dihedral_potential(i, j, k, m) {
                    let force = potential.force(phi);
                    forces[i] += force * d1;
                    forces[j] += force * d2;
                    forces[k] += force * d3;
                    forces[m] += force * d4;
                }
            }
        }

        if let Some(coulomb) = system.coulomb_potential() {
            coulomb.forces(system, &mut forces);
        }

        for global in system.global_potentials() {
            global.forces(system, &mut forces);
        }

        // Apply force capping if enabled
        if force_capping_enabled {
            use std::sync::atomic::{AtomicUsize, Ordering};
            let capped_count = AtomicUsize::new(0);
            let warning_threshold = 0.9 * max_force;

            forces.par_iter_mut().enumerate().for_each(|(i, force)| {
                let magnitude = force.norm();

                if magnitude > max_force {
                    // Force exceeds cap, scale it down
                    let scale = max_force / magnitude;
                    *force *= scale;
                    let _ = capped_count.fetch_add(1, Ordering::Relaxed);

                    warn_once!(
                        "Capped force {} on particle {} to {} (original: {})",
                        max_force,
                        i,
                        magnitude,
                        magnitude
                    );
                } else if magnitude > warning_threshold {
                    // Log warning using warn_once for thread safety
                    warn_once!(
                        "Warning: Force magnitude {} on particle {} exceeds 90% of cap {}",
                        magnitude,
                        i,
                        max_force
                    );
                }
            });

            let total_capped = capped_count.load(Ordering::Relaxed);
            if total_capped > 0 {
                log::warn!(
                    "Capped {} forces exceeding maximum magnitude {}",
                    total_capped,
                    max_force
                );
            }
        }

        return forces;
    }
}

/// Compute the potential energy of the system
pub struct PotentialEnergy;
impl Compute for PotentialEnergy {
    type Output = f64;
    fn compute(&self, system: &System) -> f64 {
        let evaluator = system.energy_evaluator();

        let mut energy = evaluator.pairs();
        energy += evaluator.pairs_tail();
        energy += evaluator.bonds();
        energy += evaluator.angles();
        energy += evaluator.dihedrals();
        energy += evaluator.coulomb();
        energy += evaluator.global();

        assert!(energy.is_finite(), "Potential energy is infinite!");
        return energy;
    }
}

/// Compute the kinetic energy of the system
///
/// $$ K = \sum_i m_i \vec v_i \cdot \vec v_i $$
pub struct KineticEnergy;
impl Compute for KineticEnergy {
    type Output = f64;
    fn compute(&self, system: &System) -> f64 {
        let mut energy = 0.0;
        for (&mass, velocity) in soa_zip!(system.particles(), [mass, velocity]) {
            energy += 0.5 * mass * velocity.norm2();
        }
        assert!(energy.is_finite(), "Kinetic energy is infinite!");
        return energy;
    }
}

/// Compute the total energy of the system
pub struct TotalEnergy;
impl Compute for TotalEnergy {
    type Output = f64;
    fn compute(&self, system: &System) -> f64 {
        let kinetic = KineticEnergy.compute(system);
        let potential = PotentialEnergy.compute(system);
        return kinetic + potential;
    }
}

/// Compute the instantaneous temperature of the system
///
/// $$ T = \frac {2}{k_B N_f} \sum_i m_i \vec v_i \cdot \vec v_i $$
///
/// where $N_f$ is the number of degrees of freedom in the system, $k_B$ is the
/// Boltzman constant, $m_i$ the mass of particle $i$ and $\vec v_i$ the
/// velocity of particle $i$.
pub struct Temperature;
impl Compute for Temperature {
    type Output = f64;
    fn compute(&self, system: &System) -> f64 {
        let kinetic = KineticEnergy.compute(system);
        let dof = system.degrees_of_freedom() as f64;
        // Avoid SIGFPE (division by zero) when dof is zero
        if dof < 1.0 {
            return 0.0;
        }
        return 2.0 * kinetic / (dof * K_BOLTZMANN);
    }
}

/// Compute the volume of the system
pub struct Volume;
impl Compute for Volume {
    type Output = f64;
    #[inline]
    fn compute(&self, system: &System) -> f64 {
        return system.cell.volume();
    }
}

/// Compute the virial tensor of the system using the atomic definition.
///
/// $$ \underline{W} = \sum_i \vec r_i \otimes \vec f_i - \underline H
///    \frac{\partial U}{\partial \underline H} $$
///
/// where $\underline{H}$ is the unit cell matrix, $\vec f_i$ the force acting
/// on the atom $i$ and $\vec r_i$ the position of the atom $i$
///
/// If all the interactions are pair interactions, this definition reduces to
/// $$ \underline{W} = \sum_i \sum_{j > i} \vec r_{ij} \otimes \vec f_{ij} $$
pub struct AtomicVirial;
impl Compute for AtomicVirial {
    type Output = Matrix3;
    fn compute(&self, system: &System) -> Matrix3 {
        assert!(!system.cell.is_infinite(), "Can not compute virial for infinite cell");

        // Pair potentials contributions
        let pair_virials: Vec<Matrix3> = if let Some(neighbor_list) = system.neighbor_list() {
            // O(N) approach using neighbor list
            neighbor_list
                .pairs()
                .cloned()
                .map(|(i, j)| {
                    let mut local_virial = Matrix3::zero();
                    let path = system.bond_path(i, j);
                    if let Some(potential) = system.pair_potential(i, j) {
                        let info = potential.restriction().information(path);
                        if !info.excluded {
                            let d = system.nearest_image(i, j);
                            local_virial += info.scaling * potential.virial(&d);
                        }
                    }
                    local_virial
                })
                .collect()
        } else {
            // Original O(N²) approach
            (0..system.size())
                .flat_map(|i| {
                    (i + 1..system.size()).map(move |j| {
                        let mut local_virial = Matrix3::zero();
                        let path = system.bond_path(i, j);
                        if let Some(potential) = system.pair_potential(i, j) {
                            let info = potential.restriction().information(path);
                            if !info.excluded {
                                let d = system.nearest_image(i, j);
                                local_virial += info.scaling * potential.virial(&d);
                            }
                        }
                        local_virial
                    })
                })
                .collect()
        };

        let mut virial = pair_virials.into_par_iter().sum();

        // Tail correction for pair potentials contribution
        let volume = system.cell.volume();
        let composition = system.composition();
        for (i, ni) in composition.all_particles() {
            for (j, nj) in composition.all_particles() {
                let two_pi_density = 2.0 * PI * (ni as f64) * (nj as f64) / volume;
                if let Some(potential) = system.interactions().pair((i, j)) {
                    virial += two_pi_density * potential.tail_virial();
                }
            }
        }

        // Bond potentials contributions
        for molecule in system.molecules() {
            for bond in molecule.bonds() {
                let (i, j) = (bond.i(), bond.j());
                let r = system.nearest_image(i, j);
                if let Some(potential) = system.bond_potential(i, j) {
                    virial += potential.virial(&r);
                }
            }
        }

        // Angles and dihedrals potentials do not contribute as they only have
        // an angular part (see DL_POLY 4 manual page 18, or Smith, W., 1993,
        // CCP5 Information Quarterly, 39, 14. 18, 21, 24).

        if let Some(coulomb) = system.coulomb_potential() {
            virial += coulomb.atomic_virial(system);
        }

        for global in system.global_potentials() {
            virial += global.atomic_virial(system);
        }

        return virial;
    }
}

/// Compute the virial tensor of the system using the molecular definition
///
/// This differs from the [`AtomicVirial`](struct.AtomicVirial.html) when using
/// rigid molecules, as it will contains the right contributions of the forces
/// maintaining the molecules rigid without needing to compute them.
///
/// $$ \underline{W} = \sum_i \vec r_i \otimes \vec f_i - \underline H
///    \frac{\partial U}{\partial \underline H} $$
///
/// where $\underline{H}$ is the unit cell matrix, $\vec f_i$ the force acting
/// on the atom $i$ (comprising the force needed to keep the molecules rigid)
/// and $\vec r_i$ the position of the atom $i$
///
/// If all the interactions are pair interaction, this definition reduces to
///
/// $$ \underline{W} = \sum_i \sum_{j > i} \sum_{a \in i} \sum_{b \in i}
///    \frac{\vec r_{ab} \otimes \vec f_{ab}}{r_{ab}^2} \vec r_{ab} \cdot \vec
///    r_{ij} $$
///
/// where $i$ and $j$ run over all the molecules in the system, while $a$ and
/// $b$ run over all the particles in these molecules
pub struct MolecularVirial;
impl Compute for MolecularVirial {
    type Output = Matrix3;
    fn compute(&self, system: &System) -> Matrix3 {
        assert!(!system.cell.is_infinite(), "Can not compute virial for infinite cell");

        // Pair potentials contributions, using the molecular virial definition
        // This is defined in Allen & Tildesley in equations 2.54; 2.61; 2.63.
        let pair_virials = system.molecules().enumerate().par_bridge().map(|(i, molecule_i)| {
            let mut local_virial = Matrix3::zero();
            let ri = molecule_i.center_of_mass();

            for molecule_j in system.molecules().skip(i + 1) {
                let rj = molecule_j.center_of_mass();
                let mut r_ij = ri - rj;
                system.cell.vector_image(&mut r_ij);

                for part_a in molecule_i.indexes() {
                    for part_b in molecule_j.indexes() {
                        let path = system.bond_path(part_a, part_b);
                        let r_ab = system.nearest_image(part_a, part_b);
                        if let Some(potential) = system.pair_potential(part_a, part_b) {
                            let info = potential.restriction().information(path);
                            if !info.excluded {
                                let w_ab = info.scaling * potential.virial(&r_ab);
                                let norm2 = r_ab.norm2();
                                // Avoid SIGFPE (division by zero) for overlapping particles
                                if norm2 < 1e-20 {
                                    continue;
                                }
                                local_virial += w_ab * (r_ab * r_ij) / norm2;
                            }
                        }
                    }
                }
            }
            return local_virial;
        });
        let mut virial = pair_virials.sum();

        // Tail correction for pair potentials contribution
        let volume = system.cell.volume();
        let composition = system.composition();
        for (i, ni) in composition.all_particles() {
            for (j, nj) in composition.all_particles() {
                let two_pi_density = 2.0 * PI * (ni as f64) * (nj as f64) / volume;
                if let Some(potential) = system.interactions().pair((i, j)) {
                    virial += two_pi_density * potential.tail_virial();
                }
            }
        }

        // Bond potentials contributions
        for molecule in system.molecules() {
            for bond in molecule.bonds() {
                let (i, j) = (bond.i(), bond.j());
                let r = system.nearest_image(i, j);
                if let Some(potential) = system.bond_potential(i, j) {
                    let w = potential.virial(&r);
                    if w.norm() > 1e-30 {
                        // Use the same sorting as interactions
                        let name_i = &system.particles().name[i];
                        let name_j = &system.particles().name[j];
                        let (name_i, name_j) = if name_i < name_j {
                            (name_i, name_j)
                        } else {
                            (name_j, name_i)
                        };
                        warn_once!(
                            "Ignoring non null bond potential ({}, {}) in molecular virial",
                            name_i,
                            name_j
                        );
                    }
                }
            }
        }

        // Angles and dihedrals potentials do not contribute as they only have
        // an angular part (see DL_POLY 4 manual page 18, or Smith, W., 1993,
        // CCP5 Information Quarterly, 39, 14. 18, 21, 24).

        if let Some(coulomb) = system.coulomb_potential() {
            virial += coulomb.molecular_virial(system);
        }

        for global in system.global_potentials() {
            virial += global.molecular_virial(system);
        }

        return virial;
    }
}

/// Compute the virial tensor of the system, picking between [`AtomicVirial`]
/// and [`MolecularVirial`] depending on the number of degrees of freedom
/// simulated on the system.
///
/// [`AtomicVirial`]: struct.AtomicVirial.html
/// [`MolecularVirial`]: struct.MolecularVirial.html
pub struct Virial;
impl Compute for Virial {
    type Output = Matrix3;
    fn compute(&self, system: &System) -> Matrix3 {
        match system.simulated_degrees_of_freedom {
            DegreesOfFreedom::Molecules => MolecularVirial.compute(system),
            DegreesOfFreedom::Particles | DegreesOfFreedom::Frozen(_) => {
                AtomicVirial.compute(system)
            }
        }
    }
}

/// Compute the pressure of the system using the virial definition, at a given
/// temperature.
///
/// $$ p = \frac{N_f k_B T}{3 V} + \frac{Tr(\underline{W})}{3V} $$
///
/// where $N_f$ is the number of degrees of freedom in the system, $k_B$ is the
/// Boltzman constant, $T$ the temperature, $V$ the simulation volume, $Tr$ is
/// the matricial trace, and $\underline{W}$ the [`Virial`].
///
/// [`Virial`]: struct.Virial.html
pub struct PressureAtTemperature {
    /// Temperature for the pressure computation
    pub temperature: f64,
}

impl Compute for PressureAtTemperature {
    type Output = f64;
    fn compute(&self, system: &System) -> f64 {
        assert!(!system.cell.is_infinite(), "Can not compute pressure for infinite cell");
        assert!(self.temperature >= 0.0);
        let virial = system.virial().trace();
        let volume = system.volume();
        // Avoid SIGFPE (division by zero) for zero or negative volume
        if volume <= 0.0 {
            return 0.0;
        }
        let dof = system.degrees_of_freedom() as f64;
        return (dof * K_BOLTZMANN * self.temperature + virial) / (3.0 * volume);
    }
}

/// Compute the pressure of the system using the virial definition.
///
/// $$ p = \sum_i m_i \vec v_i \cdot \vec v_i + \frac{Tr(\underline{W})}{3V} $$
///
/// where $m_i$ is the mass of particle $i$, $\vec v_i$ the velocity of particle
/// $i$, $V$ the simulation volume, $Tr$ is the matricial trace, and
/// $\underline{W}$ the [`Virial`].
///
/// [`Virial`]: struct.Virial.html
pub struct Pressure;
impl Compute for Pressure {
    type Output = f64;
    fn compute(&self, system: &System) -> f64 {
        let pressure = PressureAtTemperature {
            temperature: system.temperature(),
        };
        return pressure.compute(system);
    }
}

/// Compute the stress tensor of the system from the virial definition, at the
/// given temperature.
///
/// $$ \underline{\sigma} = \frac{1}{V} \left(\frac{N_f}{3} k_B T \space
///    \underline{1} + \underline{W} \right) $$
///
/// where $N_f$ is the number of degrees of freedom in the system, $k_B$ is the
/// Boltzman constant, $T$ the temperature, $V$ the simulation volume, $Tr$ is
/// the matricial trace, and $\underline{W}$ the [`Virial`].
pub struct StressAtTemperature {
    /// Temperature for the stress tensor computation
    pub temperature: f64,
}

impl Compute for StressAtTemperature {
    type Output = Matrix3;
    fn compute(&self, system: &System) -> Matrix3 {
        assert!(self.temperature >= 0.0);
        assert!(!system.cell.is_infinite(), "Can not compute stress for infinite cell");
        let virial = system.virial();
        let volume = system.volume();
        // Avoid SIGFPE (division by zero) for zero or negative volume
        if volume <= 0.0 {
            return Matrix3::zero();
        }
        let dof = system.degrees_of_freedom() as f64;
        let kinetic = dof / 3.0 * K_BOLTZMANN * self.temperature * Matrix3::one();
        return (kinetic + virial) / volume;
    }
}

/// Compute the stress tensor of the system from the virial definition
///
/// $$ \underline{\sigma} = \frac{1}{V} \left( \sum_i m_i \vec v_i \otimes \vec v_i + \underline{W} \right) $$
///
/// where $N_f$ is the number of degrees of freedom in the system, $k_B$ is the
/// Boltzman constant, $T$ the instantaneous system temperature, $V$ the
/// simulation volume, $Tr$ is the matricial trace, and $\underline{W}$ is
/// [`Virial`].
pub struct Stress;
impl Compute for Stress {
    type Output = Matrix3;
    fn compute(&self, system: &System) -> Matrix3 {
        assert!(!system.cell.is_infinite(), "Can not compute stress for infinite cell");

        let mut kinetic = Matrix3::zero();
        for (&mass, velocity) in soa_zip!(system.particles(), [mass, velocity]) {
            kinetic += mass * velocity.tensorial(velocity);
        }

        let volume = system.volume();
        let virial = system.virial();
        return (kinetic + virial) / volume;
    }
}
