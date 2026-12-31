// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use soa_derive::soa_zip;

use super::{Minimizer, Tolerance};
use crate::SimulationError;
use gumol_core::{units, DegreesOfFreedom, System};

const MAX_LINE_SEARCH_HALVINGS: usize = 64;

/// Steepest descent minimization algorithm.
///
/// This method propagates the system along the gradient of energy to find a
/// minimum. Although easy to use, it will not converge in all situations.
pub struct SteepestDescent {
    /// Damping factor
    gamma: f64,
    /// Reusable buffer for force computations
    forces: Vec<gumol_core::Vector3D>,
}

impl SteepestDescent {
    /// Create a new `SteepestDescent` minimizer
    pub fn new() -> SteepestDescent {
        SteepestDescent {
            gamma: units::from(0.1, "fs^2/u").expect("bad unit"),
            forces: Vec::new(),
        }
    }
}

impl Minimizer for SteepestDescent {
    fn degrees_of_freedom(&self, _: &System) -> DegreesOfFreedom {
        DegreesOfFreedom::Particles
    }

    fn minimize(&mut self, system: &mut System) -> Tolerance {
        self.try_minimize(system).unwrap_or_else(|error| panic!("{error}"))
    }

    fn try_minimize(&mut self, system: &mut System) -> Result<Tolerance, SimulationError> {
        // Store the current coordinates and validate finiteness before energy/force evaluation.
        let prevpos = system.particles().position.to_vec();
        for (i, pos) in prevpos.iter().enumerate() {
            if !pos[0].is_finite() || !pos[1].is_finite() || !pos[2].is_finite() {
                return Err(SimulationError::Integration(format!(
                    "steepest descent encountered non-finite coordinate at atom {i}"
                )));
            }
        }

        let mut gamma_changed = false;
        system.update_neighbor_list();
        system.try_forces_into(&mut self.forces)?;
        for (i, force) in self.forces.iter().enumerate() {
            if !force[0].is_finite() || !force[1].is_finite() || !force[2].is_finite() {
                return Err(SimulationError::Integration(format!(
                    "steepest descent encountered non-finite initial force at atom {i}"
                )));
            }
        }
        let initial_energy = system.potential_energy();
        if !initial_energy.is_finite() {
            return Err(SimulationError::Integration(
                "steepest descent encountered non-finite initial potential energy".into(),
            ));
        }
        let mut energy = initial_energy;
        let mut accepted = false;
        // Update coordinates, reducing gamma until we find a configuration of
        // lower energy (bounded to prevent infinite stalling on flat/NaN surfaces).
        for _ in 0..MAX_LINE_SEARCH_HALVINGS {
            for (position, prevpos, force) in
                soa_zip!(system.particles_mut(), [mut position], &prevpos, &self.forces)
            {
                *position = prevpos + self.gamma * force;
            }

            system.update_neighbor_list();
            energy = system.potential_energy();
            if energy.is_finite() && energy <= initial_energy {
                accepted = true;
                break;
            }
            self.gamma /= 2.0;
            gamma_changed = true;
            if self.gamma <= 1e-30 {
                break;
            }
        }

        if !accepted {
            for (position, prev) in system.positions_mut().iter_mut().zip(&prevpos) {
                *position = *prev;
            }
            system.update_neighbor_list();
            return Err(SimulationError::Integration(format!(
                "steepest descent line search failed to decrease energy from {initial_energy:.6e} (last energy {energy:.6e}, gamma={:.3e})",
                self.gamma
            )));
        }

        // If we had a successful iteration without needing to reduce gamma,
        // we can increase it slightly
        if !gamma_changed {
            self.gamma *= 1.1;
        }

        // Recompute the forces at the accepted position so the convergence
        // metric reflects the final configuration, not the starting one
        system.try_forces_into(&mut self.forces)?;
        let mut max_force2 = 0.0_f64;
        for (i, force) in self.forces.iter().enumerate() {
            let f2 = force.norm2();
            if !f2.is_finite() {
                return Err(SimulationError::Integration(format!(
                    "steepest descent encountered non-finite force at atom {i}"
                )));
            }
            if f2 > max_force2 {
                max_force2 = f2;
            }
        }
        Ok(Tolerance {
            energy,
            force2: max_force2,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Harmonic, PairInteraction};
    use gumol_core::{Molecule, Particle, System, UnitCell};

    use crate::min::Minimization;
    use crate::propagator::Propagator;

    use approx::assert_relative_eq;

    fn testing_system() -> System {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        system.add_molecule(Molecule::new(Particle::with_position("Cl", [0.0, 0.0, 0.0].into())));
        system.add_molecule(Molecule::new(Particle::with_position("Cl", [0.0, 0.0, 2.0].into())));

        let pair = PairInteraction::new(Box::new(Harmonic { x0: 2.3, k: 0.1 }), 10.0);
        system.set_pair_potential(("Cl", "Cl"), pair);
        return system;
    }

    #[test]
    fn minization() {
        let mut system = testing_system();

        let mut minization = Minimization::new(
            Box::new(SteepestDescent::new()),
            Tolerance {
                energy: 1e-10,
                force2: 1e-10,
            },
        );
        for _ in 0..100 {
            minization.propagate(&mut system);
        }
        assert!(minization.converged());
        assert_relative_eq!(system.distance(0, 1), 2.3, epsilon = 1e-3);
    }
}
