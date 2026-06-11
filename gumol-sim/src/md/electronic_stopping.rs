// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Electronic stopping power for radiation cascade simulations.
//!
//! In a radiation cascade, fast-moving atoms lose energy not only through
//! nuclear collisions (handled by potentials like ZBL) but also through
//! inelastic interactions with the electronic subsystem. This manifests as
//! a velocity-dependent friction force applied to atoms whose kinetic energy
//! exceeds a threshold.
//!
//! The Lindhard-Scharff low-energy model is used:
//!
//! $$ F_{\text{stop}} = -\beta \, v $$
//!
//! where $\beta$ is the electronic stopping coefficient and $v$ is the
//! atom velocity. The friction is only applied when the atom's kinetic
//! energy exceeds a configurable threshold (typically ~10 eV), below which
//! electronic stopping is negligible.

use soa_derive::soa_zip;

use gumol_core::System;

use super::Control;

/// Electronic stopping power control algorithm.
///
/// Applies a velocity-dependent friction to atoms moving faster than a
/// kinetic energy threshold, modeling energy loss to the electronic subsystem
/// during radiation cascades.
///
/// # Example
///
/// ```ignore
/// use gumol_sim::md::ElectronicStopping;
///
/// // For silicon (Z=14), typical stopping coefficient ~1.2 eV·ps/Å²
/// let stopping = ElectronicStopping::new(1.2e-4, 10.0);
/// md.add_control(Box::new(stopping));
/// ```
pub struct ElectronicStopping {
    /// Stopping coefficient β in internal units (amu/fs).
    /// F_stop = -β * v, where v is velocity.
    beta: f64,
    /// Kinetic energy threshold (internal units) below which stopping is off.
    /// Per-atom: 0.5 * m * v² must exceed this to apply stopping.
    ke_threshold: f64,
    /// Per-atom stopping coefficients (if different species need different β).
    /// If empty, the uniform `beta` is used for all atoms.
    per_atom_beta: Vec<f64>,
    /// Integration timestep (fs) of the simulation this control is attached
    /// to. The friction is integrated over this physical time, so the energy
    /// loss is independent of how many MD steps are taken.
    dt: f64,
    /// Count of atoms with stopping applied (for diagnostics)
    affected_count: usize,
}

impl ElectronicStopping {
    /// Create a new electronic stopping control with uniform coefficient.
    ///
    /// # Arguments
    /// * `beta` - Stopping coefficient in internal units (amu/fs).
    ///   Typical values: 1e-5 to 1e-3 for common materials.
    /// * `ke_threshold` - Minimum per-atom kinetic energy (internal units)
    ///   for stopping to be applied.
    pub fn new(beta: f64, ke_threshold: f64) -> ElectronicStopping {
        ElectronicStopping::with_timestep(beta, ke_threshold, 1.0)
    }

    /// Create a new electronic stopping control with uniform coefficient and
    /// an explicit integration timestep `dt` (in fs). The friction is applied
    /// as `v *= exp(-β·dt/m)`, so the energy loss depends on physical time
    /// instead of the number of MD steps.
    pub fn with_timestep(beta: f64, ke_threshold: f64, dt: f64) -> ElectronicStopping {
        assert!(beta > 0.0, "Electronic stopping coefficient must be positive");
        assert!(ke_threshold >= 0.0, "Kinetic energy threshold must be non-negative");
        assert!(dt > 0.0, "Timestep must be positive");
        ElectronicStopping {
            beta,
            ke_threshold,
            per_atom_beta: Vec::new(),
            dt,
            affected_count: 0,
        }
    }

    /// Create electronic stopping with per-atom coefficients.
    ///
    /// Allows different stopping power for different atomic species (e.g.,
    /// heavier atoms have different stopping in a given medium).
    pub fn with_per_atom_beta(per_atom_beta: Vec<f64>, ke_threshold: f64) -> ElectronicStopping {
        assert!(ke_threshold >= 0.0, "Kinetic energy threshold must be non-negative");
        for &b in &per_atom_beta {
            assert!(b >= 0.0, "Per-atom stopping coefficients must be non-negative");
        }
        ElectronicStopping {
            beta: 0.0,
            ke_threshold,
            per_atom_beta,
            dt: 1.0,
            affected_count: 0,
        }
    }

    /// Set the integration timestep (in fs) over which the friction is
    /// integrated. Call this every step when used with an adaptive-timestep
    /// integrator so the energy loss tracks the actual physical time.
    pub fn set_timestep(&mut self, dt: f64) {
        assert!(dt > 0.0, "Timestep must be positive");
        self.dt = dt;
    }

    /// Get the number of atoms that had stopping applied in the last step.
    pub fn affected_count(&self) -> usize {
        self.affected_count
    }
}

impl Control for ElectronicStopping {
    fn control(&mut self, system: &mut System) {
        self.affected_count = 0;
        let use_per_atom = !self.per_atom_beta.is_empty();

        for (i, (&mass, velocity)) in
            soa_zip!(system.particles_mut(), [mass, mut velocity]).enumerate()
        {
            let v2 = velocity.norm2();
            let ke = 0.5 * mass * v2;

            if ke > self.ke_threshold && v2 > 1e-30 {
                let beta = if use_per_atom {
                    self.per_atom_beta.get(i).copied().unwrap_or(self.beta)
                } else {
                    self.beta
                };

                if beta > 0.0 {
                    // Integrate dv/dt = -(β/m) v exactly over the timestep:
                    // v(t + dt) = v(t) * exp(-β·dt/m). This makes the energy
                    // loss depend on physical time, not on the number of MD
                    // steps, and can never reverse the velocity.
                    *velocity *= f64::exp(-beta * self.dt / mass);
                    self.affected_count += 1;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle, System, UnitCell, Vector3D};

    #[test]
    fn electronic_stopping_basic() {
        let mut system = System::with_cell(UnitCell::cubic(50.0));
        let mut p1 = Particle::new("Si");
        p1.position = Vector3D::new(10.0, 10.0, 10.0);
        p1.mass = 28.0;
        system.add_molecule(Molecule::new(p1));

        // Give it a high velocity
        system.particles_mut().velocity[0] = Vector3D::new(10.0, 0.0, 0.0);

        let ke_before = 0.5 * 28.0 * 100.0; // 1400

        let mut stopping = ElectronicStopping::new(1.0, 0.0);
        stopping.control(&mut system);

        let v_after = system.particles().velocity[0];
        let ke_after = 0.5 * 28.0 * v_after.norm2();

        // Energy should decrease
        assert!(ke_after < ke_before);
        // Velocity direction preserved
        assert!(v_after[0] > 0.0);
        assert_eq!(stopping.affected_count(), 1);
    }

    #[test]
    fn electronic_stopping_threshold() {
        let mut system = System::with_cell(UnitCell::cubic(50.0));
        let mut p1 = Particle::new("Si");
        p1.position = Vector3D::new(10.0, 10.0, 10.0);
        p1.mass = 28.0;
        system.add_molecule(Molecule::new(p1));

        // Low velocity - below threshold
        system.particles_mut().velocity[0] = Vector3D::new(0.001, 0.0, 0.0);
        let v_before = system.particles().velocity[0];

        let mut stopping = ElectronicStopping::new(1.0, 100.0);
        stopping.control(&mut system);

        // Velocity unchanged - below threshold
        let v_after = system.particles().velocity[0];
        assert_eq!(v_before, v_after);
        assert_eq!(stopping.affected_count(), 0);
    }
}
