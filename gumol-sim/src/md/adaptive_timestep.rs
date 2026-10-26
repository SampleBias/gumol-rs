// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Adaptive timestep integrator for radiation cascade simulations.
//!
//! During a radiation cascade, particle velocities span many orders of
//! magnitude: the primary knock-on atom (PKA) may be moving at hundreds
//! of eV while thermal atoms are at fractions of an eV. A fixed timestep
//! small enough for the PKA wastes computation during the thermal phase.
//!
//! This integrator wraps velocity-Verlet with an adaptive timestep that
//! shrinks when fast particles are present and grows during thermal
//! equilibration, bounded by `[dt_min, dt_max]`.

use soa_derive::soa_zip;

use gumol_core::{System, Vector3D};

use super::Integrator;

/// Velocity-Verlet integrator with adaptive timestep control.
///
/// The timestep is adjusted each step based on the maximum particle
/// displacement criterion:
///
/// Choose the largest step below `dt_max` satisfying
/// `v_max * dt + a_max * dt² / 2 <= max_displacement`, then limit its growth
/// relative to the previous step. This bounds the Verlet position update
/// even for particles initially at rest.
///
/// If satisfying the bound requires a step below `dt_min`, integration fails
/// with a diagnostic instead of silently violating the displacement limit.
///
/// # Example
///
/// ```ignore
/// use gumol_sim::md::AdaptiveTimestep;
///
/// // dt_max=1.0 fs, dt_min=0.001 fs, max displacement=0.03 Å
/// let integrator = AdaptiveTimestep::new(1.0, 0.001, 0.03);
/// ```
pub struct AdaptiveTimestep {
    /// Maximum timestep (fs)
    dt_max: f64,
    /// Minimum timestep (fs)
    dt_min: f64,
    /// Maximum allowed displacement per step (Angstroms)
    max_displacement: f64,
    /// Current timestep (fs)
    current_dt: f64,
    /// Stored accelerations from previous step
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
    /// Growth factor when timestep can increase (per step)
    growth_factor: f64,
}

impl AdaptiveTimestep {
    /// Create a new adaptive timestep integrator.
    ///
    /// # Arguments
    /// * `dt_max` - Maximum timestep in femtoseconds
    /// * `dt_min` - Minimum timestep in femtoseconds
    /// * `max_displacement` - Maximum allowed particle displacement per step (Angstroms).
    ///   Typical value: 0.01-0.05 Å for radiation cascades.
    pub fn new(dt_max: f64, dt_min: f64, max_displacement: f64) -> AdaptiveTimestep {
        assert!(dt_max.is_finite() && dt_max > 0.0, "dt_max must be finite and positive");
        assert!(dt_min.is_finite() && dt_min > 0.0, "dt_min must be finite and positive");
        assert!(dt_min <= dt_max, "dt_min must be <= dt_max");
        assert!(
            max_displacement.is_finite() && max_displacement > 0.0,
            "max_displacement must be finite and positive"
        );
        AdaptiveTimestep {
            dt_max,
            dt_min,
            max_displacement,
            current_dt: dt_max,
            accelerations: Vec::new(),
            forces: Vec::new(),
            growth_factor: 1.05,
        }
    }

    /// Set the growth factor for timestep recovery (default: 1.05).
    ///
    /// After the timestep is reduced, it grows back by this factor each
    /// step until it reaches `dt_max`.
    pub fn set_growth_factor(&mut self, factor: f64) {
        assert!(factor.is_finite() && factor > 1.0, "Growth factor must be finite and > 1.0");
        self.growth_factor = factor;
    }

    /// Get the current adaptive timestep value.
    pub fn current_dt(&self) -> f64 {
        self.current_dt
    }

    /// Compute the adaptive timestep based on current system state.
    fn compute_dt(&self, system: &System) -> f64 {
        let mut v_max_sq = 0.0_f64;
        for velocity in system.particles().velocity {
            v_max_sq = v_max_sq.max(velocity.norm2());
        }

        let v_max = v_max_sq.sqrt();
        let a_max = self.accelerations.iter().map(|a| a.norm()).fold(0.0_f64, f64::max);
        // Solve v*dt + a*dt²/2 <= d. This form avoids cancellation when a is small.
        let denominator = v_max + (v_max * v_max + 2.0 * a_max * self.max_displacement).sqrt();
        let desired = if denominator > 0.0 {
            (2.0 * self.max_displacement / denominator).min(self.dt_max)
        } else {
            self.dt_max
        };
        assert!(desired >= self.dt_min,
            "adaptive timestep displacement limit requires dt={} fs below dt_min={} fs; reduce dt_min",
            desired, self.dt_min);
        desired
    }
}

impl Integrator for AdaptiveTimestep {
    fn timestep_fs(&self) -> Option<f64> {
        Some(self.current_dt)
    }
    fn setup(&mut self, system: &mut System) {
        // Compute the initial accelerations so the first half-kick does not
        // use zero forces
        system.forces_into(&mut self.forces);
        self.accelerations = vec![Vector3D::zero(); system.size()];
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            }
        }
        self.current_dt = self.dt_max;
    }

    fn integrate(&mut self, system: &mut System) {
        // Compute adaptive dt BEFORE integration
        let dt_desired = self.compute_dt(system);
        // Smooth growth: don't jump from small to large dt instantly
        self.current_dt = dt_desired.min(self.current_dt * self.growth_factor);
        self.current_dt = self.current_dt.clamp(self.dt_min, self.dt_max);

        let dt = self.current_dt;

        // Velocity-Verlet step 1: update velocities half-step and positions
        for (position, velocity, acceleration) in
            soa_zip!(system.particles_mut(), [mut position, mut velocity], &self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
            *position += velocity * dt;
        }

        system.update_neighbor_list();
        system.forces_into(&mut self.forces);

        // Step 2: update accelerations and velocities
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            } else {
                *acceleration = Vector3D::zero();
            }
        }

        for (velocity, acceleration) in
            soa_zip!(system.particles_mut(), [mut velocity], &self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle, System, UnitCell};

    #[test]
    fn displacement_limit_includes_acceleration_at_rest() {
        let mut integrator = AdaptiveTimestep::new(1.0, 0.001, 0.03);
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::new("Ar")));
        integrator.accelerations = vec![Vector3D::new(100.0, 0.0, 0.0)];
        let dt = integrator.compute_dt(&system);
        assert!(0.5 * 100.0 * dt * dt <= 0.03 * (1.0 + 1e-12));
        system.particles_mut().velocity[0] = Vector3D::new(1.0, 0.0, 0.0);
        let dt = integrator.compute_dt(&system);
        assert!(dt + 0.5 * 100.0 * dt * dt <= 0.03 * (1.0 + 1e-12));
    }

    #[test]
    fn adaptive_timestep_basic() {
        let mut integrator = AdaptiveTimestep::new(1.0, 0.001, 0.03);
        assert_eq!(integrator.current_dt(), 1.0);

        let mut system = System::with_cell(UnitCell::cubic(50.0));
        let mut p1 = Particle::new("Ar");
        p1.position = Vector3D::new(10.0, 10.0, 10.0);
        p1.mass = 39.948;
        system.add_molecule(Molecule::new(p1));

        integrator.setup(&mut system);

        // With zero velocity, dt should be dt_max
        integrator.integrate(&mut system);
        assert_eq!(integrator.current_dt(), 1.0);
    }

    #[test]
    fn adaptive_timestep_reduces_for_fast_particles() {
        let mut integrator = AdaptiveTimestep::new(1.0, 0.00001, 0.03);

        let mut system = System::with_cell(UnitCell::cubic(50.0));
        let mut p1 = Particle::new("Ar");
        p1.position = Vector3D::new(25.0, 25.0, 25.0);
        p1.mass = 39.948;
        system.add_molecule(Molecule::new(p1));

        integrator.setup(&mut system);

        // Give atom a high velocity (simulating PKA)
        system.particles_mut().velocity[0] = Vector3D::new(100.0, 0.0, 0.0);

        integrator.integrate(&mut system);

        // dt should be much smaller than dt_max
        // v_max = 100, max_disp = 0.03 -> dt_velocity = 0.0003
        assert!(integrator.current_dt() < 0.01);
    }

    #[test]
    fn adaptive_timestep_recovers() {
        let mut integrator = AdaptiveTimestep::new(1.0, 0.00001, 0.03);

        let mut system = System::with_cell(UnitCell::cubic(50.0));
        let mut p1 = Particle::new("Ar");
        p1.position = Vector3D::new(25.0, 25.0, 25.0);
        p1.mass = 39.948;
        system.add_molecule(Molecule::new(p1));

        integrator.setup(&mut system);

        // Fast particle
        system.particles_mut().velocity[0] = Vector3D::new(100.0, 0.0, 0.0);
        integrator.integrate(&mut system);
        let dt_small = integrator.current_dt();

        // Now slow it down
        system.particles_mut().velocity[0] = Vector3D::new(0.001, 0.0, 0.0);
        for _ in 0..200 {
            integrator.integrate(&mut system);
        }

        // Should have recovered toward dt_max
        assert!(integrator.current_dt() > dt_small * 2.0);
    }

    #[test]
    #[should_panic(expected = "below dt_min")]
    fn displacement_bound_is_not_silently_clamped_to_dt_min() {
        let mut system = System::with_cell(UnitCell::cubic(50.0));
        let mut particle = Particle::new("Ar");
        particle.velocity = Vector3D::new(100.0, 0.0, 0.0);
        system.add_molecule(Molecule::new(particle));
        let mut integrator = AdaptiveTimestep::new(1.0, 0.001, 0.03);
        integrator.setup(&mut system);
        integrator.integrate(&mut system);
    }

    #[test]
    #[should_panic(expected = "dt_min must be <= dt_max")]
    fn adaptive_timestep_invalid_range() {
        let _ = AdaptiveTimestep::new(0.001, 1.0, 0.03);
    }
}
