// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use soa_derive::soa_zip;

use gumol_core::{Matrix3, System, Vector3D};

/// The `Integrator` trait define integrator interface for molecular dynamics.
/// An integrator is an algorithm responsible for propagating the equations of
/// motion in the system.
pub trait Integrator {
    /// Setup the integrator. This function is called once by every simulation
    /// run.
    fn setup(&mut self, _: &System) {}
    /// Integrate the equations of motion. This is called at every step of the
    /// simulation.
    fn integrate(&mut self, system: &mut System);
}

/// Velocity-Verlet integrator.
///
/// This integrator is time-reversible and symplectic (volume preserving).
pub struct VelocityVerlet {
    /// Timestep for the integrator
    timestep: f64,
    /// Storing the accelerations
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
}

impl VelocityVerlet {
    /// Create a new integrator with a timestep of `timestep`.
    pub fn new(timestep: f64) -> VelocityVerlet {
        VelocityVerlet {
            timestep: timestep,
            accelerations: Vec::new(),
            forces: Vec::new(),
        }
    }
}

impl Integrator for VelocityVerlet {
    fn setup(&mut self, system: &System) {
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
    }

    fn integrate(&mut self, system: &mut System) {
        let dt = self.timestep;

        // Update velocities at t + ∆t/2 and positions at t + ∆t
        for (position, velocity, acceleration) in
            soa_zip!(system.particles_mut(), [mut position, mut velocity], &self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
            *position += velocity * dt;
        }

        system.update_neighbor_list();
        system.forces_into(&mut self.forces);
        // Update accelerations at t + ∆t
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            // Avoid SIGFPE (division by zero) for zero mass particles
            if mass > 0.0 {
                *acceleration = force / mass;
            } else {
                *acceleration = Vector3D::zero();
            }
        }

        // Update velocities at t + ∆t
        for (velocity, acceleration) in
            soa_zip!(system.particles_mut(), [mut velocity], &self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
        }
    }
}

/// Verlet integrator.
///
/// This integrator is time-reversible and symplectic (volume preserving).
pub struct Verlet {
    /// Timestep for the integrator
    timestep: f64,
    /// Previous positions
    prevpos: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
}

impl Verlet {
    /// Create a new integrator with a timestep of `timestep`.
    pub fn new(timestep: f64) -> Verlet {
        Verlet {
            timestep: timestep,
            prevpos: Vec::new(),
            forces: Vec::new(),
        }
    }
}

impl Integrator for Verlet {
    fn setup(&mut self, system: &System) {
        self.prevpos = vec![Vector3D::zero(); system.size()];

        let dt = self.timestep;
        // Approximate the positions at t - ∆t
        for (position, velocity, prevpos) in
            soa_zip!(system.particles(), [position, velocity], &mut self.prevpos)
        {
            *prevpos = position - velocity * dt;
        }
    }

    fn integrate(&mut self, system: &mut System) {
        system.update_neighbor_list();
        system.forces_into(&mut self.forces);
        let dt = self.timestep;
        let dt2 = dt * dt;

        for (position, velocity, mass, prevpos, force) in soa_zip!(
            system.particles_mut(),
            [mut position, mut velocity, mass],
            &mut self.prevpos,
            &self.forces
        ) {
            // Save positions at t
            let tmp = *position;
            // Update positions at t + ∆t
            // Avoid SIGFPE (division by zero) for zero mass particles
            if *mass > 0.0 {
                *position = 2.0 * (*position) - (*prevpos) + dt2 / *mass * force;
            } else {
                *position = 2.0 * (*position) - (*prevpos);
            }
            // Update velocities at t
            *velocity = ((*position) - (*prevpos)) / (2.0 * dt);
            // Update saved position
            *prevpos = tmp;
        }
    }
}

/// Leap-frog integrator.
///
/// This integrator is time-reversible and symplectic (volume preserving).
pub struct LeapFrog {
    /// Timestep for the integrator
    timestep: f64,
    /// Storing the accelerations
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
}

impl LeapFrog {
    /// Create a new integrator with a timestep of `timestep`.
    pub fn new(timestep: f64) -> LeapFrog {
        LeapFrog {
            timestep: timestep,
            accelerations: Vec::new(),
            forces: Vec::new(),
        }
    }
}

impl Integrator for LeapFrog {
    fn setup(&mut self, system: &System) {
        // Compute the initial accelerations so the first position update does
        // not use zero forces
        system.forces_into(&mut self.forces);
        self.accelerations = vec![Vector3D::zero(); system.size()];
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            }
        }
    }

    fn integrate(&mut self, system: &mut System) {
        let dt = self.timestep;
        let dt2 = dt * dt;

        for (position, velocity, acceleration) in
            soa_zip!(system.particles_mut(), [mut position, velocity], &self.accelerations)
        {
            *position += velocity * dt + 0.5 * acceleration * dt2;
        }

        system.update_neighbor_list();
        system.forces_into(&mut self.forces);
        for (velocity, &mass, acceleration, force) in soa_zip!(
            system.particles_mut(),
            [mut velocity, mass],
            &mut self.accelerations,
            &self.forces
        ) {
            // Avoid SIGFPE (division by zero) for zero mass particles
            if mass > 0.0 {
                let new_acceleration = force / mass;
                *velocity += 0.5 * ((*acceleration) + new_acceleration) * dt;
                *acceleration = new_acceleration;
            } else {
                *velocity += 0.5 * (*acceleration) * dt;
            }
        }
    }
}

/// Default isothermal compressibility used by the Berendsen barostats. The
/// value (in gumol internal units) corresponds to water and comes from the
/// DL_POLY source code. It is only correct for water-like systems; use
/// [`BerendsenBarostat::with_compressibility`] /
/// [`AnisoBerendsenBarostat::with_compressibility`] for other materials.
const WATER_COMPRESSIBILITY: f64 = 7372.0;

/// Berendsen barostat integrator based on velocity-Verlet.
///
/// This integrator is **neither** time-reversible nor symplectic.
pub struct BerendsenBarostat {
    /// Timestep for the integrator
    timestep: f64,
    /// Target pressure for the barostat
    pressure: f64,
    /// Barostat time scale, expressed in units of the timestep.
    tau: f64,
    /// Isothermal compressibility of the system (internal units).
    compressibility: f64,
    /// Storing the accelerations
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
    /// Storing the scaling factor
    eta: f64,
}

impl BerendsenBarostat {
    /// Create a new Berendsen barostat with an integration timestep of
    /// `timestep`, and a target pressure of `pressure` and the barostat time
    /// scale `tau`. The isothermal compressibility defaults to the water value;
    /// use [`BerendsenBarostat::with_compressibility`] for other materials.
    pub fn new(timestep: f64, pressure: f64, tau: f64) -> BerendsenBarostat {
        BerendsenBarostat::with_compressibility(timestep, pressure, tau, WATER_COMPRESSIBILITY)
    }

    /// Create a new Berendsen barostat with an explicit isothermal
    /// `compressibility` (in gumol internal units) instead of the water default.
    pub fn with_compressibility(
        timestep: f64,
        pressure: f64,
        tau: f64,
        compressibility: f64,
    ) -> BerendsenBarostat {
        BerendsenBarostat {
            timestep: timestep,
            pressure: pressure,
            tau: tau,
            compressibility: compressibility,
            accelerations: Vec::new(),
            forces: Vec::new(),
            eta: 1.0,
        }
    }
}

impl Integrator for BerendsenBarostat {
    fn setup(&mut self, system: &System) {
        self.accelerations = vec![Vector3D::zero(); system.size()];
    }

    #[allow(clippy::manual_assert)]
    fn integrate(&mut self, system: &mut System) {
        let dt = self.timestep;

        // Update velocities at t + ∆t/2 and positions at t + ∆t
        for (position, velocity, acceleration) in
            soa_zip!(system.particles_mut(), [mut position, mut velocity], &self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
            // Scale all positions
            *position *= self.eta;
            *position += velocity * dt;
        }

        system.cell.scale_mut(self.eta * self.eta * self.eta * Matrix3::one());

        if let Some(maximum_cutoff) = system.maximum_cutoff() {
            if system.cell.lengths().iter().any(|&d| 0.5 * d <= maximum_cutoff) {
                panic!(
                    "Tried to decrease the cell size in Berendesen barostat \
                     but the new size is smaller than the interactions cut off \
                     radius. You can try to increase the cell size or the number \
                     of particles."
                );
            }
        };

        system.update_neighbor_list();
        let eta3 = 1.0 - self.compressibility / self.tau * (self.pressure - system.pressure());
        self.eta = f64::cbrt(eta3);

        system.forces_into(&mut self.forces);
        // Update accelerations at t + ∆t and velocities at t + ∆t
        for (velocity, &mass, acceleration, force) in soa_zip!(
            system.particles_mut(),
            [mut velocity, mass],
            &mut self.accelerations,
            &self.forces
        ) {
            if mass > 0.0 {
                *acceleration = force / mass;
            } else {
                *acceleration = Vector3D::zero();
            }
            *velocity += 0.5 * dt * acceleration;
        }
    }
}

/// Anisotropic Berendsen barostat integrator based on velocity-Verlet.
///
/// This integrator is **neither** time-reversible nor symplectic.
pub struct AnisoBerendsenBarostat {
    /// Timestep for the integrator
    timestep: f64,
    /// Target stress matrix for the barostat
    stress: Matrix3,
    /// Barostat time scale, expressed in units of the timestep
    tau: f64,
    /// Isothermal compressibility of the system (internal units).
    compressibility: f64,
    /// Storing the accelerations
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
    /// Storing the scaling factor
    eta: Matrix3,
}

impl AnisoBerendsenBarostat {
    /// Create a new anisotropic Berendsen barostat with an integration timestep
    /// of `timestep`, and a target stress matrix of `stress` and the barostat
    /// time scale `tau`. The isothermal compressibility defaults to the water
    /// value; use [`AnisoBerendsenBarostat::with_compressibility`] for other
    /// materials.
    pub fn new(timestep: f64, stress: Matrix3, tau: f64) -> AnisoBerendsenBarostat {
        AnisoBerendsenBarostat::with_compressibility(timestep, stress, tau, WATER_COMPRESSIBILITY)
    }

    /// Create a new anisotropic Berendsen barostat with an explicit isothermal
    /// `compressibility` (in gumol internal units) instead of the water default.
    pub fn with_compressibility(
        timestep: f64,
        stress: Matrix3,
        tau: f64,
        compressibility: f64,
    ) -> AnisoBerendsenBarostat {
        AnisoBerendsenBarostat {
            timestep: timestep,
            stress: stress,
            tau: tau,
            compressibility: compressibility,
            accelerations: Vec::new(),
            forces: Vec::new(),
            eta: Matrix3::one(),
        }
    }

    /// Create a new anisotropic Berendsen barostat with an integration timestep
    /// of `timestep`, using an hydrostatic stress matrix corresponding to the
    /// pressure `pressure` and the barostat time scale `tau`.
    pub fn hydrostatic(timestep: f64, pressure: f64, tau: f64) -> AnisoBerendsenBarostat {
        AnisoBerendsenBarostat::new(timestep, pressure * Matrix3::one(), tau)
    }
}

impl Integrator for AnisoBerendsenBarostat {
    fn setup(&mut self, system: &System) {
        self.accelerations = vec![Vector3D::zero(); system.size()];
    }

    #[allow(clippy::manual_assert)]
    fn integrate(&mut self, system: &mut System) {
        let dt = self.timestep;

        // Update velocities at t + ∆t/2 and positions at t + ∆t
        for (position, velocity, acceleration) in
            soa_zip!(system.particles_mut(), [mut position, mut velocity], &self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
            // Scale all positions
            *position = self.eta * (*position);
            *position += velocity * dt;
        }

        system.cell.scale_mut(self.eta);

        if let Some(maximum_cutoff) = system.maximum_cutoff() {
            if system.cell.lengths().iter().any(|&d| 0.5 * d <= maximum_cutoff) {
                panic!(
                    "Tried to decrease the cell size in anisotropic Berendesen \
                     barostat but the new size is smaller than the interactions \
                     cut off radius. You can try to increase the cell size or \
                     the number of particles."
                );
            }
        };

        system.update_neighbor_list();
        let factor = self.timestep * self.compressibility / self.tau;
        self.eta = Matrix3::one() - factor * (self.stress - system.stress());

        // Make the eta matrix symmetric here
        for i in 0..3 {
            for j in 0..i {
                self.eta[i][j] = 0.5 * (self.eta[i][j] + self.eta[j][i]);
                self.eta[j][i] = self.eta[i][j];
            }
        }

        system.forces_into(&mut self.forces);
        // Update accelerations at t + ∆t and velocities at t + ∆t
        for (velocity, &mass, acceleration, force) in soa_zip!(
            system.particles_mut(),
            [mut velocity, mass],
            &mut self.accelerations,
            &self.forces
        ) {
            if mass > 0.0 {
                *acceleration = force / mass;
            } else {
                *acceleration = Vector3D::zero();
            }
            *velocity += 0.5 * dt * acceleration;
        }
    }
}
