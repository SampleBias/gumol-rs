// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use crate::propagator::{Propagator, TemperatureStrategy};
use gumol_core::{DegreesOfFreedom, System};

use super::VelocityVerlet;
use super::{CSVRRandomState, Control, Integrator, Thermostat};

/// Molecular Dynamics propagator for the simulation.
pub struct MolecularDynamics {
    /// The integrator we should use to propagate the equations of motion.
    integrator: Box<dyn Integrator>,
    /// Optional thermostat algorithm
    thermostat: Option<Box<dyn Thermostat>>,
    /// Control algorithms in the simulation.
    controls: Vec<Box<dyn Control>>,
}

impl MolecularDynamics {
    /// Create a new `MolecularDynamics` propagator using a `VelocityVerlet`
    /// integrator.
    pub fn new(dt: f64) -> MolecularDynamics {
        MolecularDynamics::from_integrator(Box::new(VelocityVerlet::new(dt)))
    }

    /// Create a new `MolecularDynamics` propagator using the specified
    /// `integrator`.
    pub fn from_integrator(integrator: Box<dyn Integrator>) -> MolecularDynamics {
        MolecularDynamics {
            integrator: integrator,
            thermostat: None,
            controls: Vec::new(),
        }
    }

    /// Add a control algorithm to the internal list of controls.
    pub fn add_control(&mut self, control: Box<dyn Control>) {
        self.controls.push(control);
    }

    /// Set the thermostat to use with this simulation
    pub fn set_thermostat(&mut self, thermostat: Box<dyn Thermostat>) {
        self.thermostat = Some(thermostat);
    }

    /// Capture the CSVR random stream; this is not a complete MD checkpoint.
    pub fn csvr_random_state(&self) -> Result<CSVRRandomState, &'static str> {
        self.thermostat.as_ref().ok_or("MD has no thermostat")?.csvr_random_state()
    }

    /// Restore the CSVR stream after the caller verifies the simulation settings.
    pub fn restore_csvr_random_state(
        &mut self,
        state: &CSVRRandomState,
    ) -> Result<(), &'static str> {
        self.thermostat
            .as_mut()
            .ok_or("MD has no thermostat")?
            .restore_csvr_random_state(state)
    }
}

impl Propagator for MolecularDynamics {
    fn csvr_random_state(&self) -> Result<CSVRRandomState, &'static str> {
        MolecularDynamics::csvr_random_state(self)
    }

    fn restore_csvr_random_state(&mut self, state: &CSVRRandomState) -> Result<(), &'static str> {
        MolecularDynamics::restore_csvr_random_state(self, state)
    }

    fn timestep_fs(&self) -> Option<f64> {
        self.integrator.timestep_fs()
    }
    fn temperature_strategy(&self) -> TemperatureStrategy {
        TemperatureStrategy::Velocities
    }

    fn degrees_of_freedom(&self, system: &System) -> DegreesOfFreedom {
        let frozen = self.integrator.constrained_degrees_of_freedom(system);
        if frozen == 0 {
            DegreesOfFreedom::Particles
        } else {
            DegreesOfFreedom::Frozen(frozen)
        }
    }

    fn prefers_neighbor_list(&self) -> bool {
        true
    }

    fn setup(&mut self, system: &mut System) {
        self.integrator.setup(system);
        for control in &mut self.controls {
            control.setup(system);
        }
    }

    fn propagate(&mut self, system: &mut System) {
        self.integrator.integrate(system);

        if let Some(ref mut thermostat) = self.thermostat {
            thermostat.apply(system);
        }

        for control in &mut self.controls {
            control.control(system);
        }
    }

    fn finish(&mut self, system: &System) {
        for control in &mut self.controls {
            control.finish(system);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::{BerendsenThermostat, CSVRThermostat};
    use gumol_core::{Molecule, Particle};

    #[test]
    fn boxed_csvr_stream_can_resume_force_free_dynamics() {
        let mut system = System::new();
        for velocity in [[0.01, 0.02, 0.03], [-0.02, 0.03, 0.01]] {
            let mut particle = Particle::new("Ar");
            particle.velocity = velocity.into();
            system.add_molecule(Molecule::new(particle));
        }
        let mut first = MolecularDynamics::new(1.0);
        first.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 17)));
        first.setup(&mut system);
        for _ in 0..10 {
            first.propagate(&mut system);
        }
        let json = first.csvr_random_state().unwrap().to_json();
        let mut resumed_system = system.clone();
        let mut resumed = MolecularDynamics::new(1.0);
        resumed.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 99)));
        resumed.setup(&mut resumed_system);
        resumed
            .restore_csvr_random_state(&CSVRRandomState::from_json(&json).unwrap())
            .unwrap();
        for _ in 0..20 {
            first.propagate(&mut system);
            resumed.propagate(&mut resumed_system);
            assert_eq!(system.particles().position, resumed_system.particles().position);
            assert_eq!(system.particles().velocity, resumed_system.particles().velocity);
        }
        let mut unsupported = MolecularDynamics::new(1.0);
        assert!(unsupported.csvr_random_state().is_err());
        unsupported.set_thermostat(Box::new(BerendsenThermostat::new(300.0, 100.0)));
        assert!(unsupported.csvr_random_state().is_err());
        assert!(unsupported
            .restore_csvr_random_state(&CSVRRandomState::from_json(&json).unwrap())
            .is_err());
    }
}
