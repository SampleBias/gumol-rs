// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use crate::propagator::{Propagator, TemperatureStrategy};
use gumol_core::{DegreesOfFreedom, System};

use super::VelocityVerlet;
use super::{CSVRRandomState, Control, Integrator, Thermostat};
use super::{ExperimentalMolecularMonteCarloBarostat, MolecularVolumeTrial};

/// Molecular Dynamics propagator for the simulation.
pub struct MolecularDynamics {
    /// The integrator we should use to propagate the equations of motion.
    integrator: Box<dyn Integrator>,
    /// Optional thermostat algorithm
    thermostat: Option<Box<dyn Thermostat>>,
    /// Control algorithms in the simulation.
    controls: Vec<Box<dyn Control>>,
    molecular_barostat: Option<ExperimentalMolecularMonteCarloBarostat>,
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
            molecular_barostat: None,
        }
    }

    /// Add a control algorithm to the internal list of controls.
    pub fn add_control(&mut self, control: Box<dyn Control>) {
        assert!(
            self.molecular_barostat.is_none(),
            "experimental molecular NPT does not support MD controls"
        );
        self.controls.push(control);
    }

    /// Attach explicit experimental molecular pressure trials to velocity Verlet
    /// with a canonical thermostat at the same temperature. Controls are not
    /// supported in this initial validation domain. No production or restart
    /// qualification is implied.
    pub fn set_experimental_molecular_barostat(
        &mut self,
        barostat: ExperimentalMolecularMonteCarloBarostat,
    ) -> Result<(), String> {
        self.check_molecular_barostat(&barostat)?;
        self.molecular_barostat = Some(barostat);
        Ok(())
    }

    fn check_molecular_barostat(
        &self,
        barostat: &ExperimentalMolecularMonteCarloBarostat,
    ) -> Result<(), String> {
        if !self.integrator.supports_molecular_volume_moves() || !self.controls.is_empty() {
            return Err(
                "experimental molecular NPT requires velocity Verlet without MD controls".into()
            );
        }
        let target = self
            .thermostat
            .as_ref()
            .and_then(|t| t.canonical_temperature())
            .ok_or("experimental molecular NPT requires a canonical thermostat (CSVR)")?;
        if !target.is_finite()
            || (target - barostat.temperature()).abs() > 1e-12 * barostat.temperature()
        {
            return Err("experimental molecular NPT thermostat temperatures differ".into());
        }
        Ok(())
    }

    /// Last molecular volume trial, if one was scheduled on the latest MD step.
    pub fn molecular_volume_trial(&self) -> Option<&MolecularVolumeTrial> {
        self.molecular_barostat.as_ref().and_then(|barostat| barostat.last_trial())
    }

    /// Set the thermostat to use with this simulation
    pub fn set_thermostat(&mut self, thermostat: Box<dyn Thermostat>) {
        if let Some(barostat) = &self.molecular_barostat {
            assert!(
                thermostat.canonical_temperature().is_some_and(|t| t.is_finite()
                    && (t - barostat.temperature()).abs() <= 1e-12 * barostat.temperature()),
                "experimental molecular NPT requires a matching canonical thermostat"
            );
        }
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
    fn validate_system(&self, system: &System) -> Result<(), String> {
        if let Some(barostat) = &self.molecular_barostat {
            self.check_molecular_barostat(barostat)?;
            ExperimentalMolecularMonteCarloBarostat::validate_system(system)?;
            let kinetic = system.kinetic_energy();
            if !kinetic.is_finite() || kinetic <= 1e-10 {
                return Err("experimental molecular NPT requires positive finite initial kinetic energy; initialize velocities at the target temperature".into());
            }
        }
        Ok(())
    }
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
        self.validate_system(system).expect("experimental molecular NPT system");
        if let Some(barostat) = &self.molecular_barostat {
            self.check_molecular_barostat(barostat)
                .expect("experimental molecular NPT settings");
        }
        self.integrator.setup(system);
        if self.molecular_barostat.is_some() {
            let kinetic = system.kinetic_energy();
            assert!(kinetic.is_finite() && kinetic > 1e-10,
                "experimental molecular NPT requires nonzero kinetic energy after constraint projection");
        }
        for control in &mut self.controls {
            control.setup(system);
        }
        if let Some(barostat) = &mut self.molecular_barostat {
            barostat.setup(system).expect("experimental molecular NPT setup");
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
        if let Some(barostat) = &mut self.molecular_barostat {
            if barostat.advance(system).expect("experimental molecular volume trial") {
                self.integrator
                    .refresh_after_volume_move(system)
                    .expect("refresh forces after accepted molecular volume trial");
            }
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
    fn molecular_pressure_requires_a_matching_canonical_thermostat_and_compatible_integrator() {
        use crate::md::{
            ExperimentalMolecularMonteCarloBarostat, LeapFrog, MolecularVolumeCoupling,
            RemoveTranslation,
        };
        let candidate = || {
            ExperimentalMolecularMonteCarloBarostat::new(
                300.0,
                1e-5,
                1.0,
                25,
                MolecularVolumeCoupling::Isotropic,
                17,
            )
            .unwrap()
        };
        let mut md = MolecularDynamics::new(1.0);
        assert!(md.set_experimental_molecular_barostat(candidate()).is_err());
        md.set_thermostat(Box::new(BerendsenThermostat::new(300.0, 100.0)));
        assert!(md.set_experimental_molecular_barostat(candidate()).is_err());
        md.set_thermostat(Box::new(CSVRThermostat::with_seed(310.0, 100.0, 99)));
        assert!(md.set_experimental_molecular_barostat(candidate()).is_err());
        md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 99)));
        assert!(md.set_experimental_molecular_barostat(candidate()).is_ok());
        let mut leapfrog = MolecularDynamics::from_integrator(Box::new(LeapFrog::new(1.0)));
        leapfrog.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 99)));
        assert!(leapfrog.set_experimental_molecular_barostat(candidate()).is_err());
        let mut controlled = MolecularDynamics::new(1.0);
        controlled.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 99)));
        controlled.add_control(Box::new(RemoveTranslation));
        assert!(controlled.set_experimental_molecular_barostat(candidate()).is_err());
    }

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
