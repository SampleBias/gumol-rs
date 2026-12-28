// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use crate::propagator::{Propagator, TemperatureStrategy};
use crate::recovery::{
    CliCheckpoint, ExperimentalNptCheckpoint, FixedCellPhaseSpace, OrthorhombicPhaseSpace,
};
use crate::SimulationError;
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
    pending_npt_resume: Option<(ExperimentalNptCheckpoint, String, String)>,
    resumed_npt_segment_consumed: bool,
    pending_cli_resume: bool,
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
            pending_npt_resume: None,
            resumed_npt_segment_consumed: false,
            pending_cli_resume: false,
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
        if self.pending_npt_resume.is_some() {
            return Err("cannot change barostat before a pending NPT resume".into());
        }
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
        assert!(
            self.pending_npt_resume.is_none(),
            "cannot change thermostat before a pending NPT resume"
        );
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
        if self.pending_npt_resume.is_some() {
            return Err("cannot change thermostat state before a pending NPT resume");
        }
        self.thermostat
            .as_mut()
            .ok_or("MD has no thermostat")?
            .restore_csvr_random_state(state)
    }

    /// Capture an experimental constrained molecular-NPT checkpoint at a completed step.
    /// The caller must verify the input digests and manage output continuity separately.
    pub fn capture_experimental_npt_checkpoint(
        &self,
        system: &System,
        input: &str,
        bundle: &str,
    ) -> Result<ExperimentalNptCheckpoint, String> {
        if self.pending_npt_resume.is_some() || !self.controls.is_empty() {
            return Err("NPT checkpoint requires initialized dynamics without controls".into());
        }
        let barostat = self.molecular_barostat.as_ref().ok_or("molecular barostat is absent")?;
        self.check_molecular_barostat(barostat)?;
        if system.simulated_degrees_of_freedom != self.degrees_of_freedom(system) {
            return Err("system degrees of freedom differ from the integrator".into());
        }
        let thermostat = self.thermostat.as_ref().ok_or("thermostat is absent")?;
        ExperimentalNptCheckpoint::capture_components(
            system,
            &self.integrator.capture_constrained_state(system, input, bundle)?,
            &thermostat.csvr_random_state().map_err(str::to_owned)?,
            &barostat.capture_random_state(system)?,
            input,
            bundle,
        )
    }

    /// Build a resume-ready MD and system from a checked experimental checkpoint.
    /// Use fresh outputs; normal output setup is not append-safe for this API.
    pub fn from_experimental_npt_checkpoint(
        checkpoint: &ExperimentalNptCheckpoint,
        system: System,
        integrator: VelocityVerlet,
        thermostat: super::CSVRThermostat,
        barostat: ExperimentalMolecularMonteCarloBarostat,
        input: &str,
        bundle: &str,
    ) -> Result<(Self, System), String> {
        let (mut system, integrator, thermostat, barostat) = checkpoint
            .restore_components(system, integrator, thermostat, barostat, input, bundle)?;
        let md = Self {
            integrator: Box::new(integrator),
            thermostat: Some(Box::new(thermostat)),
            controls: Vec::new(),
            molecular_barostat: Some(barostat),
            pending_npt_resume: Some((checkpoint.clone(), input.into(), bundle.into())),
            resumed_npt_segment_consumed: false,
            pending_cli_resume: false,
        };
        system.simulated_degrees_of_freedom = md.degrees_of_freedom(&system);
        Ok((md, system))
    }
}

impl Propagator for MolecularDynamics {
    fn experimental_npt_resume_pending(&self) -> bool {
        self.pending_npt_resume.is_some()
    }
    fn capture_experimental_npt_checkpoint(
        &self,
        system: &System,
        input: &str,
        bundle: &str,
    ) -> Result<ExperimentalNptCheckpoint, String> {
        MolecularDynamics::capture_experimental_npt_checkpoint(self, system, input, bundle)
    }
    fn validate_system(&self, system: &System) -> Result<(), String> {
        if self.resumed_npt_segment_consumed {
            return Err("resumed NPT segment already ran; capture a checkpoint and create a fresh simulation".into());
        }
        if let Some((checkpoint, input, bundle)) = &self.pending_npt_resume {
            checkpoint.verify_restored_phase(system, input, bundle)?;
        }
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
        self.try_setup(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_setup(&mut self, system: &mut System) -> Result<(), SimulationError> {
        self.validate_system(system).map_err(SimulationError::Validation)?;
        if let Some(barostat) = &self.molecular_barostat {
            self.check_molecular_barostat(barostat).map_err(SimulationError::Validation)?;
        }
        if self.pending_npt_resume.take().is_some() {
            self.resumed_npt_segment_consumed = true;
            return Ok(());
        }
        if self.pending_cli_resume {
            self.pending_cli_resume = false;
            for control in &mut self.controls {
                control.setup(system);
            }
            return Ok(());
        }
        self.integrator.try_setup(system)?;
        if self.molecular_barostat.is_some() {
            let kinetic = system.kinetic_energy();
            if !kinetic.is_finite() || kinetic <= 1e-10 {
                return Err(SimulationError::Validation(
                    "experimental molecular NPT requires nonzero kinetic energy after constraint projection"
                        .into(),
                ));
            }
        }
        for control in &mut self.controls {
            control.setup(system);
        }
        if let Some(barostat) = &mut self.molecular_barostat {
            barostat.setup(system).map_err(SimulationError::Validation)?;
        }
        Ok(())
    }

    fn propagate(&mut self, system: &mut System) {
        self.try_propagate(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_propagate(&mut self, system: &mut System) -> Result<(), SimulationError> {
        if self.pending_npt_resume.is_some() {
            return Err(SimulationError::Validation(
                "NPT resume must pass setup before propagation".into(),
            ));
        }
        self.integrator.try_integrate(system)?;

        if let Some(ref mut thermostat) = self.thermostat {
            thermostat.apply(system);
        }

        for control in &mut self.controls {
            control.control(system);
        }
        if let Some(barostat) = &mut self.molecular_barostat {
            if barostat.advance(system).map_err(SimulationError::Integration)? {
                self.integrator
                    .refresh_after_volume_move(system)
                    .map_err(|msg| SimulationError::Integration(msg.into()))?;
            }
        }
        Ok(())
    }

    fn try_propagate_step(
        &mut self,
        system: &mut System,
        sync_host_positions_velocities: bool,
        sync_host_accelerations: bool,
    ) -> Result<(), SimulationError> {
        if self.pending_npt_resume.is_some() {
            return Err(SimulationError::Validation(
                "NPT resume must pass setup before propagation".into(),
            ));
        }
        if self.controls.is_empty() && self.molecular_barostat.is_none() {
            let ran = self.integrator.try_gpu_resident_nvt_step(
                system,
                self.thermostat.as_deref_mut(),
                sync_host_positions_velocities,
                sync_host_accelerations,
            )?;
            if ran.is_some() {
                return Ok(());
            }
        }
        self.try_propagate(system)
    }

    fn capture_cli_checkpoint(
        &self,
        system: &System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<CliCheckpoint, String> {
        if self.molecular_barostat.is_some() {
            let checkpoint =
                self.capture_experimental_npt_checkpoint(system, input_sha256, bundle_sha256)?;
            return Ok(CliCheckpoint::ExperimentalNpt { checkpoint });
        }
        let thermostat_json = match &self.thermostat {
            Some(t) => Some(t.csvr_random_state().map_err(str::to_owned)?.to_json()),
            None => None,
        };
        if self.integrator.is_crescale_barostat() {
            let integrator =
                self.integrator.capture_crescale_state(system, input_sha256, bundle_sha256)?;
            let phase = OrthorhombicPhaseSpace::capture(system, input_sha256, bundle_sha256)?;
            return Ok(CliCheckpoint::CRescaleNpt {
                version: 1,
                phase,
                integrator,
                thermostat: thermostat_json,
            });
        }
        if self.integrator.constrained_degrees_of_freedom(system) > 0 {
            let phase = FixedCellPhaseSpace::capture(system, input_sha256)?;
            let integrator =
                self.integrator.capture_constrained_state(system, input_sha256, bundle_sha256)?;
            Ok(CliCheckpoint::ConstrainedNvt {
                version: 1,
                phase,
                integrator,
                thermostat: thermostat_json,
            })
        } else {
            let phase = FixedCellPhaseSpace::capture(system, input_sha256)?;
            let integrator = self.integrator.capture_unconstrained_state(system, input_sha256)?;
            Ok(CliCheckpoint::UnconstrainedNvt {
                version: 1,
                input_bundle_sha256: bundle_sha256.to_owned(),
                phase,
                integrator,
                thermostat: thermostat_json,
            })
        }
    }

    fn restore_cli_checkpoint(
        &mut self,
        checkpoint: &CliCheckpoint,
        system: &mut System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<(), String> {
        match checkpoint {
            CliCheckpoint::UnconstrainedNvt {
                version,
                input_bundle_sha256,
                phase,
                integrator,
                thermostat,
            } => {
                if *version != 1 {
                    return Err("unsupported unconstrained NVT checkpoint version".into());
                }
                if input_bundle_sha256 != bundle_sha256 {
                    return Err(
                        "checkpoint input bundle digest does not match current input".into()
                    );
                }
                if self.molecular_barostat.is_some()
                    || self.integrator.constrained_degrees_of_freedom(system) > 0
                {
                    return Err(
                        "unconstrained NVT checkpoint cannot restore constrained or NPT dynamics"
                            .into(),
                    );
                }
                let mut restored_system = system.clone();
                phase.restore(&mut restored_system, input_sha256)?;
                match (&mut self.thermostat, thermostat) {
                    (Some(t), Some(val)) => {
                        t.restore_csvr_random_state(&CSVRRandomState::from_json(val)?)
                            .map_err(str::to_owned)?;
                    }
                    (None, None) => {}
                    _ => {
                        return Err("checkpoint thermostat configuration differs from input".into())
                    }
                }
                self.integrator.restore_unconstrained_state(
                    integrator,
                    &restored_system,
                    input_sha256,
                )?;
                *system = restored_system;
                self.pending_cli_resume = true;
                Ok(())
            }
            CliCheckpoint::ConstrainedNvt {
                version,
                phase,
                integrator,
                thermostat,
            } => {
                if *version != 1 {
                    return Err("unsupported constrained NVT checkpoint version".into());
                }
                if self.molecular_barostat.is_some()
                    || self.integrator.constrained_degrees_of_freedom(system) == 0
                {
                    return Err(
                        "constrained NVT checkpoint requires constrained fixed-cell dynamics"
                            .into(),
                    );
                }
                let mut restored_system = system.clone();
                phase.restore(&mut restored_system, input_sha256)?;
                let count = self.integrator.constrained_degrees_of_freedom(&restored_system);
                restored_system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(count);
                match (&mut self.thermostat, thermostat) {
                    (Some(t), Some(val)) => {
                        t.restore_csvr_random_state(&CSVRRandomState::from_json(val)?)
                            .map_err(str::to_owned)?;
                    }
                    (None, None) => {}
                    _ => {
                        return Err("checkpoint thermostat configuration differs from input".into())
                    }
                }
                self.integrator.restore_constrained_state(
                    integrator,
                    &restored_system,
                    input_sha256,
                    bundle_sha256,
                )?;
                *system = restored_system;
                self.pending_cli_resume = true;
                Ok(())
            }
            CliCheckpoint::ExperimentalNpt { checkpoint } => {
                let barostat = self
                    .molecular_barostat
                    .as_mut()
                    .ok_or("NPT checkpoint requires molecular Monte Carlo barostat in input")?;
                let thermostat = self
                    .thermostat
                    .as_mut()
                    .ok_or("NPT checkpoint requires a CSVR thermostat in input")?;
                let (phase_json, integrator_json, thermostat_val, barostat_val) =
                    checkpoint.validated_parts()?;
                let mut restored_system = system.clone();
                OrthorhombicPhaseSpace::from_json(phase_json)?.restore(
                    &mut restored_system,
                    input_sha256,
                    bundle_sha256,
                )?;
                let count = self.integrator.constrained_degrees_of_freedom(&restored_system);
                restored_system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(count);
                self.integrator.restore_constrained_state(
                    &crate::md::ConstrainedVelocityVerletState::from_json(integrator_json)?,
                    &restored_system,
                    input_sha256,
                    bundle_sha256,
                )?;
                thermostat
                    .restore_csvr_random_state(&CSVRRandomState::from_json(thermostat_val)?)
                    .map_err(str::to_owned)?;
                barostat.setup(&restored_system)?;
                barostat.restore_random_state(
                    &crate::md::MolecularBarostatState::from_json(barostat_val)?,
                    &restored_system,
                )?;
                *system = restored_system;
                self.pending_cli_resume = true;
                Ok(())
            }
            CliCheckpoint::CRescaleNpt {
                version,
                phase,
                integrator,
                thermostat,
            } => {
                if *version != 1 {
                    return Err("unsupported C-rescale NPT checkpoint version".into());
                }
                if self.molecular_barostat.is_some() {
                    return Err(
                        "C-rescale NPT checkpoint cannot restore a molecular MC barostat".into()
                    );
                }
                let mut restored_system = system.clone();
                phase.restore(&mut restored_system, input_sha256, bundle_sha256)?;
                let count = self.integrator.constrained_degrees_of_freedom(&restored_system);
                restored_system.simulated_degrees_of_freedom = if count == 0 {
                    DegreesOfFreedom::Particles
                } else {
                    DegreesOfFreedom::Frozen(count)
                };
                match (&mut self.thermostat, thermostat) {
                    (Some(t), Some(val)) => {
                        t.restore_csvr_random_state(&CSVRRandomState::from_json(val)?)
                            .map_err(str::to_owned)?;
                    }
                    (None, None) => {}
                    _ => {
                        return Err("checkpoint thermostat configuration differs from input".into())
                    }
                }
                self.integrator.restore_crescale_state(
                    integrator,
                    &restored_system,
                    input_sha256,
                    bundle_sha256,
                )?;
                *system = restored_system;
                self.pending_cli_resume = true;
                Ok(())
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
