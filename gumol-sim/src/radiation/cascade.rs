// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! High-level cascade simulation driver.
//!
//! Orchestrates a complete radiation cascade by combining:
//! - ZBL + long-range potential splining
//! - Electronic stopping friction
//! - Adaptive timestep integration
//! - PKA injection
//! - Automatic phase detection (ballistic → thermal)
//! - Damage analysis
//!
//! This is the primary entry point for running radiation damage simulations.
//!
//! # Limitations
//!
//! This module provides an **exploratory** cascade workflow for materials
//! research and method development. It is **not** dosimetry-certified and
//! should not be used for clinical dose calculations or regulatory
//! compliance without independent validation against experiment or
//! established codes (e.g. SRIM, TRIM). Phase-transition thresholds and
//! electronic-stopping parameters are heuristic defaults; users must tune
//! them for their target material and energy regime.

use gumol_core::System;
use log::info;

use crate::md::{AdaptiveTimestep, Control, ElectronicStopping, Integrator, VelocityVerlet};
use crate::output::Output;

use super::damage::{DamageAnalysis, DamageReport};
use super::pka::PKAInjection;

/// Current phase of the cascade simulation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CascadePhase {
    /// System is being equilibrated before PKA injection
    Equilibration,
    /// Ballistic phase: fast particles, small timesteps, active stopping
    Ballistic,
    /// Thermal spike: energy is thermalizing, moderate timesteps
    ThermalSpike,
    /// Relaxation: system cooling, large timesteps
    Relaxation,
    /// Simulation complete
    Complete,
}

impl std::fmt::Display for CascadePhase {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            CascadePhase::Equilibration => write!(f, "Equilibration"),
            CascadePhase::Ballistic => write!(f, "Ballistic"),
            CascadePhase::ThermalSpike => write!(f, "Thermal Spike"),
            CascadePhase::Relaxation => write!(f, "Relaxation"),
            CascadePhase::Complete => write!(f, "Complete"),
        }
    }
}

/// Configuration for a cascade simulation.
pub struct CascadeConfig {
    /// PKA injection parameters
    pub pka: PKAInjection,

    /// Maximum timestep during ballistic phase (fs)
    pub dt_max_ballistic: f64,
    /// Minimum timestep (fs)
    pub dt_min: f64,
    /// Maximum displacement per step (Å)
    pub max_displacement: f64,
    /// Maximum timestep during relaxation phase (fs)
    pub dt_max_relaxation: f64,

    /// Electronic stopping coefficient (amu/fs)
    pub electronic_stopping_beta: f64,
    /// Kinetic energy threshold for electronic stopping (internal units)
    pub electronic_stopping_threshold: f64,

    /// Number of equilibration steps before PKA injection
    pub equilibration_steps: usize,
    /// Maximum number of ballistic+thermal steps
    pub max_cascade_steps: usize,
    /// Number of relaxation steps after cascade
    pub relaxation_steps: usize,

    /// Kinetic energy threshold (eV) for transitioning from ballistic to
    /// thermal spike: when max per-atom KE drops below this, the ballistic
    /// phase is over.
    pub ballistic_ke_threshold_ev: f64,
    /// Temperature threshold (K) for transitioning from thermal spike to
    /// relaxation: when the system temperature drops below this, the
    /// thermal spike is over.
    pub thermal_spike_temperature_k: f64,

    /// Write trajectory/output files every N integration steps in all phases.
    /// A value of `0` disables periodic writes; a value of `1`
    /// writes every step; larger values reduce I/O overhead on long runs
    /// (the default `max_cascade_steps` is 100 000).
    pub output_frequency: usize,

    /// Displacement threshold (Å) for Wigner-Seitz damage tally. Atoms displaced
    /// less than this from their reference site are counted as undisplaced.
    pub damage_threshold: f64,
}

impl CascadeConfig {
    /// Create a default cascade configuration for a given PKA.
    ///
    /// Uses sensible defaults for most metallic/semiconductor systems.
    pub fn new(pka: PKAInjection) -> CascadeConfig {
        CascadeConfig {
            pka,
            dt_max_ballistic: 1.0,
            dt_min: 0.001,
            max_displacement: 0.03,
            dt_max_relaxation: 2.0,
            electronic_stopping_beta: 1e-4,
            electronic_stopping_threshold: 1.0,
            equilibration_steps: 0,
            max_cascade_steps: 100_000,
            relaxation_steps: 10_000,
            ballistic_ke_threshold_ev: 10.0,
            thermal_spike_temperature_k: 600.0,
            output_frequency: 100,
            damage_threshold: 0.75,
        }
    }
}

/// Final report from a cascade simulation.
pub struct CascadeReport {
    /// Damage analysis results
    pub damage: DamageReport,
    /// Total steps executed
    pub total_steps: usize,
    /// Physical time advanced in femtoseconds.
    pub physical_time_fs: f64,
    /// Whether all requested cascade phases finished.
    pub completed: bool,
    /// Steps spent in equilibration
    pub equilibration_steps: usize,
    /// Steps spent in ballistic phase
    pub ballistic_steps: usize,
    /// Steps spent in thermal spike phase
    pub thermal_spike_steps: usize,
    /// Steps spent in relaxation phase
    pub relaxation_steps: usize,
    /// Maximum temperature reached (K)
    pub peak_temperature: f64,
    /// Final temperature (K)
    pub final_temperature: f64,
}

impl std::fmt::Display for CascadeReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "=== Cascade Simulation Report ===")?;
        writeln!(f, "Total steps:       {}", self.total_steps)?;
        writeln!(f, "Physical time:     {:.6} fs", self.physical_time_fs)?;
        writeln!(f, "Completed:         {}", self.completed)?;
        writeln!(f, "  Equilibration:   {}", self.equilibration_steps)?;
        writeln!(f, "  Ballistic:       {}", self.ballistic_steps)?;
        writeln!(f, "  Thermal spike:   {}", self.thermal_spike_steps)?;
        writeln!(f, "  Relaxation:      {}", self.relaxation_steps)?;
        writeln!(f, "Peak temperature:  {:.1} K", self.peak_temperature)?;
        writeln!(f, "Final temperature: {:.1} K", self.final_temperature)?;
        writeln!(f)?;
        write!(f, "{}", self.damage)?;
        Ok(())
    }
}

/// High-level cascade simulation driver.
///
/// Manages the full lifecycle of a radiation cascade simulation from
/// equilibration through PKA injection, ballistic phase, thermal spike,
/// relaxation, and damage analysis.
///
/// # Example
///
/// ```ignore
/// use gumol_core::Vector3D;
/// use gumol_sim::radiation::{PKAInjection, CascadeConfig, CascadeSimulation};
///
/// let pka = PKAInjection::new(0, 5000.0, Vector3D::new(1.0, 1.0, 0.0));
/// let config = CascadeConfig::new(pka);
/// let mut cascade = CascadeSimulation::new(config);
/// let report = cascade.run(&mut system);
/// println!("{}", report);
/// ```
pub struct CascadeSimulation {
    config: CascadeConfig,
    phase: CascadePhase,
    outputs: Vec<(Box<dyn Output>, u64)>,
    damage: Option<DamageAnalysis>,
    integrator: Option<AdaptiveTimestep>,
    equilibration: Option<VelocityVerlet>,
    stopping: Option<ElectronicStopping>,
    counts: [usize; 4],
    time_fs: f64,
    output_time_origin_fs: Option<f64>,
    last_dt: f64,
    peak_temperature: f64,
    injected: bool,
}

impl CascadeSimulation {
    /// Create a cascade with the configured phase budgets.
    pub fn new(config: CascadeConfig) -> CascadeSimulation {
        CascadeSimulation {
            config,
            phase: CascadePhase::Equilibration,
            outputs: Vec::new(),
            damage: None,
            integrator: None,
            equilibration: None,
            stopping: None,
            counts: [0; 4],
            time_fs: 0.0,
            output_time_origin_fs: None,
            last_dt: 0.0,
            peak_temperature: 0.0,
            injected: false,
        }
    }

    /// Add an output at the cascade's default frequency (zero disables it).
    pub fn add_output(&mut self, output: Box<dyn Output>) {
        self.add_output_with_frequency(output, self.config.output_frequency as u64);
    }

    /// Add an output with an independent integration-step frequency.
    pub fn add_output_with_frequency(&mut self, output: Box<dyn Output>, frequency: u64) {
        self.outputs.push((output, frequency));
    }

    /// Current phase.
    pub fn phase(&self) -> CascadePhase {
        self.phase
    }

    /// Duration of the last integrated step, in fs.
    pub fn last_timestep(&self) -> f64 {
        self.last_dt
    }

    /// Prepare analysis and outputs without injecting a PKA or advancing time.
    pub fn setup(&mut self, system: &mut System) {
        self.phase = CascadePhase::Equilibration;
        self.counts = [0; 4];
        self.time_fs = 0.0;
        self.output_time_origin_fs =
            system
                .simulation_time_fs()
                .or_else(|| if system.step == 0 { Some(0.0) } else { None });
        system.set_simulation_time_fs(self.output_time_origin_fs);
        self.last_dt = 0.0;
        self.injected = false;
        self.integrator = None;
        self.stopping = None;
        let mut damage = DamageAnalysis::new(system);
        damage.set_threshold(self.config.damage_threshold);
        self.damage = Some(damage);
        self.peak_temperature = system.temperature();
        system.simulated_degrees_of_freedom = gumol_core::DegreesOfFreedom::Particles;
        system.simulated_temperature(None);
        if system.neighbor_list().is_none() {
            system.enable_neighbor_list();
        }
        system.update_neighbor_list();
        self.equilibration = Some(VelocityVerlet::new(self.config.dt_max_relaxation));
        self.equilibration.as_mut().unwrap().setup(system);
        for (output, _) in &mut self.outputs {
            output.setup(system);
        }
        self.advance_phase();
    }

    fn advance_phase(&mut self) {
        if self.phase == CascadePhase::Equilibration
            && self.counts[0] >= self.config.equilibration_steps
        {
            self.phase = CascadePhase::Ballistic;
        }
        if matches!(self.phase, CascadePhase::Ballistic | CascadePhase::ThermalSpike)
            && self.counts[1] + self.counts[2] >= self.config.max_cascade_steps
        {
            self.phase = CascadePhase::Relaxation;
        }
        if self.phase == CascadePhase::Relaxation && self.counts[3] >= self.config.relaxation_steps
        {
            self.phase = CascadePhase::Complete;
        }
    }

    /// Integrate exactly one step. The caller owns `system.step` advancement.
    pub fn step(&mut self, system: &mut System) {
        assert!(self.damage.is_some(), "cascade must be set up before stepping");
        if self.phase == CascadePhase::Complete {
            return;
        }
        if self.phase == CascadePhase::Equilibration {
            self.equilibration.as_mut().unwrap().integrate(system);
            self.last_dt = self.config.dt_max_relaxation;
            self.counts[0] += 1;
        } else {
            if !self.injected {
                self.config.pka.apply(system);
                self.injected = true;
                self.peak_temperature = self.peak_temperature.max(system.temperature());
            }
            let relaxation = self.phase == CascadePhase::Relaxation;
            if self.integrator.is_none() {
                let mut integrator = AdaptiveTimestep::new(
                    if relaxation {
                        self.config.dt_max_relaxation
                    } else {
                        self.config.dt_max_ballistic
                    },
                    self.config.dt_min,
                    self.config.max_displacement * if relaxation { 2.0 } else { 1.0 },
                );
                integrator.setup(system);
                self.integrator = Some(integrator);
                self.stopping = Some(ElectronicStopping::with_timestep(
                    self.config.electronic_stopping_beta,
                    self.config.electronic_stopping_threshold,
                    self.config.dt_max_ballistic,
                ));
            }
            let integrator = self.integrator.as_mut().unwrap();
            integrator.integrate(system);
            self.last_dt = integrator.current_dt();
            if !relaxation {
                let stopping = self.stopping.as_mut().unwrap();
                stopping.set_timestep(self.last_dt);
                stopping.control(system);
            }
            match self.phase {
                CascadePhase::Ballistic => {
                    self.counts[1] += 1;
                    if max_per_atom_ke(system)
                        < self.config.ballistic_ke_threshold_ev
                            * gumol_core::units::from(1.0, "eV").unwrap()
                    {
                        self.phase = CascadePhase::ThermalSpike;
                    }
                }
                CascadePhase::ThermalSpike => {
                    self.counts[2] += 1;
                    if system.temperature() < self.config.thermal_spike_temperature_k {
                        self.phase = CascadePhase::Relaxation;
                    }
                }
                CascadePhase::Relaxation => self.counts[3] += 1,
                _ => unreachable!(),
            }
            self.advance_phase();
            if !relaxation && self.phase == CascadePhase::Relaxation {
                self.integrator = None;
            }
        }
        self.advance_phase();
        self.time_fs += self.last_dt;
        system
            .set_simulation_time_fs(self.output_time_origin_fs.map(|origin| origin + self.time_fs));
        self.peak_temperature = self.peak_temperature.max(system.temperature());
        for (output, frequency) in &mut self.outputs {
            if *frequency > 0 && system.step.is_multiple_of(*frequency) {
                output.write_with_time(
                    system,
                    self.output_time_origin_fs.map(|origin| origin + self.time_fs),
                );
            }
        }
    }

    /// Finalize outputs and return a report, including partially completed cascades.
    pub fn finish(&mut self, system: &System) -> CascadeReport {
        for (output, _) in &mut self.outputs {
            output.finish(system);
        }
        let report = CascadeReport {
            damage: self.damage.as_ref().expect("cascade setup required").analyze(system),
            total_steps: self.counts.iter().sum(),
            physical_time_fs: self.time_fs,
            completed: self.phase == CascadePhase::Complete,
            equilibration_steps: self.counts[0],
            ballistic_steps: self.counts[1],
            thermal_spike_steps: self.counts[2],
            relaxation_steps: self.counts[3],
            peak_temperature: self.peak_temperature,
            final_temperature: system.temperature(),
        };
        info!("Cascade report\n{report}");
        report
    }

    /// Run all configured phases using the same step implementation as the CLI.
    pub fn run(&mut self, system: &mut System) -> CascadeReport {
        self.setup(system);
        while self.phase != CascadePhase::Complete {
            system.step += 1;
            self.step(system);
        }
        self.finish(system)
    }
}

/// Compute the maximum per-atom kinetic energy in the system.
fn max_per_atom_ke(system: &System) -> f64 {
    use rayon::prelude::*;

    let particles = system.particles();
    (0..system.size())
        .into_par_iter()
        .map(|i| 0.5 * particles.mass[i] * particles.velocity[i].norm2())
        .reduce(|| 0.0_f64, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle, UnitCell, Vector3D};

    fn test_system() -> System {
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        for i in 0..4 {
            for j in 0..4 {
                for k in 0..4 {
                    let pos = Vector3D::new(
                        i as f64 * 3.0 + 1.5,
                        j as f64 * 3.0 + 1.5,
                        k as f64 * 3.0 + 1.5,
                    );
                    let p = Particle::with_position("Si", pos);
                    system.add_molecule(Molecule::new(p));
                }
            }
        }
        system
    }

    #[test]
    fn cascade_config_defaults() {
        let pka = PKAInjection::new(0, 1000.0, Vector3D::new(1.0, 0.0, 0.0));
        let config = CascadeConfig::new(pka);

        assert_eq!(config.dt_max_ballistic, 1.0);
        assert_eq!(config.dt_min, 0.001);
        assert_eq!(config.max_cascade_steps, 100_000);
        assert_eq!(config.output_frequency, 100);
        assert_eq!(config.damage_threshold, 0.75);
    }

    #[test]
    fn bounded_steps_preserve_output_lifecycle_and_physical_time() {
        use std::{cell::RefCell, rc::Rc};
        struct Recorder(Rc<RefCell<Vec<u64>>>, Rc<RefCell<Vec<f64>>>);
        impl Output for Recorder {
            fn setup(&mut self, _: &System) {
                self.0.borrow_mut().push(0);
            }
            fn write(&mut self, system: &System) {
                self.0.borrow_mut().push(system.step);
            }
            fn write_with_time(&mut self, system: &System, time_fs: Option<f64>) {
                self.write(system);
                self.1.borrow_mut().push(time_fs.expect("physical time"));
            }
            fn finish(&mut self, _: &System) {
                self.0.borrow_mut().push(u64::MAX);
            }
        }
        let recorded = Rc::new(RefCell::new(Vec::new()));
        let times = Rc::new(RefCell::new(Vec::new()));
        let mut config =
            CascadeConfig::new(PKAInjection::new(0, 10.0, Vector3D::new(1.0, 0.0, 0.0)));
        config.equilibration_steps = 2;
        config.max_cascade_steps = 100;
        let mut cascade = CascadeSimulation::new(config);
        cascade.add_output_with_frequency(Box::new(Recorder(recorded.clone(), times.clone())), 2);
        let mut system = test_system();
        system.set_simulation_time_fs(Some(40.0));
        cascade.setup(&mut system);
        assert_eq!(system.step, 0);
        assert_eq!(system.kinetic_energy(), 0.0);
        for _ in 0..5 {
            system.step += 1;
            cascade.step(&mut system);
        }
        let report = cascade.finish(&system);
        assert_eq!(report.total_steps, 5);
        assert_eq!(report.equilibration_steps, 2);
        assert!(report.physical_time_fs > 4.0);
        assert!(!report.completed);
        assert_eq!(*recorded.borrow(), vec![0, 2, 4, u64::MAX]);
        assert_eq!(times.borrow().len(), 2);
        assert!(times.borrow()[0] > 40.0 && times.borrow()[1] > times.borrow()[0]);
        assert!(times.borrow()[1] < 40.0 + report.physical_time_fs);
        assert!(
            (system.simulation_time_fs().unwrap() - 40.0 - report.physical_time_fs).abs() < 1e-12
        );
    }

    #[test]
    fn cascade_through_simulation_updates_clock_once() {
        let mut config =
            CascadeConfig::new(PKAInjection::new(0, 10.0, Vector3D::new(1.0, 0.0, 0.0)));
        config.equilibration_steps = 2;
        config.max_cascade_steps = 100;
        let mut system = test_system();
        system.set_simulation_time_fs(Some(40.0));
        let mut simulation =
            crate::Simulation::new(Box::new(crate::CascadePropagator::new(config)));
        simulation.run(&mut system, 5);
        let elapsed = simulation.cascade_report().unwrap().physical_time_fs;
        assert!((simulation.physical_time_fs().unwrap() - elapsed).abs() < 1e-12);
        assert!((system.simulation_time_fs().unwrap() - 40.0 - elapsed).abs() < 1e-12);
    }

    #[test]
    #[should_panic(expected = "PKA energy must be positive")]
    fn cascade_rejects_zero_pka_energy() {
        let _ = PKAInjection::new(0, 0.0, Vector3D::new(1.0, 0.0, 0.0));
    }

    #[test]
    #[should_panic(expected = "PKA atom index 0 out of range")]
    fn cascade_empty_system_panics_on_pka() {
        let mut system = System::new();
        assert_eq!(system.size(), 0);

        let pka = PKAInjection::new(0, 100.0, Vector3D::new(1.0, 0.0, 0.0));
        let config = CascadeConfig::new(pka);
        let mut cascade = CascadeSimulation::new(config);
        let _ = cascade.run(&mut system);
    }

    #[test]
    fn cascade_zero_ke_threshold_stays_ballistic() {
        // With threshold 0 eV, max_ke < 0 is never true → remain in ballistic.
        let pka = PKAInjection::new(0, 100.0, Vector3D::new(1.0, 0.0, 0.0));
        let mut config = CascadeConfig::new(pka);
        config.max_cascade_steps = 5;
        config.equilibration_steps = 0;
        config.relaxation_steps = 0;
        config.ballistic_ke_threshold_ev = 0.0;

        let mut system = test_system();
        let mut cascade = CascadeSimulation::new(config);
        let report = cascade.run(&mut system);

        assert_eq!(report.ballistic_steps, 5);
        assert_eq!(report.thermal_spike_steps, 0);
    }

    #[test]
    fn cascade_phase_display() {
        assert_eq!(format!("{}", CascadePhase::Ballistic), "Ballistic");
        assert_eq!(format!("{}", CascadePhase::Complete), "Complete");
    }

    #[test]
    fn max_per_atom_ke_works() {
        let mut system = test_system();
        // Give one atom high velocity
        system.particles_mut().velocity[0] = Vector3D::new(10.0, 0.0, 0.0);
        let mass = system.particles().mass[0];

        let max_ke = max_per_atom_ke(&system);
        let expected = 0.5 * mass * 100.0;
        assert!((max_ke - expected).abs() < 1e-10);
    }
}
