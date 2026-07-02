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

use crate::md::{AdaptiveTimestep, Control, ElectronicStopping, Integrator, MolecularDynamics};
use crate::output::Output;
use crate::Simulation;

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

    /// Write trajectory/output files every N integration steps during the
    /// ballistic, thermal-spike, and relaxation phases. A value of `1`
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
    outputs: Vec<Box<dyn Output>>,
}

impl CascadeSimulation {
    /// Create a new cascade simulation with the given configuration.
    pub fn new(config: CascadeConfig) -> CascadeSimulation {
        CascadeSimulation {
            config,
            phase: CascadePhase::Equilibration,
            outputs: Vec::new(),
        }
    }

    /// Add an output to write during the simulation.
    pub fn add_output(&mut self, output: Box<dyn Output>) {
        self.outputs.push(output);
    }

    /// Get the current simulation phase.
    pub fn phase(&self) -> CascadePhase {
        self.phase
    }

    /// Run the complete cascade simulation.
    pub fn run(&mut self, system: &mut System) -> CascadeReport {
        // Capture reference lattice for damage analysis
        let mut damage_analysis = DamageAnalysis::new(system);
        damage_analysis.set_threshold(self.config.damage_threshold);

        let mut peak_temperature = system.temperature();
        let mut ballistic_steps = 0;
        let mut thermal_spike_steps = 0;
        let mut relaxation_steps_done = 0;

        // Phase 1: Equilibration
        self.phase = CascadePhase::Equilibration;
        if self.config.equilibration_steps > 0 {
            info!("Cascade: Equilibration phase ({} steps)", self.config.equilibration_steps);
            let md = MolecularDynamics::new(self.config.dt_max_relaxation);
            let mut sim = Simulation::new(Box::new(md));
            sim.run(system, self.config.equilibration_steps);
        }

        // Phase 2: Inject PKA
        info!(
            "Cascade: Injecting PKA (atom {}, {:.1} eV)",
            self.config.pka.atom_index(),
            self.config.pka.energy_ev()
        );
        self.config.pka.apply(system);

        // Phase 3: Ballistic phase with adaptive timestep + electronic stopping
        self.phase = CascadePhase::Ballistic;
        info!("Cascade: Ballistic phase (max {} steps)", self.config.max_cascade_steps);

        let ke_threshold_internal =
            self.config.ballistic_ke_threshold_ev * gumol_core::units::from(1.0, "eV").unwrap();

        let mut integrator = AdaptiveTimestep::new(
            self.config.dt_max_ballistic,
            self.config.dt_min,
            self.config.max_displacement,
        );
        integrator.setup(system);

        let mut stopping = ElectronicStopping::with_timestep(
            self.config.electronic_stopping_beta,
            self.config.electronic_stopping_threshold,
            self.config.dt_max_ballistic,
        );

        // Ensure neighbor list is active
        if system.neighbor_list().is_none() {
            system.enable_neighbor_list();
        }

        for step in 0..self.config.max_cascade_steps {
            integrator.integrate(system);
            // Use the actual (adaptive) timestep of this step so the friction
            // integrates over physical time
            stopping.set_timestep(integrator.current_dt());
            stopping.control(system);
            system.step += 1;
            system.update_neighbor_list();

            let temperature = system.temperature();
            peak_temperature = peak_temperature.max(temperature);

            // Write outputs at the configured stride
            if self.config.output_frequency > 0 && step % self.config.output_frequency == 0 {
                for output in &mut self.outputs {
                    output.write(system);
                }
            }

            // Check phase transition based on max per-atom kinetic energy
            let max_ke = max_per_atom_ke(system);

            match self.phase {
                CascadePhase::Ballistic => {
                    ballistic_steps += 1;
                    if max_ke < ke_threshold_internal {
                        self.phase = CascadePhase::ThermalSpike;
                        info!(
                            "Cascade: Ballistic -> Thermal Spike at step {} (max KE = {:.2} eV)",
                            step,
                            max_ke / gumol_core::units::from(1.0, "eV").unwrap()
                        );
                    }
                }
                CascadePhase::ThermalSpike => {
                    thermal_spike_steps += 1;
                    if temperature < self.config.thermal_spike_temperature_k {
                        self.phase = CascadePhase::Relaxation;
                        info!(
                            "Cascade: Thermal Spike -> Relaxation at step {} (T = {:.1} K)",
                            step, temperature
                        );
                        break;
                    }
                }
                _ => break,
            }
        }

        // Phase 4: Relaxation with larger timestep
        if self.config.relaxation_steps > 0 {
            self.phase = CascadePhase::Relaxation;
            info!("Cascade: Relaxation phase ({} steps)", self.config.relaxation_steps);

            let mut relax_integrator = AdaptiveTimestep::new(
                self.config.dt_max_relaxation,
                self.config.dt_min,
                self.config.max_displacement * 2.0,
            );
            relax_integrator.setup(system);

            for step in 0..self.config.relaxation_steps {
                relax_integrator.integrate(system);
                system.step += 1;
                system.update_neighbor_list();
                relaxation_steps_done += 1;

                if self.config.output_frequency > 0 && step % self.config.output_frequency == 0 {
                    for output in &mut self.outputs {
                        output.write(system);
                    }
                }
            }
        }

        // Phase 5: Damage analysis
        self.phase = CascadePhase::Complete;
        info!(
            "Cascade: Damage tally (displacement threshold = {:.3} Å)",
            self.config.damage_threshold
        );
        let damage = damage_analysis.analyze(system);

        let total_steps = self.config.equilibration_steps
            + ballistic_steps
            + thermal_spike_steps
            + relaxation_steps_done;

        let report = CascadeReport {
            damage,
            total_steps,
            equilibration_steps: self.config.equilibration_steps,
            ballistic_steps,
            thermal_spike_steps,
            relaxation_steps: relaxation_steps_done,
            peak_temperature,
            final_temperature: system.temperature(),
        };

        info!("Cascade: Complete\n{}", report);
        report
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
