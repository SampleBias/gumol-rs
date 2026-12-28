// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! A propagator is responsible for updating the system during a simulation
use gumol_core::{DegreesOfFreedom, System};

use crate::recovery::CliCheckpoint;
use crate::SimulationError;

/// Possible temperature computation strategies. Different propagators needs
/// different ways to compute the temperature: Monte Carlo temperature is a
/// constant of the simulation, whereas for molecular dynamics we use the
/// instantaneous velocities.
#[derive(Clone, PartialEq, Debug)]
pub enum TemperatureStrategy {
    /// No specific strategy, use whatever strategy was already in use.
    None,
    /// Use the instantaneous velocities to compute the temperature
    Velocities,
    /// Use a fixed external temperature
    External(f64),
}

/// The propagator trait is the main algorithm of a simulation, i.e. the one
/// which update the system. The main function here is `propagate`, which
/// should propagate the simulation for one step.
pub trait Propagator {
    /// True while awaiting the first setup of an experimental NPT resumed segment.
    fn experimental_npt_resume_pending(&self) -> bool {
        false
    }
    /// Capture a supported experimental molecular-NPT checkpoint.
    fn capture_experimental_npt_checkpoint(
        &self,
        _: &System,
        _: &str,
        _: &str,
    ) -> Result<crate::recovery::ExperimentalNptCheckpoint, String> {
        Err("propagator does not support experimental molecular-NPT checkpoints".into())
    }
    /// Check supported system properties without modifying state or outputs.
    fn validate_system(&self, _system: &System) -> Result<(), String> {
        Ok(())
    }
    /// Capture the CSVR random stream when the propagator supports it.
    fn csvr_random_state(&self) -> Result<crate::md::CSVRRandomState, &'static str> {
        Err("propagator does not expose a CSVR random stream")
    }
    /// Restore the CSVR random stream when the propagator supports it.
    fn restore_csvr_random_state(
        &mut self,
        _state: &crate::md::CSVRRandomState,
    ) -> Result<(), &'static str> {
        Err("propagator does not expose a CSVR random stream")
    }
    /// Whether the requested workflow has completed before its step budget.
    fn is_complete(&self) -> bool {
        false
    }
    /// Physical duration of the last step, or None for MC/minimization.
    fn timestep_fs(&self) -> Option<f64> {
        None
    }
    /// Whether `propagate` updates the system's physical clock itself.
    fn updates_system_time(&self) -> bool {
        false
    }
    /// Report from a completed or bounded cascade run.
    fn cascade_report(&self) -> Option<&crate::radiation::CascadeReport> {
        None
    }
    /// Get the temperature computation strategy for this propagator.
    ///
    /// This function is called once at thr beginning of the simulation
    fn temperature_strategy(&self) -> TemperatureStrategy;

    /// Get the number of degrees of freedom simulated by this propagator
    ///
    /// This function is called once at thr beginning of the simulation
    fn degrees_of_freedom(&self, system: &System) -> DegreesOfFreedom;

    /// Whether this propagator benefits from a cell-list based neighbor list
    /// for force computations. When this returns `true`, the simulation will
    /// automatically enable a neighbor list on large systems that do not have
    /// one configured yet.
    fn prefers_neighbor_list(&self) -> bool {
        false
    }

    /// Setup code, preparing all the meta-information needed about the
    /// simulation.
    fn setup(&mut self, _: &mut System) {}

    /// Fallible setup hook used by [`crate::Simulation::try_run`].
    fn try_setup(&mut self, system: &mut System) -> Result<(), SimulationError> {
        self.setup(system);
        Ok(())
    }

    /// Propagate the system for one simulation step.
    fn propagate(&mut self, system: &mut System);

    /// Fallible step propagation used by [`crate::Simulation::try_run`].
    fn try_propagate(&mut self, system: &mut System) -> Result<(), SimulationError> {
        self.propagate(system);
        Ok(())
    }

    /// Fallible step propagation allowing GPU-resident propagators to defer
    /// host position/velocity/acceleration synchronization on non-output steps.
    fn try_propagate_step(
        &mut self,
        system: &mut System,
        _sync_host_positions_velocities: bool,
        _sync_host_accelerations: bool,
    ) -> Result<(), SimulationError> {
        self.try_propagate(system)
    }

    /// Capture a unified CLI checkpoint when supported by this propagator.
    fn capture_cli_checkpoint(
        &self,
        _: &System,
        _: &str,
        _: &str,
    ) -> Result<CliCheckpoint, String> {
        Err("propagator does not support CLI checkpoints".into())
    }

    /// Restore a unified CLI checkpoint prior to [`Self::try_setup`].
    fn restore_cli_checkpoint(
        &mut self,
        _: &CliCheckpoint,
        _: &mut System,
        _: &str,
        _: &str,
    ) -> Result<(), String> {
        Err("propagator does not support CLI checkpoints".into())
    }

    /// Finish the simulation, and maybe output some information about it
    fn finish(&mut self, _: &System) {}

    /// Attach a trajectory or analysis output before the run starts.
    ///
    /// Most propagators ignore this; [`CascadePropagator`](crate::CascadePropagator)
    /// collects outputs and writes them during the cascade integration loop.
    fn attach_output(&mut self, _output: Box<dyn crate::output::Output>, _frequency: u64) {}
}
