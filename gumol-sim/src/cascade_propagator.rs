// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! [`Propagator`] adapter for [`CascadeSimulation`].
//!
//! Each call to `propagate` integrates one cascade step.

use gumol_core::{DegreesOfFreedom, System};

use crate::output::Output;
use crate::propagator::{Propagator, TemperatureStrategy};
use crate::radiation::{CascadeConfig, CascadePhase, CascadeReport, CascadeSimulation};

/// Propagator exposing a cascade one integration step at a time.
pub struct CascadePropagator {
    cascade: CascadeSimulation,
    report: Option<CascadeReport>,
}

impl CascadePropagator {
    /// Create a propagator from parsed cascade configuration.
    pub fn new(config: CascadeConfig) -> CascadePropagator {
        CascadePropagator {
            cascade: CascadeSimulation::new(config),
            report: None,
        }
    }
}

impl Propagator for CascadePropagator {
    fn temperature_strategy(&self) -> TemperatureStrategy {
        TemperatureStrategy::Velocities
    }

    fn degrees_of_freedom(&self, _: &System) -> DegreesOfFreedom {
        DegreesOfFreedom::Particles
    }

    fn prefers_neighbor_list(&self) -> bool {
        true
    }

    fn attach_output(&mut self, output: Box<dyn Output>, frequency: u64) {
        self.cascade.add_output_with_frequency(output, frequency);
    }

    fn setup(&mut self, system: &mut System) {
        self.report = None;
        self.cascade.setup(system);
    }
    fn propagate(&mut self, system: &mut System) {
        self.cascade.step(system);
    }
    fn is_complete(&self) -> bool {
        self.cascade.phase() == CascadePhase::Complete
    }
    fn timestep_fs(&self) -> Option<f64> {
        Some(self.cascade.last_timestep())
    }
    fn updates_system_time(&self) -> bool {
        true
    }
    fn finish(&mut self, system: &System) {
        self.report = Some(self.cascade.finish(system));
    }
    fn cascade_report(&self) -> Option<&CascadeReport> {
        self.report.as_ref()
    }
}
