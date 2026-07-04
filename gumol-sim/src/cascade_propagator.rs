// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! [`Propagator`] adapter for [`CascadeSimulation`].
//!
//! Architecture decision (Dev 07): cascades flow through the same
//! `Simulation::run` path as MD/MC/min by wrapping the library-only
//! cascade driver in a propagator that executes the full workflow in
//! [`Propagator::setup`] (typical `nsteps = 0`).

use gumol_core::{DegreesOfFreedom, System};

use crate::output::Output;
use crate::propagator::{Propagator, TemperatureStrategy};
use crate::radiation::{CascadeConfig, CascadeSimulation};

/// Propagator wrapper that runs a full radiation cascade in `setup`.
pub struct CascadePropagator {
    cascade: CascadeSimulation,
    completed: bool,
}

impl CascadePropagator {
    /// Create a propagator from parsed cascade configuration.
    pub fn new(config: CascadeConfig) -> CascadePropagator {
        CascadePropagator {
            cascade: CascadeSimulation::new(config),
            completed: false,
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

    fn attach_output(&mut self, output: Box<dyn Output>, _frequency: u64) {
        self.cascade.add_output(output);
    }

    fn setup(&mut self, system: &mut System) {
        if !self.completed {
            let _report = self.cascade.run(system);
            self.completed = true;
        }
    }

    fn propagate(&mut self, _: &mut System) {
        // Full cascade already ran in setup; extra nsteps are no-ops.
    }
}
