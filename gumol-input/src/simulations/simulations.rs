// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use gumol_sim::Simulation;
use toml::value::Table;

use crate::extract;
use crate::{Error, Input};

impl Input {
    /// Get the the simulation.
    pub fn read_simulation(&self) -> Result<Simulation, Error> {
        self.read_simulation_with_outputs(true)
    }

    pub(crate) fn read_simulation_with_outputs(
        &self,
        attach_outputs: bool,
    ) -> Result<Simulation, Error> {
        self.read_simulation_for_system(attach_outputs, None)
    }

    pub(crate) fn read_simulation_for_system(
        &self,
        attach_outputs: bool,
        system: Option<&gumol_core::System>,
    ) -> Result<Simulation, Error> {
        self.validate_file_collisions()?;
        let mut propagator = self.read_propagator()?;
        if let Some(system) = system {
            propagator.validate_system(system).map_err(Error::from)?;
        }
        let outputs = if attach_outputs {
            self.read_outputs()?
        } else {
            self.validate_outputs()?;
            Vec::new()
        };
        let is_cascade = self.is_cascade_propagator()?;

        if is_cascade {
            for (output, frequency) in outputs {
                propagator.attach_output(output, frequency);
            }
        } else {
            let mut simulation = Simulation::new(propagator);
            for (output, frequency) in outputs {
                simulation.add_output_with_frequency(output, frequency);
            }
            return Ok(simulation);
        }

        Ok(Simulation::new(propagator))
    }

    pub(crate) fn is_cascade_propagator(&self) -> Result<bool, Error> {
        let config = self.simulation_table()?;
        let propagator = extract::table("propagator", config, "simulation")?;
        Ok(extract::typ(propagator, "propagator")? == "Cascade")
    }

    /// Get the number of steps in the simulation.
    pub(crate) fn read_nsteps(&self) -> Result<usize, Error> {
        let simulation = self.simulation_table()?;
        let nsteps = simulation
            .get("nsteps")
            .ok_or(Error::from("missing 'nsteps' key in simulation"))?;

        let nsteps = nsteps.as_integer().ok_or(Error::from("'nsteps' key must be an integer"))?;

        if nsteps == 0 && self.is_cascade_propagator()? {
            let config = self.read_cascade()?;
            return config
                .equilibration_steps
                .checked_add(config.max_cascade_steps)
                .and_then(|n| n.checked_add(config.relaxation_steps))
                .ok_or_else(|| Error::from("cascade step budget overflows"));
        }
        usize::try_from(nsteps).map_err(|_| Error::from("'nsteps' must be a non-negative integer"))
    }

    /// Get the simulation TOML table.
    pub(crate) fn simulation_table(&self) -> Result<&Table, Error> {
        let simulations = extract::slice("simulations", &self.config, "input file")?;
        if simulations.len() != 1 {
            return Err(Error::from("only one simulation is supported in the input"));
        }

        let simulation =
            simulations[0].as_table().ok_or(Error::from("simulations should be tables"))?;

        return Ok(simulation);
    }
}
