// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use gumol_sim::{CascadePropagator, Minimization, MolecularDynamics, MonteCarlo, Propagator};

use crate::extract;
use crate::Input;
use crate::{Error, FromToml, FromTomlWithData};

impl Input {
    /// Get the the simulation propagator.
    pub(crate) fn read_propagator(&self) -> Result<Box<dyn Propagator>, Error> {
        let config = self.simulation_table()?;
        let propagator = extract::table("propagator", config, "simulation")?;
        match extract::typ(propagator, "propagator")? {
            "MolecularDynamics" => Ok(Box::new(MolecularDynamics::from_toml(propagator)?)),
            "MonteCarlo" => Ok(Box::new(MonteCarlo::from_toml(propagator, self.path.clone())?)),
            "Minimization" => Ok(Box::new(Minimization::from_toml(propagator)?)),
            "Cascade" => Ok(Box::new(CascadePropagator::new(self.read_cascade()?))),
            other => Err(Error::from(format!("unknown propagator type '{other}'"))),
        }
    }
}
