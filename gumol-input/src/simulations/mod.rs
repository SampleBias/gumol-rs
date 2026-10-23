// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use toml::de::from_str as parse_toml;
use toml::value::Table;

use std::fs::File;
use std::io::prelude::*;
use std::path::{Path, PathBuf};

use gumol_core::System;
use gumol_sim::Simulation;

use crate::validate;
use crate::Error;

mod cascade;
mod force_capping;
mod gpu;
mod logging;
mod mc;
mod md;
mod min;
mod outputs;
mod propagator;
mod radiation;
#[allow(clippy::module_inception)]
mod simulations;
mod system;

pub use self::cascade::CascadeTomlSettings;
#[allow(unused_imports)]
pub use self::force_capping::ForceCappingSettings;
pub use self::logging::{setup_agent_logger, setup_default_logger};
#[allow(unused_imports)] // Re-export for library users
pub use gumol_sim::radiation::run_radiation_report;
pub use gumol_sim::radiation::RadiationTomlSettings;

/// A configuration about how to run a single simulation. This contains the
/// system to simulate, the simulation itself and the number of steps to run
/// the simulation.
pub struct Config {
    /// The simulated system
    pub system: System,
    /// The simulation object
    pub simulation: Simulation,
    /// The simulation duration
    pub nsteps: usize,
    /// Optional `[radiation]` block: environment logging and sampled tracks (CPU, pre-MD).
    pub radiation: Option<RadiationTomlSettings>,
    /// Optional `[gpu] profile` name for CLI GPU setup.
    pub gpu_profile: Option<String>,
    /// Parsed `[cascade]` metadata when propagator type is Cascade.
    pub cascade: Option<CascadeTomlSettings>,
}

/// An input file for Gumol.
pub struct Input {
    /// The input file path
    path: PathBuf,
    /// The TOML configuration
    config: Table,
}

impl Input {
    /// Read the file at `Path` and create a new `Input` from it.
    pub fn new<P: Into<PathBuf>>(path: P) -> Result<Input, Error> {
        let path = path.into();
        let mut file = try_io!(File::open(&path), path);
        let mut buffer = String::new();
        let _ = try_io!(file.read_to_string(&mut buffer), path);
        return Input::from_str(path, &buffer);
    }

    /// Read the `Input` from a TOML formatted string.
    pub fn from_str(path: PathBuf, string: &str) -> Result<Input, Error> {
        let config = parse_toml(string).map_err(|err| Error::TOML(Box::new(err)))?;
        validate(&config)?;
        Ok(Input {
            path: path,
            config: config,
        })
    }

    /// Read input file and get the corresponding `Config`
    pub fn read(&self) -> Result<Config, Error> {
        self.read_config(true)
    }

    /// Validate the simulation configuration and referenced input files
    /// without opening or truncating configured simulation outputs. Output
    /// destinations are opened and checked only by [`Input::read`].
    pub fn validate(&self) -> Result<Config, Error> {
        self.read_config(false)
    }

    fn read_config(&self, attach_outputs: bool) -> Result<Config, Error> {
        self.setup_logging(attach_outputs)?;
        let mut system = self.read_system()?;
        if !system.cell.is_infinite()
            && (!system.cell.volume().is_finite() || system.cell.volume() <= 0.0)
        {
            return Err(Error::from("unit cell must have finite positive volume"));
        }
        for particle in system.particles() {
            if !particle.mass.is_finite()
                || *particle.mass < 0.0
                || !particle.charge.is_finite()
                || !particle.position.iter().all(|v| v.is_finite())
                || !particle.velocity.iter().all(|v| v.is_finite())
            {
                return Err(Error::from("particle coordinates, velocities, masses and charges must be finite; masses must be non-negative"));
            }
        }
        self.apply_force_capping(&mut system)?;
        let is_cascade = self.is_cascade_propagator()?;
        let cascade = if is_cascade {
            Some(self.read_cascade_settings()?)
        } else {
            None
        };
        if let Some(ref settings) = cascade {
            if settings.config.pka.atom_index() >= system.size() {
                return Err(Error::from("cascade PKA atom index out of range"));
            }
            if let Some(ref particle) = settings.particle {
                log::info!("Cascade projectile label: {particle}");
            }
        }
        let nsteps = self.read_nsteps()?;
        let radiation = self.read_radiation()?;
        let gpu_profile = self.read_gpu_profile()?;
        let simulation = self.read_simulation_with_outputs(attach_outputs)?;

        Ok(Config {
            system: system,
            simulation: simulation,
            nsteps: nsteps,
            radiation: radiation,
            gpu_profile: gpu_profile,
            cascade: cascade,
        })
    }
}

fn get_input_path<P1: AsRef<Path>, P2: AsRef<Path>>(root: P1, path: P2) -> PathBuf {
    let path = PathBuf::from(path.as_ref());
    if path.is_absolute() {
        path
    } else {
        let parent = root.as_ref().parent().expect("Could not get parent path");
        parent.join(path)
    }
}
