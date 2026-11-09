// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use toml::de::from_str as parse_toml;
use toml::value::Table;

use std::cell::RefCell;
use std::fs::File;
use std::io::prelude::*;
use std::path::{Path, PathBuf};

use gumol_core::System;
use gumol_sim::Simulation;

use crate::validate;
use crate::Error;

mod cascade;
mod cmap;
mod dosimetry;
mod force_capping;
mod gpu;
mod ionization;
mod logging;
mod mc;
mod md;
mod min;
mod outputs;
mod propagator;
mod radiation;
mod safety;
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
    /// Optional `[dosimetry]` block. It does not replace `[radiation]`.
    pub dosimetry: Option<gumol_sim::radiation::advanced::dosimetry::DosimetryTomlSettings>,
    /// Optional `[ionization]` block. It runs once before the propagator.
    pub ionization: Option<gumol_sim::radiation::advanced::ionization::IonizationTomlSettings>,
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
    /// Residue topology from `pdb_reader = "native"`, when that reader was used.
    pdb_topology: RefCell<Option<gumol_sim::pdb::Topology>>,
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
            pdb_topology: RefCell::new(None),
        })
    }

    /// Residue topology captured when the system used `pdb_reader = "native"`.
    pub fn pdb_topology(&self) -> Option<gumol_sim::pdb::Topology> {
        self.pdb_topology.borrow().clone()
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
        self.validate_file_collisions()?;
        self.setup_logging(attach_outputs)?;
        let mut system = self.read_system()?;
        self.apply_cmap(&mut system)?;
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
        let dosimetry = self.read_dosimetry()?;
        let ionization = self.read_ionization()?;
        let gpu_profile = self.read_gpu_profile()?;
        self.validate_analysis_for_system(&system)?;
        let simulation = self.read_simulation_for_system(attach_outputs, Some(&system))?;

        Ok(Config {
            system: system,
            simulation: simulation,
            nsteps: nsteps,
            radiation: radiation,
            dosimetry: dosimetry,
            ionization: ionization,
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

#[cfg(test)]
mod velocity_seed {
    use std::path::PathBuf;

    use super::Input;

    fn system(seed: &str) -> gumol_core::System {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../examples/velocity_seed.toml");
        let text = format!(
            r#"
[input]
version = 1

[[systems]]
file = "data/water_small.pdb"
velocities = {{init = "310.15 K"{seed}}}
"#
        );
        let input = Input::from_str(path, &text).expect("input");
        input.read_system().expect("system")
    }

    fn component(system: &gumol_core::System, index: usize) -> f64 {
        system.particles().into_iter().next().expect("particle").velocity[index]
    }

    #[test]
    fn an_omitted_seed_keeps_the_builtin_initializer() {
        let first = system("");
        let second = system("");
        assert!((component(&first, 0) - component(&second, 0)).abs() < 1e-12);
    }

    #[test]
    fn distinct_seeds_draw_distinct_velocities() {
        let first = system(", seed = 1");
        let again = system(", seed = 1");
        let other = system(", seed = 2");
        assert!((component(&first, 0) - component(&again, 0)).abs() < 1e-12);
        let separated =
            (0..3).any(|index| (component(&first, index) - component(&other, index)).abs() > 1e-6);
        assert!(separated);
    }
}

#[cfg(test)]
mod native_pdb {
    use std::fs;
    use std::path::PathBuf;

    use super::Input;

    fn scratch() -> PathBuf {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../target/native-pdb-test")
            .join(std::process::id().to_string());
        fs::create_dir_all(&path).expect("scratch");
        path
    }

    #[test]
    fn native_reader_keeps_the_residue_and_lets_the_cell_key_override() {
        let dir = scratch();
        let pdb = dir.join("water.pdb");
        fs::write(
            &pdb,
            "CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1\n\
             HETATM    1  O   HOH A   1       1.000   2.000   3.000  1.00  0.00           O\n\
             END\n",
        )
        .expect("pdb");
        let text = format!(
            r#"
[input]
version = 1
[[systems]]
file = "{}"
pdb_reader = "native"
cell = 12
"#,
            pdb.display()
        );
        let input = Input::from_str(dir.join("input.toml"), &text).expect("input");
        let system = input.read_system().expect("system");
        assert_eq!(system.size(), 1);
        assert!((system.cell.lengths()[0] - 12.0).abs() < 1e-9);
        let topology = input.pdb_topology().expect("topology");
        assert_eq!(topology.residues[0].name.trim(), "HOH");
        assert_eq!(system.particles().name[0], "O");
    }

    #[test]
    fn native_reader_rejects_a_non_pdb_path() {
        let dir = scratch();
        let xyz = dir.join("helium.xyz");
        fs::write(&xyz, "1\n\nHe 0 0 0\n").expect("xyz");
        let text = format!(
            r#"
[input]
version = 1
[[systems]]
file = "{}"
pdb_reader = "native"
"#,
            xyz.display()
        );
        let input = Input::from_str(dir.join("input.toml"), &text).expect("input");
        let Err(error) = input.read_system() else {
            panic!("a non-PDB path was accepted");
        };
        assert!(error.to_string().contains(".pdb"));
    }
}
