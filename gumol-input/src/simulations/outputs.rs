// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use std::path::PathBuf;
use toml::value::Table;

use gumol_core::System;
use gumol_sim::output::Output;
use gumol_sim::output::{CellOutput, CustomOutput, ForcesOutput, PDBOutput, StressOutput};
use gumol_sim::output::{EnergyOutput, PropertiesOutput, TrajectoryOutput};

use crate::extract;
use crate::{Error, FromToml, Input};

pub type OutputFrequency = (Box<dyn Output>, u64);

impl Input {
    /// Parse output specifications without opening any destinations.
    pub(crate) fn validate_outputs(&self) -> Result<(), Error> {
        let config = self.simulation_table()?;
        if let Some(outputs) = config.get("outputs") {
            let outputs = outputs
                .as_array()
                .ok_or(Error::from("'outputs' must be an array of tables in simulation"))?;
            for output in outputs {
                let output = output
                    .as_table()
                    .ok_or(Error::from("'outputs' must be an array of tables in simulation"))?;
                let _ = output_frequency(output)?;
                match extract::typ(output, "output")?.to_lowercase().as_str() {
                    "trajectory" | "properties" | "energy" | "stress" | "forces" | "cell"
                    | "pdb" => {
                        let _ = get_file(output)?;
                    }
                    "custom" => {
                        let _ = get_file(output)?;
                        let template = extract::str("template", output, "custom output")?;
                        CustomOutput::validate_template(template)
                            .map_err(|e| Error::from(e.to_string()))?;
                    }
                    other => return Err(Error::from(format!("unknown output type '{other}'"))),
                }
            }
        }
        Ok(())
    }
    /// Get the the simulation outputs.
    pub(crate) fn read_outputs(&self) -> Result<Vec<OutputFrequency>, Error> {
        self.validate_outputs()?;
        let config = self.simulation_table()?;
        if let Some(outputs) = config.get("outputs") {
            let outputs = outputs
                .as_array()
                .ok_or(Error::from("'outputs' must be an array of tables in simulation"))?;

            let mut result = Vec::new();
            for output in outputs {
                let output = output
                    .as_table()
                    .ok_or(Error::from("'outputs' must be an array of tables in simulation"))?;

                let frequency =
                    if !output.contains_key("frequency") && self.is_cascade_propagator()? {
                        self.read_cascade()?.output_frequency as u64
                    } else {
                        output_frequency(output)?
                    };

                let typ = extract::typ(output, "output")?;
                let output: Box<dyn Output> = match &*typ.to_lowercase() {
                    "trajectory" => Box::new(TrajectoryOutput::from_toml(output)?),
                    "properties" => Box::new(PropertiesOutput::from_toml(output)?),
                    "energy" => Box::new(EnergyOutput::from_toml(output)?),
                    "stress" => Box::new(StressOutput::from_toml(output)?),
                    "forces" => Box::new(ForcesOutput::from_toml(output)?),
                    "cell" => Box::new(CellOutput::from_toml(output)?),
                    "custom" => Box::new(CustomOutput::from_toml(output)?),
                    "pdb" => Box::new(PdbTrajectoryOutput::from_toml(output)?),
                    other => return Err(Error::from(format!("unknown output type '{other}'"))),
                };

                result.push((output, frequency));
            }
            Ok(result)
        } else {
            Ok(Vec::new())
        }
    }
}

fn output_frequency(config: &Table) -> Result<u64, Error> {
    let frequency = match config.get("frequency") {
        Some(value) => value
            .as_integer()
            .ok_or(Error::from("'frequency' must be an integer in output"))?,
        None => 1,
    };
    if frequency <= 0 {
        return Err(Error::from("'frequency' must be positive in output"));
    }
    Ok(frequency as u64)
}

fn get_file(config: &Table) -> Result<&str, Error> {
    let file = config.get("file").ok_or(Error::from("missing 'file' key in output"))?;

    file.as_str().ok_or(Error::from("'file' must be a string in output"))
}

impl FromToml for TrajectoryOutput {
    fn from_toml(config: &Table) -> Result<TrajectoryOutput, Error> {
        let path = get_file(config)?;
        let output = TrajectoryOutput::new(path)?;
        Ok(output)
    }
}

impl FromToml for CellOutput {
    fn from_toml(config: &Table) -> Result<CellOutput, Error> {
        let path = get_file(config)?;
        let output = try_io!(CellOutput::new(path), PathBuf::from(path));
        Ok(output)
    }
}

impl FromToml for EnergyOutput {
    fn from_toml(config: &Table) -> Result<EnergyOutput, Error> {
        let path = get_file(config)?;
        let output = try_io!(EnergyOutput::new(path), PathBuf::from(path));
        Ok(output)
    }
}

impl FromToml for PropertiesOutput {
    fn from_toml(config: &Table) -> Result<PropertiesOutput, Error> {
        let path = get_file(config)?;
        let output = try_io!(PropertiesOutput::new(path), PathBuf::from(path));
        Ok(output)
    }
}

impl FromToml for StressOutput {
    fn from_toml(config: &Table) -> Result<StressOutput, Error> {
        let path = get_file(config)?;
        let output = try_io!(StressOutput::new(path), PathBuf::from(path));
        Ok(output)
    }
}

impl FromToml for ForcesOutput {
    fn from_toml(config: &Table) -> Result<ForcesOutput, Error> {
        let path = get_file(config)?;
        let output = try_io!(ForcesOutput::new(path), PathBuf::from(path));
        Ok(output)
    }
}

impl FromToml for CustomOutput {
    fn from_toml(config: &Table) -> Result<CustomOutput, Error> {
        let path = get_file(config)?;
        let template = extract::str("template", config, "custom output")?;
        let output = try_io!(CustomOutput::new(path, template), PathBuf::from(path));
        Ok(output)
    }
}

impl FromToml for PDBOutput {
    fn from_toml(config: &Table) -> Result<PDBOutput, Error> {
        let path = get_file(config)?;
        let output = try_io!(PDBOutput::new(path), PathBuf::from(path));
        Ok(output)
    }
}

/// Adapter so [`PDBOutput`] can be used from TOML `outputs` sections.
struct PdbTrajectoryOutput(PDBOutput);

impl FromToml for PdbTrajectoryOutput {
    fn from_toml(config: &Table) -> Result<PdbTrajectoryOutput, Error> {
        Ok(PdbTrajectoryOutput(PDBOutput::from_toml(config)?))
    }
}

impl Output for PdbTrajectoryOutput {
    fn setup(&mut self, _: &System) {}

    fn write(&mut self, system: &System) {
        if let Err(err) = self.0.write(system) {
            log::error!("PDB output write failed: {err}");
        }
    }

    fn finish(&mut self, _: &System) {}
}
