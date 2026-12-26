// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use std::fs;
use std::path::{Component, Path, PathBuf};
use toml::value::Table;

use gumol_core::units;
use gumol_core::System;
use gumol_sim::analysis::AnalysisPlan;
use gumol_sim::output::ConstraintHistoryOutput;
use gumol_sim::output::Output;
use gumol_sim::output::{AnalysisOutput, EnergyOutput, PropertiesOutput, TrajectoryOutput};
use gumol_sim::output::{CellOutput, CustomOutput, ForcesOutput, PDBOutput, StressOutput};

use crate::analysis::parse_analysis;
use crate::extract;
use crate::simulations::get_input_path;
use crate::{Error, FromToml, Input};

pub type OutputFrequency = (Box<dyn Output>, u64);

impl Input {
    /// Check analysis atom selections and topology before opening outputs.
    pub(crate) fn validate_analysis_for_system(&self, system: &System) -> Result<(), Error> {
        let config = self.simulation_table()?;
        if let Some(outputs) = config.get("outputs") {
            let outputs = outputs
                .as_array()
                .ok_or(Error::from("'outputs' must be an array of tables in simulation"))?;
            for output in outputs {
                let output = output
                    .as_table()
                    .ok_or(Error::from("'outputs' must be an array of tables in simulation"))?;
                let typ = extract::typ(output, "output")?;
                let timed_trajectory = typ.eq_ignore_ascii_case("trajectory")
                    && Path::new(get_file(output)?)
                        .extension()
                        .and_then(|ext| ext.to_str())
                        .is_some_and(|ext| {
                            ["gro", "xtc", "trr"].iter().any(|name| ext.eq_ignore_ascii_case(name))
                        });
                if (typ.eq_ignore_ascii_case("analysis") || timed_trajectory)
                    && molecular_dynamics_timestep(self)?.is_none()
                    && !self.is_cascade_propagator()?
                {
                    return Err(Error::from("analysis and GRO/XTC/TRR trajectory outputs require a propagator with physical time; use a time-free trajectory format for Monte Carlo or minimization"));
                }
                if typ.eq_ignore_ascii_case("analysis") {
                    let plan = analysis_plan(self, output)?;
                    let _ = gumol_sim::analysis::resolve(&plan, system)
                        .map_err(|err| Error::from(format!("analysis selections: {err}")))?;
                }
                if typ.eq_ignore_ascii_case("constraints") {
                    let monitor = gumol_sim::md::ConstraintMonitor::hydrogen_bonds(system)
                        .map_err(Error::from)?;
                    if monitor.targets().is_empty() {
                        return Err(Error::from(
                            "constraints output requires active constrained distances",
                        ));
                    }
                }
            }
        }
        Ok(())
    }
    /// Paths of configured trajectory outputs supported by the viewer handoff.
    pub fn viewer_outputs(&self) -> Result<Vec<PathBuf>, Error> {
        self.validate_outputs()?;
        let config = self.simulation_table()?;
        let mut paths = Vec::new();
        if let Some(outputs) = config.get("outputs").and_then(|v| v.as_array()) {
            for output in outputs {
                let table = output.as_table().ok_or(Error::from("invalid output table"))?;
                let typ = extract::typ(table, "output")?.to_lowercase();
                let path = PathBuf::from(get_file(table)?);
                let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_lowercase();
                if typ == "pdb"
                    || (typ == "trajectory" && matches!(ext.as_str(), "xyz" | "pdb" | "dcd"))
                {
                    paths.push(path);
                }
            }
        }
        Ok(paths)
    }
    /// Parse output specifications without opening any destinations.
    pub(crate) fn validate_outputs(&self) -> Result<(), Error> {
        let config = self.simulation_table()?;
        if let Some(outputs) = config.get("outputs") {
            let outputs = outputs
                .as_array()
                .ok_or(Error::from("'outputs' must be an array of tables in simulation"))?;
            let mut destinations: Vec<(PathBuf, Option<fs::Metadata>)> = Vec::new();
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
                    "analysis" => {
                        let _ = get_file(output)?;
                        let _ = analysis_plan(self, output)?;
                    }
                    "constraints" => {
                        let _ = get_file(output)?;
                        validate_constraint_history(self, output)?;
                    }
                    other => return Err(Error::from(format!("unknown output type '{other}'"))),
                }
                let path = PathBuf::from(get_file(output)?);
                let resolved = output_identity(&path)?;
                let metadata = fs::metadata(&path).ok();
                if destinations.iter().any(|(other, other_metadata)| {
                    *other == resolved || same_file(metadata.as_ref(), other_metadata.as_ref())
                }) {
                    return Err(Error::from(format!(
                        "multiple outputs refer to the same destination '{}'",
                        path.display()
                    )));
                }
                destinations.push((resolved, metadata));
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
                    "constraints" => {
                        let path = get_file(output)?;
                        Box::new(try_io!(ConstraintHistoryOutput::new(path), PathBuf::from(path)))
                    }
                    "custom" => Box::new(CustomOutput::from_toml(output)?),
                    "pdb" => Box::new(PdbTrajectoryOutput::from_toml(output)?),
                    "analysis" => {
                        let path = get_file(output)?;
                        let plan = analysis_plan(self, output)?;
                        Box::new(try_io!(AnalysisOutput::new(path, plan), PathBuf::from(path)))
                    }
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

// Output paths are relative to the process working directory, not the input
// file. Resolve existing symlinks (including parent directories) before
// comparing destinations, without opening or creating an output.
pub(super) fn output_identity(path: &Path) -> Result<PathBuf, Error> {
    output_identity_inner(path, 0)
}

fn output_identity_inner(path: &Path, depth: usize) -> Result<PathBuf, Error> {
    if depth > 40 {
        return Err(Error::from(format!("too many symlinks in output path '{}'", path.display())));
    }
    if let Ok(resolved) = fs::canonicalize(path) {
        return Ok(resolved);
    }
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        let cwd = std::env::current_dir().map_err(|err| Error::from(err.to_string()))?;
        cwd.join(path)
    };
    let mut existing = absolute.as_path();
    let mut suffix = Vec::new();
    while let Err(err) = fs::canonicalize(existing) {
        if err.kind() != std::io::ErrorKind::NotFound {
            return Err(Error::from(format!(
                "cannot resolve output path '{}': {err}",
                path.display()
            )));
        }
        if fs::symlink_metadata(existing).is_ok_and(|metadata| metadata.file_type().is_symlink()) {
            let target = fs::read_link(existing).map_err(|err| {
                Error::from(format!("cannot read output symlink '{}': {err}", existing.display()))
            })?;
            let parent = existing.parent().ok_or_else(|| {
                Error::from(format!("cannot resolve output path '{}'", path.display()))
            })?;
            let mut target = parent.join(target);
            for part in suffix.iter().rev() {
                target.push(part);
            }
            return output_identity_inner(&target, depth + 1);
        }
        let name = existing.file_name().ok_or_else(|| {
            Error::from(format!("cannot resolve output path '{}'", path.display()))
        })?;
        suffix.push(name.to_os_string());
        existing = existing.parent().ok_or_else(|| {
            Error::from(format!("cannot resolve output path '{}'", path.display()))
        })?;
    }
    let mut resolved = fs::canonicalize(existing).map_err(|err| {
        Error::from(format!("cannot resolve output path '{}': {err}", path.display()))
    })?;
    for part in suffix.iter().rev() {
        resolved.push(part);
    }
    // Paths below a missing parent cannot be opened, but normalizing their
    // lexical components still catches equivalent declarations during validate.
    let mut normalized = PathBuf::new();
    for component in resolved.components() {
        match component {
            Component::ParentDir => {
                let _ = normalized.pop();
            }
            Component::CurDir => {}
            other => normalized.push(other.as_os_str()),
        }
    }
    Ok(normalized)
}

#[cfg(unix)]
pub(super) fn same_file(first: Option<&fs::Metadata>, second: Option<&fs::Metadata>) -> bool {
    use std::os::unix::fs::MetadataExt;
    matches!((first, second), (Some(a), Some(b)) if a.dev() == b.dev() && a.ino() == b.ino())
}

#[cfg(not(unix))]
pub(super) fn same_file(_: Option<&fs::Metadata>, _: Option<&fs::Metadata>) -> bool {
    false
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

fn analysis_plan(input: &Input, output: &Table) -> Result<AnalysisPlan, Error> {
    let selections = extract::str("selections", output, "analysis output")?;
    let path = get_input_path(&input.path, selections);
    let text = fs::read_to_string(&path).map_err(|err| Error::from((err, path.clone())))?;
    let plan = parse_analysis(&text)?;
    if let Some(timestep) = molecular_dynamics_timestep(input)? {
        let scale = timestep.abs().max(plan.timestep_fs.abs()).max(1.0e-12);
        if (timestep - plan.timestep_fs).abs() / scale > 1.0e-9 {
            return Err(Error::from(format!(
                "analysis timestep does not match the molecular dynamics timestep ({timestep} fs)"
            )));
        }
    }
    Ok(plan)
}

fn molecular_dynamics_timestep(input: &Input) -> Result<Option<f64>, Error> {
    let config = input.simulation_table()?;
    let Some(propagator) = config.get("propagator") else {
        return Ok(None);
    };
    let propagator = propagator
        .as_table()
        .ok_or(Error::from("'propagator' must be a table in simulation"))?;
    if extract::typ(propagator, "propagator")? != "MolecularDynamics" {
        return Ok(None);
    }
    let text = extract::str("timestep", propagator, "molecular dynamics propagator")?;
    let timestep = units::from_str(text).map_err(|err| Error::from(err.to_string()))?;
    Ok(Some(timestep))
}

fn validate_constraint_history(input: &Input, output: &Table) -> Result<(), Error> {
    if output_frequency(output)? != 1 {
        return Err(Error::from("constraints output requires frequency = 1"));
    }
    if molecular_dynamics_timestep(input)?.is_none() {
        return Err(Error::from("constraints output requires constrained molecular dynamics"));
    }
    let config = input.simulation_table()?;
    let integrator = config
        .get("propagator")
        .and_then(|v| v.as_table())
        .and_then(|p| p.get("integrator"))
        .and_then(|v| v.as_table());
    if !integrator.is_some_and(|i| {
        matches!(
            i.get("type").and_then(|v| v.as_str()),
            Some("VelocityVerlet" | "BerendsenBarostat" | "AnisoBerendsenBarostat" | "CRescale")
        ) && i.get("constraints").and_then(|v| v.as_str()) == Some("hydrogen-bonds")
    }) {
        return Err(Error::from(
            "constraints output requires an integrator with constraints = \"hydrogen-bonds\"",
        ));
    }
    Ok(())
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
            panic!("PDB output write failed: {err}");
        }
    }

    fn finish(&mut self, _: &System) {}
}
