// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Check configured file aliases before logging or simulation outputs open files.

use std::fs;
use std::path::{Path, PathBuf};

use toml::value::{Table, Value};

use super::get_input_path;
use super::outputs::{output_identity, same_file};
use crate::{Error, Input};

struct FilePath {
    label: &'static str,
    path: PathBuf,
    identity: PathBuf,
    metadata: Option<fs::Metadata>,
}

impl FilePath {
    fn new(label: &'static str, path: PathBuf) -> Result<Self, Error> {
        let identity = output_identity(&path)?;
        let metadata = fs::metadata(&path).ok();
        Ok(Self {
            label,
            path,
            identity,
            metadata,
        })
    }

    fn aliases(&self, other: &Self) -> bool {
        self.identity == other.identity
            || same_file(self.metadata.as_ref(), other.metadata.as_ref())
    }
}

fn table_list(value: Option<&Value>) -> impl Iterator<Item = &Table> {
    value
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(Value::as_table)
}

fn add(
    table: &Table,
    key: &str,
    label: &'static str,
    root: Option<&Path>,
    files: &mut Vec<(&'static str, PathBuf)>,
) {
    if let Some(text) = table.get(key).and_then(Value::as_str) {
        let path = match root {
            Some(root) => get_input_path(root, text),
            None => PathBuf::from(text),
        };
        files.push((label, path));
    }
}

impl Input {
    /// Reject collisions among configured destinations and known inputs. This
    /// preflight is read-only and runs before a logger can truncate a file.
    pub(crate) fn validate_file_collisions(&self) -> Result<(), Error> {
        let mut inputs = vec![("simulation input", self.path.clone())];
        let mut destinations = Vec::new();
        let root = Some(self.path.as_path());

        for system in table_list(self.config.get("systems")) {
            for key in ["file", "amber_prmtop", "amber_inpcrd", "potentials"] {
                add(system, key, "system input", root, &mut inputs);
            }
            // The trajectory reader resolves `topology` against the process cwd.
            add(system, "topology", "system topology", None, &mut inputs);
        }
        for cmap in table_list(self.config.get("cmap")) {
            add(cmap, "grid", "CMAP grid", root, &mut inputs);
        }
        if let Some(table) = self.config.get("dosimetry").and_then(Value::as_table) {
            for key in ["spectrum", "table"] {
                add(table, key, "dosimetry input", root, &mut inputs);
            }
        }
        if let Some(table) = self.config.get("ionization").and_then(Value::as_table) {
            add(table, "dose", "ionization dose input", root, &mut inputs);
            for key in ["report", "view", "track", "charged_pdb"] {
                add(table, key, "ionization output", root, &mut destinations);
            }
        }
        if let Some(log) = self.config.get("log").and_then(Value::as_table) {
            let mut logs = vec![log];
            logs.extend(table_list(log.get("targets")));
            for table in logs {
                if let Some(target) = table.get("target").and_then(Value::as_str) {
                    if !matches!(target, "<stdout>" | "<stderr>") && !target.is_empty() {
                        destinations.push(("log output", PathBuf::from(target)));
                    }
                }
            }
        }
        for simulation in table_list(self.config.get("simulations")) {
            for output in table_list(simulation.get("outputs")) {
                add(output, "file", "simulation output", None, &mut destinations);
                if output
                    .get("type")
                    .and_then(Value::as_str)
                    .is_some_and(|t| t.eq_ignore_ascii_case("analysis"))
                {
                    add(output, "selections", "analysis selections", root, &mut inputs);
                }
            }
            if let Some(propagator) = simulation.get("propagator").and_then(Value::as_table) {
                for item in table_list(propagator.get("moves")) {
                    add(item, "molecule", "Monte Carlo molecule", root, &mut inputs);
                }
            }
        }
        if destinations.is_empty() {
            return Ok(());
        }
        let inputs = inputs
            .into_iter()
            .map(|(label, path)| FilePath::new(label, path))
            .collect::<Result<Vec<_>, _>>()?;
        let mut outputs: Vec<FilePath> = Vec::new();
        for (label, path) in destinations {
            let output = FilePath::new(label, path)?;
            if let Some(input) = inputs.iter().find(|input| output.aliases(input)) {
                return Err(Error::from(format!(
                    "{} '{}' refers to {} '{}'",
                    output.label,
                    output.path.display(),
                    input.label,
                    input.path.display()
                )));
            }
            if let Some(previous) = outputs.iter().find(|previous| output.aliases(previous)) {
                return Err(Error::from(format!(
                    "multiple outputs refer to the same destination: {} '{}' and {} '{}'",
                    previous.label,
                    previous.path.display(),
                    output.label,
                    output.path.display()
                )));
            }
            outputs.push(output);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn protects_additional_reference_inputs() {
        let dir = tempfile::tempdir().unwrap();
        for name in [
            "top.prmtop",
            "coordinates.rst7",
            "topology.pdb",
            "potentials.toml",
            "grid.dat",
            "spectrum.csv",
            "table.csv",
            "molecule.xyz",
        ] {
            let destination = dir.path().join(name);
            let text = format!(
                r#"[input]
version = 1
[[systems]]
amber_prmtop = "top.prmtop"
amber_inpcrd = "coordinates.rst7"
topology = "{}"
potentials = "potentials.toml"
[[cmap]]
grid = "grid.dat"
[dosimetry]
spectrum = "spectrum.csv"
table = "table.csv"
[[simulations]]
outputs = [{{type = "Energy", file = "{}"}}]
[simulations.propagator]
moves = [{{molecule = "molecule.xyz"}}]
"#,
                dir.path().join("topology.pdb").display(),
                destination.display()
            );
            let input = Input::from_str(dir.path().join("input.toml"), &text).unwrap();
            let error = input.validate_file_collisions().expect_err(name);
            assert!(error.to_string().contains("refers to"), "{name}: {error}");
            assert!(!destination.exists());
        }
    }

    #[test]
    fn rejects_colliding_ionization_destinations() {
        let dir = tempfile::tempdir().unwrap();
        let text = r#"[input]
version = 1
[ionization]
report = "same.json"
track = "same.json"
"#;
        let input = Input::from_str(dir.path().join("input.toml"), text).unwrap();
        let error = input.validate_file_collisions().expect_err("duplicate destinations");
        assert!(error.to_string().contains("same destination"), "{error}");
        assert!(!dir.path().join("same.json").exists());
    }
}
