// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use toml::value::{Table, Value};

use gumol_core::System;
use gumol_sim::radiation::advanced::cmap::{self, assign, install, CmapRule, CmapSelection};

use super::get_input_path;
use crate::Error;
use crate::Input;

impl Input {
    /// Attach `[[cmap]]` corrections when the system was read with the native PDB reader.
    pub(crate) fn apply_cmap(&self, system: &mut System) -> Result<(), Error> {
        let Some(entries) = self.config.get("cmap") else {
            return Ok(());
        };
        let entries = entries
            .as_array()
            .ok_or(Error::from("'cmap' must be an array of tables".to_string()))?;
        if entries.is_empty() {
            return Ok(());
        }
        let topology = self.pdb_topology().ok_or(Error::from(
            "[[cmap]] requires pdb_reader = \"native\" so φ and ψ can be named".to_string(),
        ))?;
        let mut grids = Vec::with_capacity(entries.len());
        let mut rules = Vec::with_capacity(entries.len());
        for entry in entries {
            let table = entry
                .as_table()
                .ok_or(Error::from("'cmap' entries must be tables".to_string()))?;
            let grid = table
                .get("grid")
                .and_then(Value::as_str)
                .ok_or(Error::from("'grid' must be a string in cmap".to_string()))?;
            let path = get_input_path(&self.path, grid);
            let loaded = cmap::load_grid(&path).map_err(|err| Error::from(err.to_string()))?;
            rules.push(CmapRule {
                grid: grids.len(),
                chain: optional_string(table, "chain")?,
                residue_name: optional_string(table, "residue_name")?,
            });
            grids.push(loaded);
        }
        let assignment = assign(system, &topology, &rules, &CmapSelection::default())
            .map_err(|err| Error::from(err.to_string()))?;
        install(system, grids, &assignment);
        Ok(())
    }
}

fn optional_string(table: &Table, key: &str) -> Result<Option<String>, Error> {
    match table.get(key) {
        None => Ok(None),
        Some(Value::String(value)) => Ok(Some(value.clone())),
        Some(_) => Err(Error::from(format!("'{key}' must be a string in cmap"))),
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::*;

    #[test]
    fn cmap_without_a_native_reader_is_rejected() {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../tests/data/md-helium/nve-verlet.toml");
        let text = r#"
[input]
version = 1
[[systems]]
file = "helium.xyz"
cell = 10
[[cmap]]
grid = "missing.dat"
[[simulations]]
nsteps = 1
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
integrator = {type = "Verlet"}
"#;
        let input = Input::from_str(path, text).expect("toml");
        let Err(error) = input.read() else {
            panic!("cmap without a native topology was accepted");
        };
        assert!(error.to_string().contains("pdb_reader"), "{error}");
    }
}
