// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::fs;
use std::path::{Path, PathBuf};

use gumol_core::Vector3D;
use gumol_sim::radiation::advanced::ionization::{
    read_dose_citation, DoseCitation, IonizationTomlSettings,
};
use toml::value::Value;

use crate::{Error, Input};

impl Input {
    pub(crate) fn read_ionization(&self) -> Result<Option<IonizationTomlSettings>, Error> {
        let Some(value) = self.config.get("ionization") else {
            return Ok(None);
        };
        let table = value.as_table().ok_or_else(|| Error::from("'ionization' must be a table"))?;
        let from_system = match table.get("structure_from_system") {
            Some(value) => value.as_bool().ok_or_else(|| {
                Error::from("'ionization.structure_from_system' must be a boolean")
            })?,
            None => return Err(Error::from("'ionization.structure_from_system' must be true")),
        };
        if !from_system {
            return Err(Error::from("'ionization.structure_from_system' must be true"));
        }
        if self.pdb_topology().is_none() {
            return Err(Error::from("[ionization] requires pdb_reader = \"native\""));
        }
        let particle = required_string(table, "particle")?;
        if !matches!(particle.as_str(), "proton" | "alpha" | "electron" | "gamma") {
            return Err(Error::from(
                "'ionization.particle' must be proton, alpha, electron, or gamma",
            ));
        }
        let energy_mev = required_f64(table, "energy_mev")?;
        let deterministic = optional_bool(table, "deterministic")?.unwrap_or(false);
        let seed = match table.get("seed") {
            Some(value) => {
                let number = value
                    .as_integer()
                    .ok_or_else(|| Error::from("'ionization.seed' must be an integer"))?;
                if number < 0 {
                    return Err(Error::from("'ionization.seed' must be a non-negative integer"));
                }
                Some(number as u64)
            }
            None => None,
        };
        if !deterministic && seed.is_none() {
            return Err(Error::from("'ionization.seed' is required unless deterministic is true"));
        }
        let w_ev = optional_f64(table, "w_ev")?.unwrap_or(30.0);
        let radius_angstrom = optional_f64(table, "radius_angstrom")?.unwrap_or(3.0);
        let events = match table.get("events") {
            Some(value) => {
                let number = value
                    .as_integer()
                    .ok_or_else(|| Error::from("'ionization.events' must be an integer"))?;
                if number < 1 {
                    return Err(Error::from("'ionization.events' must be at least 1"));
                }
                number as usize
            }
            None => 1,
        };
        let indirect = !optional_bool(table, "no_indirect")?.unwrap_or(false);
        let apply_charges = optional_bool(table, "apply_charges")?.unwrap_or(false);
        let root = self.path.as_path();
        let charged_pdb = optional_path(root, table, "charged_pdb")?;
        if apply_charges && charged_pdb.is_none() {
            return Err(Error::from(
                "'ionization.charged_pdb' is required when apply_charges is true",
            ));
        }
        if charged_pdb.is_some() && !apply_charges {
            return Err(Error::from("'ionization.charged_pdb' requires apply_charges = true"));
        }
        let dose = match optional_path(root, table, "dose")? {
            Some(path) => {
                let text = fs::read_to_string(&path).map_err(|err| {
                    Error::from(format!(
                        "cannot read ionization dose file {}: {err}",
                        path.display()
                    ))
                })?;
                let citation: DoseCitation =
                    read_dose_citation(&text).map_err(|err| Error::from(err.to_string()))?;
                Some(citation)
            }
            None => None,
        };
        Ok(Some(IonizationTomlSettings {
            particle,
            energy_mev,
            seed,
            deterministic,
            w_ev,
            radius_angstrom,
            direction: optional_vec(table, "direction")?,
            entry: optional_vec(table, "entry")?,
            events,
            indirect,
            apply_charges,
            report: optional_path(root, table, "report")?,
            view: optional_path(root, table, "view")?,
            track: optional_path(root, table, "track")?,
            charged_pdb,
            dose,
        }))
    }
}

fn required_string(table: &toml::value::Table, key: &str) -> Result<String, Error> {
    table
        .get(key)
        .and_then(Value::as_str)
        .map(str::to_string)
        .ok_or_else(|| Error::from(format!("'ionization.{key}' must be a string")))
}

fn required_f64(table: &toml::value::Table, key: &str) -> Result<f64, Error> {
    optional_f64(table, key)?
        .ok_or_else(|| Error::from(format!("'ionization.{key}' must be a number")))
}

fn optional_f64(table: &toml::value::Table, key: &str) -> Result<Option<f64>, Error> {
    match table.get(key) {
        Some(value) => number(value)
            .map(Some)
            .ok_or_else(|| Error::from(format!("'ionization.{key}' must be a number"))),
        None => Ok(None),
    }
}

fn optional_bool(table: &toml::value::Table, key: &str) -> Result<Option<bool>, Error> {
    match table.get(key) {
        Some(value) => value
            .as_bool()
            .map(Some)
            .ok_or_else(|| Error::from(format!("'ionization.{key}' must be a boolean"))),
        None => Ok(None),
    }
}

fn optional_path(
    root: &Path,
    table: &toml::value::Table,
    key: &str,
) -> Result<Option<PathBuf>, Error> {
    match table.get(key) {
        Some(value) => {
            let text = value
                .as_str()
                .ok_or_else(|| Error::from(format!("'ionization.{key}' must be a path")))?;
            Ok(Some(resolve(root, text)))
        }
        None => Ok(None),
    }
}

fn optional_vec(table: &toml::value::Table, key: &str) -> Result<Option<Vector3D>, Error> {
    let Some(value) = table.get(key) else {
        return Ok(None);
    };
    let values = value.as_array().ok_or_else(|| {
        Error::from(format!("'ionization.{key}' must be an array of three numbers"))
    })?;
    if values.len() != 3 {
        return Err(Error::from(format!("'ionization.{key}' must be an array of three numbers")));
    }
    let mut components = [0.0; 3];
    for (index, component) in values.iter().enumerate() {
        components[index] = number(component).ok_or_else(|| {
            Error::from(format!("'ionization.{key}' must be an array of three numbers"))
        })?;
    }
    Ok(Some(Vector3D::new(components[0], components[1], components[2])))
}

fn number(value: &Value) -> Option<f64> {
    value.as_float().or_else(|| value.as_integer().map(|number| number as f64))
}

fn resolve(root: &Path, path: &str) -> PathBuf {
    let path = PathBuf::from(path);
    if path.is_absolute() {
        path
    } else {
        root.parent().expect("input file has a parent directory").join(path)
    }
}
