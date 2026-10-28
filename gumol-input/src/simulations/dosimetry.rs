// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::path::{Path, PathBuf};

use toml::value::Value;

use gumol_sim::radiation::advanced::dosimetry::DosimetryTomlSettings;

use crate::{Error, Input};

impl Input {
    pub(crate) fn read_dosimetry(&self) -> Result<Option<DosimetryTomlSettings>, Error> {
        let Some(Value::Table(table)) = self.config.get("dosimetry") else {
            return Ok(None);
        };
        let root = self.path.as_path();
        let spectrum = match table.get("spectrum") {
            Some(value) => {
                let text = value.as_str().ok_or_else(|| {
                    Error::from("'dosimetry.spectrum' must be a path in the input file")
                })?;
                Some(resolve(root, text))
            }
            None => None,
        };
        let material = match table.get("material") {
            Some(value) => value
                .as_str()
                .ok_or_else(|| Error::from("'dosimetry.material' must be a string"))?
                .to_string(),
            None => "water".to_string(),
        };
        let user_table = match table.get("table") {
            Some(value) => {
                let text = value
                    .as_str()
                    .ok_or_else(|| Error::from("'dosimetry.table' must be a path"))?;
                Some(resolve(root, text))
            }
            None => None,
        };
        let quadrature = match table.get("quadrature") {
            Some(value) => {
                let number = value.as_integer().ok_or_else(|| {
                    Error::from("'dosimetry.quadrature' must be an integer of at least 20")
                })?;
                if number < 20 {
                    return Err(Error::from(
                        "'dosimetry.quadrature' must be an integer of at least 20",
                    ));
                }
                number as usize
            }
            None => 200,
        };
        let equivalent = match table.get("equivalent") {
            Some(value) => value
                .as_bool()
                .ok_or_else(|| Error::from("'dosimetry.equivalent' must be a boolean"))?,
            None => false,
        };
        let estimator = match table.get("estimator") {
            Some(value) => value
                .as_str()
                .ok_or_else(|| Error::from("'dosimetry.estimator' must be a string"))?,
            None => "reference",
        };
        let exploratory = match estimator {
            "reference" => false,
            "exploratory" => true,
            _ => {
                return Err(Error::from(
                    "'dosimetry.estimator' must be 'reference' or 'exploratory'",
                ))
            }
        };
        let preset = match table.get("preset") {
            Some(value) => Some(
                value
                    .as_str()
                    .ok_or_else(|| Error::from("'dosimetry.preset' must be a string"))?
                    .to_string(),
            ),
            None => None,
        };
        if exploratory && preset.is_none() {
            return Err(Error::from("'dosimetry.estimator = \"exploratory\"' requires 'preset'"));
        }
        if !exploratory && spectrum.is_none() {
            return Err(Error::from(
                "'dosimetry' requires 'spectrum' unless estimator is exploratory",
            ));
        }
        Ok(Some(DosimetryTomlSettings {
            spectrum,
            material,
            table: user_table,
            quadrature,
            equivalent,
            preset,
            exploratory,
        }))
    }
}

fn resolve(root: &Path, path: &str) -> PathBuf {
    let path = PathBuf::from(path);
    if path.is_absolute() {
        path
    } else {
        root.parent().expect("input file has a parent directory").join(path)
    }
}
