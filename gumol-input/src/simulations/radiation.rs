// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use toml::value::Value;

use gumol_sim::radiation::RadiationTomlSettings;

use crate::extract;
use crate::{Error, Input};

impl Input {
    pub(crate) fn read_radiation(&self) -> Result<Option<RadiationTomlSettings>, Error> {
        let Some(Value::Table(t)) = self.config.get("radiation") else {
            return Ok(None);
        };

        let mut s = RadiationTomlSettings::default();

        if let Some(v) = t.get("enabled") {
            s.enabled = v.as_bool().ok_or_else(|| {
                Error::from("'radiation.enabled' must be a boolean in input file")
            })?;
        }

        if let Some(v) = t.get("environment") {
            let name = v.as_str().ok_or_else(|| {
                Error::from("'radiation.environment' must be a string in input file")
            })?;
            s.environment = Some(name.to_string());
        }

        if let Some(v) = t.get("sample_events") {
            let n = v.as_integer().ok_or_else(|| {
                Error::from("'radiation.sample_events' must be a non-negative integer")
            })?;
            if n < 0 {
                return Err(Error::from(
                    "'radiation.sample_events' must be a non-negative integer",
                ));
            }
            s.sample_events = n as usize;
        }

        if let Some(v) = t.get("seed") {
            let seed = v
                .as_integer()
                .ok_or_else(|| Error::from("'radiation.seed' must be a non-negative integer"))?;
            if seed < 0 {
                return Err(Error::from("'radiation.seed' must be a non-negative integer"));
            }
            s.seed = seed as u64;
        }

        if t.contains_key("cell_length") {
            s.cell_length_angstrom = Some(extract::number("cell_length", t, "radiation")?);
        }

        if s.enabled && s.environment.is_none() {
            return Err(Error::from(
                "radiation.enabled = true requires 'environment' (e.g. mars_surface)",
            ));
        }

        Ok(Some(s))
    }
}
