// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use toml::value::{Table, Value};

use gumol_core::{units, System};

use crate::{Error, Input};

/// Force capping settings from TOML (`[force_capping]` or nested tables).
#[derive(Debug, Clone, Copy)]
pub struct ForceCappingSettings {
    /// Whether force capping is enabled.
    pub enabled: bool,
    /// Maximum force magnitude in internal units.
    pub max_force: f64,
}

impl Input {
    pub(crate) fn read_force_capping(&self) -> Result<Option<ForceCappingSettings>, Error> {
        let mut settings = None;

        if let Some(Value::Table(t)) = self.config.get("force_capping") {
            settings = Some(parse_force_capping_table(t, "force_capping")?);
        }

        if let Some(Value::Table(cascade)) = self.config.get("cascade") {
            if let Some(nested) = cascade.get("force_capping") {
                let nested = nested.as_table().ok_or(Error::from(
                    "'cascade.force_capping' must be a table in the input file",
                ))?;
                let cascade_settings = parse_force_capping_table(nested, "cascade.force_capping")?;
                settings = Some(cascade_settings);
            }
        }

        Ok(settings)
    }

    pub(crate) fn apply_force_capping(&self, system: &mut System) -> Result<(), Error> {
        if let Some(settings) = self.read_force_capping()? {
            if settings.enabled {
                system.set_force_capping(Some(settings.max_force));
            } else {
                system.disable_force_capping();
            }
        }
        Ok(())
    }
}

fn parse_force_capping_table(t: &Table, context: &str) -> Result<ForceCappingSettings, Error> {
    let enabled = match t.get("enabled") {
        Some(v) => v
            .as_bool()
            .ok_or_else(|| Error::from(format!("'{context}.enabled' must be a boolean")))?,
        None => true,
    };

    let max_force = match t.get("max_force") {
        Some(value) => parse_force(value, context)?,
        None if enabled => {
            return Err(Error::from(format!(
                "'{context}.max_force' is required when force capping is enabled"
            )));
        }
        None => 0.0,
    };

    if enabled && max_force <= 0.0 {
        return Err(Error::from(format!(
            "'{context}.max_force' must be positive when force capping is enabled"
        )));
    }

    Ok(ForceCappingSettings { enabled, max_force })
}

fn parse_force(value: &Value, context: &str) -> Result<f64, Error> {
    match value {
        Value::Float(v) => Ok(*v),
        Value::Integer(v) => Ok(*v as f64),
        Value::String(s) => Ok(units::from_str(s)?),
        _ => Err(Error::from(format!(
            "'{context}.max_force' must be a number or unit string (e.g. '500 kJ/mol/nm')"
        ))),
    }
}
