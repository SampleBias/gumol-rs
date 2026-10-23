// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use toml::value::{Table, Value};

use gumol_core::{units, Vector3D};
use gumol_sim::radiation::{CascadeConfig, PKAInjection};

use crate::{Error, Input};

/// Parsed `[cascade]` section (see `gumol-sim/src/radiation/TOML_FIELDS.md`).
pub struct CascadeTomlSettings {
    /// Library cascade configuration.
    pub config: CascadeConfig,
    /// Optional projectile / ion species label (informational).
    pub particle: Option<String>,
}

impl Input {
    pub(crate) fn read_cascade(&self) -> Result<CascadeConfig, Error> {
        Ok(self.read_cascade_settings()?.config)
    }

    pub(crate) fn read_cascade_settings(&self) -> Result<CascadeTomlSettings, Error> {
        let Some(Value::Table(t)) = self.config.get("cascade") else {
            return Err(Error::from(
                "propagator type 'Cascade' requires a [cascade] table in the input file",
            ));
        };

        let atom_index = read_usize_alias(t, &["pka_atom_index", "atom_index"], 0, "cascade")?;

        let energy_ev = read_pka_energy(t)?;

        let direction = read_pka_direction(t)?;

        let pka = PKAInjection::new(atom_index, energy_ev, direction);
        let mut config = CascadeConfig::new(pka);

        if let Some(v) = optional_usize_alias(t, &["max_cascade_steps", "max_steps"])? {
            config.max_cascade_steps = v;
        }
        if let Some(v) = optional_usize(t, "equilibration_steps")? {
            config.equilibration_steps = v;
        }
        if let Some(v) = optional_usize(t, "relaxation_steps")? {
            config.relaxation_steps = v;
        }
        if let Some(v) = optional_usize(t, "output_frequency")? {
            config.output_frequency = v;
        }
        if let Some(v) = optional_f64(t, "dt_max_ballistic")? {
            config.dt_max_ballistic = v;
        }
        if let Some(v) = optional_f64(t, "dt_min")? {
            config.dt_min = v;
        }
        if let Some(v) = optional_f64(t, "dt_max_relaxation")? {
            config.dt_max_relaxation = v;
        }
        if let Some(v) = optional_f64(t, "max_displacement")? {
            config.max_displacement = v;
        }
        if let Some(v) = optional_f64(t, "electronic_stopping_beta")? {
            config.electronic_stopping_beta = v;
        }
        if let Some(v) = optional_f64(t, "electronic_stopping_threshold")? {
            config.electronic_stopping_threshold = v;
        }
        if let Some(v) =
            optional_value_alias(t, &["ballistic_ke_threshold_ev", "ballistic_ke_threshold"])?
        {
            config.ballistic_ke_threshold_ev = read_energy_ev_value(v)?;
        }
        if let Some(v) = optional_f64(t, "thermal_spike_temperature_k")? {
            config.thermal_spike_temperature_k = v;
        }

        let particle = t.get("particle").and_then(Value::as_str).map(str::to_string);

        let damage_threshold = t.get("damage_threshold").map(parse_length_angstrom).transpose()?;

        if let Some(threshold) = damage_threshold {
            if threshold <= 0.0 {
                return Err(Error::from(
                    "'cascade.damage_threshold' must be a positive length in Angstroms",
                ));
            }
            config.damage_threshold = threshold;
        }

        if config.dt_min <= 0.0
            || config.dt_min > config.dt_max_ballistic
            || config.dt_min > config.dt_max_relaxation
            || config.max_displacement <= 0.0
            || config.electronic_stopping_beta <= 0.0
            || config.electronic_stopping_threshold < 0.0
            || config.ballistic_ke_threshold_ev < 0.0
            || config.thermal_spike_temperature_k < 0.0
        {
            return Err(Error::from(
                "invalid cascade timestep, displacement, stopping coefficient or phase threshold",
            ));
        }
        Ok(CascadeTomlSettings { config, particle })
    }
}

fn read_pka_energy(t: &Table) -> Result<f64, Error> {
    let value = t.get("pka_energy").ok_or(Error::from(
        "missing 'pka_energy' key in cascade (PKA kinetic energy in eV or with units, e.g. '10 keV')",
    ))?;

    let energy_ev = match value {
        Value::Float(v) => *v,
        Value::Integer(v) => {
            if *v <= 0 {
                return Err(Error::from("'cascade.pka_energy' must be positive"));
            }
            *v as f64
        }
        Value::String(s) => {
            let internal = units::from_str(s)?;
            let ev = units::to(internal, "eV")?;
            if ev <= 0.0 {
                return Err(Error::from("'cascade.pka_energy' must be positive"));
            }
            ev
        }
        _ => {
            return Err(Error::from(
                "'cascade.pka_energy' must be a number or unit string (e.g. '10 keV')",
            ));
        }
    };

    if energy_ev <= 0.0 {
        return Err(Error::from("'cascade.pka_energy' must be positive"));
    }

    Ok(energy_ev)
}

fn read_energy_ev_value(value: Value) -> Result<f64, Error> {
    match value {
        Value::Float(v) => Ok(v),
        Value::Integer(v) => Ok(v as f64),
        Value::String(s) => Ok(units::to(units::from_str(&s)?, "eV")?),
        _ => Err(Error::from(
            "ballistic KE threshold must be a number or unit string (e.g. '0.1 eV')",
        )),
    }
}

fn read_pka_direction(t: &Table) -> Result<Vector3D, Error> {
    if let Some(hkl) = t.get("pka_hkl") {
        let components = read_direction_components(hkl, "cascade.pka_hkl")?;
        if components.iter().all(|&c| c == 0.0) {
            return Err(Error::from("'cascade.pka_hkl' direction must be non-zero"));
        }
        return Ok(Vector3D::new(components[0], components[1], components[2]));
    }

    let key = if t.contains_key("pka_direction") {
        "pka_direction"
    } else if t.contains_key("direction") {
        "direction"
    } else {
        return Err(Error::from(
            "missing PKA direction in cascade (use 'pka_direction', 'direction', or 'pka_hkl')",
        ));
    };

    let components = read_direction_components(t.get(key).unwrap(), key)?;
    if components.iter().all(|&c| c == 0.0) {
        return Err(Error::from(format!("'cascade.{key}' direction must be non-zero")));
    }

    Ok(Vector3D::new(components[0], components[1], components[2]))
}

fn read_direction_components(value: &Value, context: &str) -> Result<[f64; 3], Error> {
    let array = value
        .as_array()
        .ok_or_else(|| Error::from(format!("'{context}' must be an array of three numbers")))?;

    if array.len() != 3 {
        return Err(Error::from(format!("'{context}' must have exactly three elements")));
    }

    let mut components = [0.0; 3];
    for (i, item) in array.iter().enumerate() {
        components[i] = match item {
            Value::Float(v) => *v,
            Value::Integer(v) => *v as f64,
            _ => {
                return Err(Error::from(format!("'{context}' elements must be numbers")));
            }
        };
    }

    Ok(components)
}

fn parse_length_angstrom(value: &Value) -> Result<f64, Error> {
    match value {
        Value::Float(v) => Ok(*v),
        Value::Integer(v) => Ok(*v as f64),
        Value::String(s) => Ok(units::from_str(s)?),
        _ => Err(Error::from(
            "'cascade.damage_threshold' must be a number or length string (e.g. '0.5 A')",
        )),
    }
}

fn read_usize_alias(
    t: &Table,
    keys: &[&str],
    default: usize,
    context: &str,
) -> Result<usize, Error> {
    for key in keys {
        if let Some(v) = t.get(*key) {
            return parse_usize(v, &format!("{context}.{key}"));
        }
    }
    Ok(default)
}

fn optional_usize_alias(t: &Table, keys: &[&str]) -> Result<Option<usize>, Error> {
    for key in keys {
        if let Some(v) = t.get(*key) {
            return Ok(Some(parse_usize(v, &format!("cascade.{key}"))?));
        }
    }
    Ok(None)
}

fn optional_usize(t: &Table, key: &str) -> Result<Option<usize>, Error> {
    match t.get(key) {
        Some(v) => Ok(Some(parse_usize(v, &format!("cascade.{key}"))?)),
        None => Ok(None),
    }
}

fn optional_f64(t: &Table, key: &str) -> Result<Option<f64>, Error> {
    match t.get(key) {
        Some(v) => Ok(Some(parse_f64(v, &format!("cascade.{key}"))?)),
        None => Ok(None),
    }
}

fn optional_value_alias(t: &Table, keys: &[&str]) -> Result<Option<Value>, Error> {
    for key in keys {
        if let Some(v) = t.get(*key) {
            return Ok(Some(v.clone()));
        }
    }
    Ok(None)
}

fn parse_usize(value: &Value, context: &str) -> Result<usize, Error> {
    match value {
        Value::Integer(v) => {
            if *v < 0 {
                return Err(Error::from(format!("'{context}' must be a non-negative integer")));
            }
            Ok(*v as usize)
        }
        _ => Err(Error::from(format!("'{context}' must be a non-negative integer"))),
    }
}

fn parse_f64(value: &Value, context: &str) -> Result<f64, Error> {
    match value {
        Value::Float(v) => Ok(*v),
        Value::Integer(v) => Ok(*v as f64),
        _ => Err(Error::from(format!("'{context}' must be a number"))),
    }
}
