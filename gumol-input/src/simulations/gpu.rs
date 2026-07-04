// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use toml::value::Value;

use crate::{Error, Input};

impl Input {
    /// Read optional `[gpu] profile = "..."` for CLI GPU setup.
    pub(crate) fn read_gpu_profile(&self) -> Result<Option<String>, Error> {
        let Some(Value::Table(t)) = self.config.get("gpu") else {
            return Ok(None);
        };

        let Some(profile) = t.get("profile") else {
            return Ok(None);
        };

        let name = profile
            .as_str()
            .ok_or(Error::from("'gpu.profile' must be a string in the input file"))?
            .trim()
            .to_string();

        if name.is_empty() {
            return Err(Error::from("'gpu.profile' must not be empty"));
        }

        Ok(Some(name))
    }
}
