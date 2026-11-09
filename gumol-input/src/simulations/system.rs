// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use std::path::Path;

use toml::value::{Table, Value};

use gumol_core::units;
use gumol_core::{System, TrajectoryBuilder, UnitCell};
use gumol_sim::{BoltzmannVelocities, InitVelocities};

use log::warn;

use crate::extract;
use crate::simulations::get_input_path;
use crate::{Error, Input, InteractionsInput};

impl Input {
    /// Get the the simulated system.
    pub fn read_system(&self) -> Result<System, Error> {
        let config = self.system_table()?;

        if config.contains_key("amber_pme_order") && !config.contains_key("amber_prmtop") {
            return Err(Error::from("'amber_pme_order' requires an Amber topology"));
        }
        if config.contains_key("amber_lj_energy_shift") && !config.contains_key("amber_prmtop") {
            return Err(Error::from("'amber_lj_energy_shift' requires an Amber topology"));
        }

        if config.contains_key("amber_prmtop") {
            let mut system = self.read_amber_system()?;
            self.apply_metal_sites(&mut system)?;
            self.init_velocities(&mut system)?;
            return Ok(system);
        }

        let file = extract::str("file", config, "system")?;
        let file = get_input_path(&self.path, file);
        if let Some(reader) = config.get("pdb_reader") {
            return self.read_native_pdb(&file, reader);
        }
        let mut trajectory = TrajectoryBuilder::new().open(file)?;

        let with_cell = self.read_cell()?.map_or(false, |cell| {
            trajectory.set_cell(&cell);
            true
        });

        if config.get("topology").is_some() {
            let topology = extract::str("topology", config, "system")?;
            trajectory.set_topology_file(topology)?;
        }

        let guess_bonds = if let Some(guess_bonds) = config.get("guess_bonds") {
            guess_bonds
                .as_bool()
                .ok_or(Error::from("'guess_bonds' should be a boolean value in system"))?
        } else {
            false
        };

        let mut system = if guess_bonds {
            trajectory.read_guess_bonds()?
        } else {
            trajectory.read()?
        };

        self.read_potentials(&mut system)?;
        self.apply_metal_sites(&mut system)?;
        self.init_velocities(&mut system)?;

        if !with_cell && system.cell.is_infinite() {
            warn!(
                "No unit cell in the system, using an infinite unit cell.\n\
                 You can get rid of this warning by using `cell = []` in the \
                 input file if this is what you want."
            );
        }

        Ok(system)
    }

    fn system_table(&self) -> Result<&Table, Error> {
        let systems = extract::slice("systems", &self.config, "input file")?;

        if systems.is_empty() {
            return Err(Error::from("'systems' array should contain a system"));
        }

        if systems.len() > 1 {
            return Err(Error::from("only one system is supported in input file"));
        }

        let system = systems[0]
            .as_table()
            .ok_or(Error::from("'systems' should be an array of tables in input file"))?;

        return Ok(system);
    }

    fn read_cell(&self) -> Result<Option<UnitCell>, Error> {
        let config = self.system_table()?;
        if let Some(cell) = config.get("cell") {
            match *cell {
                Value::Array(ref cell) => {
                    if cell.is_empty() {
                        Ok(Some(UnitCell::infinite()))
                    } else if cell.len() == 3 {
                        let a = get_cell_number(&cell[0])?;
                        let b = get_cell_number(&cell[1])?;
                        let c = get_cell_number(&cell[2])?;

                        Ok(Some(UnitCell::ortho(a, b, c)))
                    } else if cell.len() == 6 {
                        let a = get_cell_number(&cell[0])?;
                        let b = get_cell_number(&cell[1])?;
                        let c = get_cell_number(&cell[2])?;
                        let alpha = get_cell_number(&cell[3])?;
                        let beta = get_cell_number(&cell[4])?;
                        let gamma = get_cell_number(&cell[5])?;

                        Ok(Some(UnitCell::triclinic(a, b, c, alpha, beta, gamma)))
                    } else {
                        Err(Error::from("'cell' array must have a size of 3 or 6"))
                    }
                }
                Value::Integer(lenght) => {
                    let lenght = lenght as f64;
                    Ok(Some(UnitCell::cubic(lenght)))
                }
                Value::Float(lenght) => Ok(Some(UnitCell::cubic(lenght))),
                _ => Err(Error::from("'cell' must be a number or an array in system")),
            }
        } else {
            Ok(None)
        }
    }

    fn apply_metal_sites(&self, system: &mut System) -> Result<(), Error> {
        let config = self.system_table()?;
        for site in crate::metal::read_metal_sites(config)? {
            for note in &site.notes {
                log::info!("metal site: {note}");
            }
            site.site.install(system).map_err(|err| Error::from(err.to_string()))?;
        }
        Ok(())
    }

    fn init_velocities(&self, system: &mut System) -> Result<(), Error> {
        let config = self.system_table()?;

        if let Some(velocities) = config.get("velocities") {
            let velocities = velocities
                .as_table()
                .ok_or(Error::from("'velocities' must be a table in system"))?;

            if velocities.get("init").is_some() {
                let temperature = extract::str("init", velocities, "velocities initializer")?;
                let temperature = units::from_str(temperature)?;
                let mut initializer = BoltzmannVelocities::new(temperature);
                // An omitted seed keeps the initializer's built-in sequence.
                if let Some(seed) = velocities.get("seed") {
                    let seed = seed.as_integer().ok_or_else(|| {
                        Error::from("'velocities.seed' must be a non-negative integer")
                    })?;
                    if seed < 0 {
                        return Err(Error::from(
                            "'velocities.seed' must be a non-negative integer",
                        ));
                    }
                    initializer.seed(seed as u64);
                }
                initializer.init(system);
            } else if velocities.contains_key("seed") {
                return Err(Error::from("'velocities.seed' requires 'velocities.init'"));
            } else {
                warn!("'velocities' key does nothing in this input file");
            }
        }

        Ok(())
    }

    fn read_amber_system(&self) -> Result<System, Error> {
        let config = self.system_table()?;
        let prmtop_path =
            get_input_path(&self.path, extract::str("amber_prmtop", config, "system")?);
        let inpcrd_path =
            get_input_path(&self.path, extract::str("amber_inpcrd", config, "system")?);
        let prmtop =
            std::fs::read_to_string(&prmtop_path).map_err(|err| Error::from((err, prmtop_path)))?;
        let inpcrd =
            std::fs::read_to_string(&inpcrd_path).map_err(|err| Error::from((err, inpcrd_path)))?;

        let cutoff = if let Some(cutoff) = config.get("amber_cutoff") {
            let cutoff = cutoff
                .as_str()
                .ok_or(Error::from("'amber_cutoff' must be a string in system"))?;
            Some(units::from_str(cutoff)?)
        } else {
            None
        };
        let coulomb = match config.get("amber_coulomb").and_then(Value::as_str).unwrap_or("ewald") {
            "ewald" => crate::AmberCoulomb::Ewald,
            #[cfg(feature = "pme")]
            "pme" => crate::AmberCoulomb::Pme,
            #[cfg(not(feature = "pme"))]
            "pme" => {
                return Err(Error::from(
                    "amber_coulomb = \"pme\" requires gumol-input built with the pme feature",
                ))
            }
            other => {
                return Err(Error::from(format!(
                    "unknown amber_coulomb '{other}' (use ewald or pme)"
                )))
            }
        };
        let ewald_accuracy = match config.get("amber_ewald_accuracy") {
            Some(Value::Float(value)) => *value,
            Some(Value::Integer(value)) => *value as f64,
            Some(_) => {
                return Err(Error::from("'amber_ewald_accuracy' must be a number in system"))
            }
            None => 1e-5,
        };
        if ewald_accuracy <= 0.0 {
            return Err(Error::from("'amber_ewald_accuracy' must be positive"));
        }

        let pme_spacing = read_amber_pme_spacing(config)?;
        let pme_order = read_amber_pme_order(config)?;
        if config.contains_key("amber_pme_order") {
            #[cfg(feature = "pme")]
            if coulomb != crate::AmberCoulomb::Pme {
                return Err(Error::from("'amber_pme_order' requires amber_coulomb = \"pme\""));
            }
            #[cfg(not(feature = "pme"))]
            return Err(Error::from("'amber_pme_order' requires the pme feature and PME solver"));
        }

        let dispersion_correction = read_amber_dispersion_correction(config)?;
        let lj_energy_shift = match config.get("amber_lj_energy_shift") {
            None => false,
            Some(value) => value
                .as_bool()
                .ok_or(Error::from("'amber_lj_energy_shift' must be a boolean"))?,
        };

        crate::amber::read_amber_with_nonbonded_options(
            &prmtop,
            &inpcrd,
            &crate::AmberOptions {
                cutoff,
                coulomb,
                ewald_accuracy,
                pme_spacing,
            },
            &crate::AmberNonbondedOptions {
                pme_order,
                dispersion_correction,
                lj_energy_shift,
            },
        )
    }

    fn read_native_pdb(&self, file: &Path, reader: &Value) -> Result<System, Error> {
        let reader = reader
            .as_str()
            .ok_or(Error::from("'pdb_reader' should be a string in system"))?;
        if reader != "native" {
            return Err(Error::from("pdb_reader must be \"native\""));
        }
        let extension = file.extension().and_then(|ext| ext.to_str()).unwrap_or("");
        if !extension.eq_ignore_ascii_case("pdb") {
            return Err(Error::from("pdb_reader = \"native\" requires a .pdb file"));
        }
        let structure = gumol_sim::pdb::read_pdb_path(file, gumol_sim::pdb::ReadOptions::default())
            .map_err(|err| Error::from(err.to_string()))?;
        *self.pdb_topology.borrow_mut() = Some(structure.topology.clone());
        let mut system = structure.system;
        if let Some(cell) = self.read_cell()? {
            system.cell = cell;
        } else if system.cell.is_infinite() {
            warn!(
                "No unit cell in the system, using an infinite unit cell.\n\
                 You can get rid of this warning by using `cell = []` in the \
                 input file if this is what you want."
            );
        }
        self.read_potentials(&mut system)?;
        self.apply_metal_sites(&mut system)?;
        self.init_velocities(&mut system)?;
        Ok(system)
    }

    fn read_potentials(&self, system: &mut System) -> Result<(), Error> {
        let config = self.system_table()?;
        if let Some(potentials) = config.get("potentials") {
            if let Some(potentials) = potentials.as_str() {
                let path = get_input_path(&self.path, potentials);
                let input = InteractionsInput::new(path)?;
                input.read(system)?;
            } else if let Some(potentials) = potentials.as_table() {
                let input = InteractionsInput::from_toml(potentials.clone());
                input.read(system)?;
            } else {
                return Err(Error::from("'potentials' must be a string or a table in system"));
            }
        } else {
            warn!("No potentials found in input file");
        }
        Ok(())
    }
}

fn read_amber_pme_spacing(config: &Table) -> Result<f64, Error> {
    let spacing = match config.get("amber_pme_spacing") {
        Some(value) => units::from_str(value.as_str().ok_or(Error::from(
            "'amber_pme_spacing' must be a string with distance units in system",
        ))?)?,
        None => 1.0,
    };
    if !spacing.is_finite() || spacing <= 0.0 {
        return Err(Error::from("'amber_pme_spacing' must be finite and positive"));
    }
    Ok(spacing)
}

fn read_amber_pme_order(config: &Table) -> Result<usize, Error> {
    let order = match config.get("amber_pme_order") {
        Some(Value::Integer(order)) if (2..=8).contains(order) && order % 2 == 0 => *order as usize,
        Some(_) => {
            return Err(Error::from("'amber_pme_order' must be an even integer from 2 to 8"))
        }
        None => 4,
    };
    Ok(order)
}

fn read_amber_dispersion_correction(config: &Table) -> Result<bool, Error> {
    match config.get("amber_dispersion_correction") {
        Some(Value::Boolean(value)) => Ok(*value),
        Some(_) => Err(Error::from("'amber_dispersion_correction' must be a boolean in system")),
        None => Ok(false),
    }
}

#[cfg(test)]
mod amber_pme_spacing_tests {
    use super::{read_amber_dispersion_correction, read_amber_pme_order, read_amber_pme_spacing};
    use toml::value::Table;

    #[test]
    fn reads_defaults_and_distance_units_and_rejects_invalid_values() {
        for (text, expected) in [
            ("", 1.0),
            ("amber_pme_spacing = '0.5 A'", 0.5),
            ("amber_pme_spacing = '0.05 nm'", 0.5),
        ] {
            let table: Table = toml::from_str(text).unwrap();
            assert!((read_amber_pme_spacing(&table).unwrap() - expected).abs() < 1e-12);
        }
        for text in [
            "amber_pme_spacing = '-0.5 A'",
            "amber_pme_spacing = '0 A'",
            "amber_pme_spacing = 0.5",
        ] {
            let table: Table = toml::from_str(text).unwrap();
            assert!(read_amber_pme_spacing(&table).is_err());
        }
    }

    #[test]
    fn pme_order_is_explicit_bounded_and_defaults_to_four() {
        for (text, expected) in [
            ("", 4),
            ("amber_pme_order = 2", 2),
            ("amber_pme_order = 4", 4),
            ("amber_pme_order = 6", 6),
            ("amber_pme_order = 8", 8),
        ] {
            let table: Table = toml::from_str(text).unwrap();
            assert_eq!(read_amber_pme_order(&table).unwrap(), expected);
        }
        for text in [
            "amber_pme_order = 0",
            "amber_pme_order = 3",
            "amber_pme_order = 10",
            "amber_pme_order = 6.0",
            "amber_pme_order = '6'",
        ] {
            let table: Table = toml::from_str(text).unwrap();
            assert!(read_amber_pme_order(&table).is_err());
        }
    }

    #[test]
    fn pme_order_is_not_silently_ignored_for_non_amber_systems() {
        let config = "\
[input]
version = 1
[[systems]]
file = 'unused.xyz'
amber_pme_order = 6
";
        let input = crate::Input::from_str("input.toml".into(), config).unwrap();
        let error = input.read_system().err().expect("order requires Amber");
        assert!(error.to_string().contains("requires an Amber topology"));
    }

    #[test]
    fn dispersion_is_opt_in_and_requires_a_boolean() {
        for (text, expected) in [
            ("", false),
            ("amber_dispersion_correction = false", false),
            ("amber_dispersion_correction = true", true),
        ] {
            let table: Table = toml::from_str(text).unwrap();
            assert_eq!(read_amber_dispersion_correction(&table).unwrap(), expected);
        }
        let table: Table = toml::from_str("amber_dispersion_correction = 'true'").unwrap();
        assert!(read_amber_dispersion_correction(&table).is_err());
    }
}

#[allow(clippy::option_if_let_else)]
fn get_cell_number(value: &Value) -> Result<f64, Error> {
    if let Some(value) = value.as_integer() {
        Ok(value as f64)
    } else if let Some(value) = value.as_float() {
        Ok(value)
    } else {
        Err(Error::from("values must be numbers in 'cell' array"))
    }
}
