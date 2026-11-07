// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Selection-file parser. The rows are data for any protein.

use toml::value::{Table, Value};

use gumol_core::units;
use gumol_sim::analysis::{AnalysisPlan, Observable, ObservableKind, SelectionQuery};

use crate::Error;

/// Default block length, 1 ns, in fs. The manuscript does not specify a size.
const DEFAULT_BLOCK_FS: f64 = 1.0e6;

/// Parse an analysis file while rejecting unrecognized fields.
///
/// This is useful for recorded workflows where silently ignored selection
/// criteria or observable options would make the report misleading.
pub fn parse_analysis_strict(text: &str) -> Result<AnalysisPlan, Error> {
    let table: Table =
        toml::from_str(text).map_err(|err| Error::from(format!("analysis file: {err}")))?;
    reject_unknown(&table, &["timestep", "block", "selection", "observable"], "analysis")?;
    for (key, allowed) in [
        (
            "selection",
            &[
                "name",
                "all",
                "index",
                "atom",
                "particle",
                "residue",
                "residue_number",
                "element",
            ][..],
        ),
        (
            "observable",
            &[
                "name",
                "kind",
                "selection",
                "first",
                "second",
                "donor",
                "hydrogen",
                "acceptor",
            ][..],
        ),
    ] {
        if let Some(rows) = table.get(key) {
            for row in rows
                .as_array()
                .ok_or_else(|| Error::from(format!("analysis {key} must be an array")))?
            {
                let row = row
                    .as_table()
                    .ok_or_else(|| Error::from(format!("analysis {key} entry must be a table")))?;
                reject_unknown(row, allowed, key)?;
                if key == "observable" {
                    let kind = required_str(row, "kind")?;
                    let options: &[&str] = match kind {
                        "rmsd" | "rmsf" | "rg" | "sasa" | "hbonds" => {
                            &["name", "kind", "selection"]
                        }
                        "distance" => &["name", "kind", "first", "second"],
                        "hbond_occupancy" => &["name", "kind", "donor", "hydrogen", "acceptor"],
                        _ => continue,
                    };
                    reject_unknown(row, options, kind)?;
                }
            }
        }
    }
    parse_analysis(text)
}

fn reject_unknown(table: &Table, allowed: &[&str], context: &str) -> Result<(), Error> {
    if let Some(key) = table.keys().find(|key| !allowed.contains(&key.as_str())) {
        return Err(Error::from(format!("unrecognized {context} field '{key}'")));
    }
    Ok(())
}

/// Parse a selection file. `timestep` must be the propagator timestep.
/// `block` defaults to 1 ns.
pub fn parse_analysis(text: &str) -> Result<AnalysisPlan, Error> {
    let table: Table =
        toml::from_str(text).map_err(|err| Error::from(format!("analysis file: {err}")))?;
    let timestep = units::from_str(required_str(&table, "timestep")?)
        .map_err(|err| Error::from(format!("analysis timestep: {err}")))?;
    if !timestep.is_finite() || timestep <= 0.0 {
        return Err(Error::from("analysis timestep must be positive"));
    }
    let block = match table.get("block") {
        Some(value) => {
            let text = value
                .as_str()
                .ok_or(Error::from("analysis block must be a string such as \"1 ns\""))?;
            units::from_str(text).map_err(|err| Error::from(format!("analysis block: {err}")))?
        }
        None => DEFAULT_BLOCK_FS,
    };
    if !block.is_finite() || block <= 0.0 {
        return Err(Error::from("analysis block length must be positive"));
    }
    let selections = match table.get("selection") {
        Some(value) => selection_rows(value)?,
        None => Vec::new(),
    };
    let observables = observable_rows(
        table
            .get("observable")
            .ok_or(Error::from("analysis file needs at least one [[observable]]"))?,
    )?;
    Ok(AnalysisPlan {
        timestep_fs: timestep,
        block_fs: block,
        selections,
        observables,
    })
}

fn selection_rows(value: &Value) -> Result<Vec<SelectionQuery>, Error> {
    let rows = value
        .as_array()
        .ok_or(Error::from("analysis selection must be an array of tables"))?;
    let mut queries = Vec::with_capacity(rows.len());
    for row in rows {
        let row = row.as_table().ok_or(Error::from("each analysis selection must be a table"))?;
        queries.push(SelectionQuery {
            name: required_str(row, "name")?.to_string(),
            all: optional_bool(row, "all")?,
            indices: optional_usize(row, "index")?,
            atoms: optional_strings(row, "atom")?,
            particle_names: optional_strings(row, "particle")?,
            residues: optional_strings(row, "residue")?,
            residue_numbers: optional_usize(row, "residue_number")?,
            elements: optional_strings(row, "element")?,
        });
    }
    Ok(queries)
}

fn observable_rows(value: &Value) -> Result<Vec<Observable>, Error> {
    let rows = value
        .as_array()
        .ok_or(Error::from("analysis observable must be an array of tables"))?;
    if rows.is_empty() {
        return Err(Error::from("analysis file needs at least one [[observable]]"));
    }
    let mut observables = Vec::with_capacity(rows.len());
    for row in rows {
        let row = row.as_table().ok_or(Error::from("each analysis observable must be a table"))?;
        let name = required_str(row, "name")?.to_string();
        let kind = required_str(row, "kind")?;
        let kind = match kind {
            "rmsd" | "rmsf" | "rg" | "sasa" | "hbonds" => {
                let selection = required_str(row, "selection")?.to_string();
                match kind {
                    "rmsd" => ObservableKind::Rmsd { selection },
                    "rmsf" => ObservableKind::Rmsf { selection },
                    "rg" => ObservableKind::Rg { selection },
                    "sasa" => ObservableKind::Sasa { selection },
                    "hbonds" => ObservableKind::Hbonds { selection },
                    _ => unreachable!("kind was matched above"),
                }
            }
            "distance" => ObservableKind::Distance {
                first: required_usize(row, "first")?,
                second: required_usize(row, "second")?,
            },
            "hbond_occupancy" => ObservableKind::HbondOccupancy {
                donor: required_usize(row, "donor")?,
                hydrogen: required_usize(row, "hydrogen")?,
                acceptor: required_usize(row, "acceptor")?,
            },
            other => {
                return Err(Error::from(format!(
                    "unknown analysis kind '{other}' (rmsd, rmsf, rg, sasa, hbonds, hbond_occupancy, distance)"
                )))
            }
        };
        observables.push(Observable { name, kind });
    }
    Ok(observables)
}

fn required_str<'a>(table: &'a Table, key: &str) -> Result<&'a str, Error> {
    table
        .get(key)
        .ok_or_else(|| Error::from(format!("analysis file is missing '{key}'")))?
        .as_str()
        .ok_or_else(|| Error::from(format!("analysis '{key}' must be a string")))
}

fn optional_bool(table: &Table, key: &str) -> Result<bool, Error> {
    match table.get(key) {
        Some(value) => value
            .as_bool()
            .ok_or_else(|| Error::from(format!("analysis '{key}' must be a boolean"))),
        None => Ok(false),
    }
}

fn optional_strings(table: &Table, key: &str) -> Result<Vec<String>, Error> {
    match table.get(key) {
        Some(value) => {
            let values = value.as_array().ok_or_else(|| {
                Error::from(format!("analysis '{key}' must be an array of strings"))
            })?;
            values
                .iter()
                .map(|value| {
                    value.as_str().map(str::to_string).ok_or_else(|| {
                        Error::from(format!("analysis '{key}' must be an array of strings"))
                    })
                })
                .collect()
        }
        None => Ok(Vec::new()),
    }
}

fn optional_usize(table: &Table, key: &str) -> Result<Vec<usize>, Error> {
    match table.get(key) {
        Some(Value::Array(values)) => values.iter().map(|value| usize_value(value, key)).collect(),
        Some(_) => Err(Error::from(format!("analysis '{key}' must be an array of integers"))),
        None => Ok(Vec::new()),
    }
}

fn required_usize(table: &Table, key: &str) -> Result<usize, Error> {
    let value = table
        .get(key)
        .ok_or_else(|| Error::from(format!("analysis file is missing '{key}'")))?;
    usize_value(value, key)
}

fn usize_value(value: &Value, key: &str) -> Result<usize, Error> {
    let integer = value
        .as_integer()
        .ok_or_else(|| Error::from(format!("analysis '{key}' must be an integer")))?;
    usize::try_from(integer)
        .map_err(|_| Error::from(format!("analysis '{key}' must be a non-negative integer")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strict_analysis_rejects_ignored_or_misplaced_fields() {
        let valid = "timestep = '1 fs'\n[[selection]]\nname = 'all'\nall = true\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'all'\n";
        assert!(parse_analysis_strict(valid).is_ok());
        for modified in [
            valid.replace("all = true", "all = true\nresidues = ['ALA']"),
            valid.replace("selection = 'all'", "selection = 'all'\nfirst = 0"),
            valid.replace("timestep = '1 fs'", "timestep = '1 fs'\nblockz = '2 fs'"),
        ] {
            assert!(parse_analysis_strict(&modified).is_err());
        }
    }

    #[test]
    fn parses_the_manuscript_definitions_and_defaults_the_block_to_one_nanosecond() {
        let plan = parse_analysis(
            r#"
            timestep = "2 fs"
            [[selection]]
            name = "calpha"
            atom = ["CA"]
            [[observable]]
            name = "rmsd-ca"
            kind = "rmsd"
            selection = "calpha"
            [[observable]]
            name = "ends"
            kind = "distance"
            first = 3
            second = 9
            "#,
        )
        .expect("parse");
        assert!((plan.timestep_fs - 2.0).abs() < 1.0e-12);
        assert!((plan.block_fs - 1.0e6).abs() < 1.0e-6);
        assert_eq!(plan.selections[0].atoms, vec!["CA".to_string()]);
        assert!(matches!(
            plan.observables[1].kind,
            ObservableKind::Distance {
                first: 3,
                second: 9
            }
        ));
    }

    #[test]
    fn unknown_kind_is_rejected() {
        let error = parse_analysis(
            r#"
            timestep = "2 fs"
            [[observable]]
            name = "bad"
            kind = "cmap"
            "#,
        )
        .expect_err("kind");
        assert!(error.to_string().contains("unknown analysis kind"), "{error}");
    }

    #[test]
    fn explicit_hbond_occupancy_requires_nonnegative_atom_indices() {
        let prefix = "timestep = '2 fs'\n[[observable]]\nname = 'bond'\nkind = 'hbond_occupancy'\n";
        let plan =
            parse_analysis(&format!("{prefix}donor = 2\nhydrogen = 3\nacceptor = 7\n")).unwrap();
        assert!(matches!(
            plan.observables[0].kind,
            ObservableKind::HbondOccupancy {
                donor: 2,
                hydrogen: 3,
                acceptor: 7
            }
        ));
        assert!(
            parse_analysis(&format!("{prefix}donor = -1\nhydrogen = 3\nacceptor = 7\n")).is_err()
        );
        assert!(parse_analysis(&format!("{prefix}donor = 2\nhydrogen = 3\n")).is_err());
    }
}
