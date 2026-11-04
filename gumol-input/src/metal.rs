// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! TOML for a bonded metal site.
//!
//! The reduced Cu/Zn superoxide-dismutase set is
//! [`REDUCED_CU_ZN_SOD_MODEL`](gumol_core::REDUCED_CU_ZN_SOD_MODEL).
//! `bond_equilibrium` replaces a published distance and leaves the force
//! constant alone. `notes` are written to the log when the site is installed.

use toml::value::{Table, Value};

use gumol_core::units;
use gumol_core::{BondedMetalSite, ReducedCuZnLigands, REDUCED_CU_ZN_SOD_MODEL};

use crate::extract;
use crate::Error;

/// A parsed site and the notes that accompany it.
#[derive(Debug)]
pub struct MetalSiteInput {
    /// Bonds and angles to install.
    pub site: BondedMetalSite,
    /// Study notes. These do not change the Hamiltonian.
    pub notes: Vec<String>,
}

/// Read `metal_site` from a system table. An absent key is an empty list.
pub fn read_metal_sites(system: &Table) -> Result<Vec<MetalSiteInput>, Error> {
    let Some(value) = system.get("metal_site") else {
        return Ok(Vec::new());
    };
    let tables = value
        .as_array()
        .ok_or(Error::from("'metal_site' must be an array of tables in system"))?;
    let mut sites = Vec::with_capacity(tables.len());
    for table in tables {
        let table = table.as_table().ok_or(Error::from("'metal_site' entries must be tables"))?;
        sites.push(read_one(table)?);
    }
    Ok(sites)
}

fn read_one(table: &Table) -> Result<MetalSiteInput, Error> {
    let model = extract::str("model", table, "metal site")?;
    if model != REDUCED_CU_ZN_SOD_MODEL {
        return Err(Error::from(format!("unknown metal-site model '{model}'")));
    }
    let nd1 = one_index("copper_nd1", table)?;
    let od1 = one_index("zinc_od1", table)?;
    let ne2 = fixed2("copper_ne2", table)?;
    let zn_n = fixed3("zinc_nd1", table)?;
    let mut site = BondedMetalSite::reduced_cu_zn_sod(ReducedCuZnLigands {
        copper: index("copper", table)?,
        zinc: index("zinc", table)?,
        copper_nd1: nd1,
        copper_ne2: ne2,
        zinc_nd1: zn_n,
        zinc_od1: od1,
    })
    .map_err(|err| Error::from(err.to_string()))?;
    if let Some(rows) = table.get("bond_equilibrium") {
        let rows = rows
            .as_array()
            .ok_or(Error::from("'bond_equilibrium' must be an array of tables in metal site"))?;
        for row in rows {
            let row =
                row.as_table().ok_or(Error::from("'bond_equilibrium' entries must be tables"))?;
            let ligand = index("ligand", row)?;
            let distance = units::from_str(extract::str("distance", row, "bond_equilibrium")?)?;
            site.set_bond_equilibrium(ligand, distance)
                .map_err(|err| Error::from(err.to_string()))?;
        }
    }
    Ok(MetalSiteInput {
        site,
        notes: notes(table)?,
    })
}

fn notes(table: &Table) -> Result<Vec<String>, Error> {
    let Some(value) = table.get("notes") else {
        return Ok(Vec::new());
    };
    let values = value
        .as_array()
        .ok_or(Error::from("'notes' must be an array of strings in metal site"))?;
    let mut notes = Vec::with_capacity(values.len());
    for value in values {
        let note = value
            .as_str()
            .ok_or(Error::from("'notes' must be an array of strings in metal site"))?;
        if note.is_empty() {
            return Err(Error::from("a metal-site note must not be empty"));
        }
        notes.push(note.to_string());
    }
    Ok(notes)
}

fn index(key: &str, table: &Table) -> Result<usize, Error> {
    let value = table
        .get(key)
        .ok_or(Error::from(format!("missing '{key}' key in metal site")))?;
    let Value::Integer(value) = value else {
        return Err(Error::from(format!("'{key}' must be an atom index in metal site")));
    };
    if *value < 0 {
        return Err(Error::from(format!("'{key}' must be a non-negative atom index")));
    }
    Ok(*value as usize)
}

fn indexes(key: &str, table: &Table) -> Result<Vec<usize>, Error> {
    let values = extract::slice(key, table, "metal site")?;
    let mut indexes = Vec::with_capacity(values.len());
    for value in values {
        let Value::Integer(value) = value else {
            return Err(Error::from(format!(
                "'{key}' must be an array of atom indexes in metal site"
            )));
        };
        if *value < 0 {
            return Err(Error::from(format!("'{key}' must contain non-negative atom indexes")));
        }
        indexes.push(*value as usize);
    }
    Ok(indexes)
}

fn one_index(key: &str, table: &Table) -> Result<usize, Error> {
    let indexes = indexes(key, table)?;
    let [index] = indexes[..] else {
        return Err(Error::from(format!(
            "'{key}' must contain one atom; the reduced Cu/Zn model was fit for that count"
        )));
    };
    Ok(index)
}

fn fixed2(key: &str, table: &Table) -> Result<[usize; 2], Error> {
    let indexes = indexes(key, table)?;
    let Ok(indexes) = <[usize; 2]>::try_from(indexes) else {
        return Err(Error::from(format!(
            "'{key}' must contain two atoms; the reduced Cu/Zn model was fit for that count"
        )));
    };
    Ok(indexes)
}

fn fixed3(key: &str, table: &Table) -> Result<[usize; 3], Error> {
    let indexes = indexes(key, table)?;
    let Ok(indexes) = <[usize; 3]>::try_from(indexes) else {
        return Err(Error::from(format!(
            "'{key}' must contain three atoms; the reduced Cu/Zn model was fit for that count"
        )));
    };
    Ok(indexes)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::Path;

    use gumol_core::BondedMetalSite;

    fn equilibrium(site: &BondedMetalSite, ligand: usize) -> f64 {
        site.bonds()
            .iter()
            .find(|bond| bond.ligand == ligand)
            .expect("ligand")
            .equilibrium
    }

    fn amber_k(site: &BondedMetalSite, ligand: usize) -> f64 {
        site.bonds().iter().find(|bond| bond.ligand == ligand).expect("ligand").amber_k
    }

    fn close(actual: f64, expected: f64) {
        let gap = (actual - expected).abs();
        assert!(gap < 1e-12, "{actual} differs from {expected} by {gap}");
    }

    #[test]
    fn sod3_record_keeps_the_crystal_distances_and_the_omissions() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/sod3_cu_zn_site.toml");
        let text = fs::read_to_string(&path).expect("SOD3 metal-site record");
        let root: Table = toml::from_str(&text).expect("toml");
        let sites = read_metal_sites(&root).expect("sites");
        assert_eq!(sites.len(), 1);
        let site = &sites[0];
        let notes = site.notes.join("\n");
        assert!(notes.contains("N-glycan"));
        assert!(notes.contains("Asn89"));
        assert!(notes.contains("38-205"));
        assert!(notes.contains("6.654"));
        assert!(notes.contains("10.1021/jp5078906"));
        assert!(notes.contains("SOD1"));

        let terms = &sites[0].site;
        close(amber_k(terms, 2), 104.7);
        close(equilibrium(terms, 2), 2.165);
        assert!((equilibrium(terms, 2) - 1.98).abs() > 1e-6);
        close(equilibrium(terms, 3), 2.029);
        close(equilibrium(terms, 4), 2.077);
        close(equilibrium(terms, 5), 2.006);
        close(equilibrium(terms, 6), 2.144);
        close(equilibrium(terms, 7), 1.993);
        close(equilibrium(terms, 8), 2.057);
    }

    #[test]
    fn an_unknown_model_is_rejected() {
        let root: Table = toml::from_str(
            r#"
            [[metal_site]]
            model = "generic-plus-two"
            copper = 0
            zinc = 1
            copper_nd1 = [2]
            copper_ne2 = [3, 4]
            zinc_nd1 = [5, 6, 7]
            zinc_od1 = [8]
            "#,
        )
        .expect("toml");
        let error = read_metal_sites(&root).expect_err("model");
        assert!(error.to_string().contains("generic-plus-two"));
    }
}
