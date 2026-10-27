// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::collections::HashMap;

use toml::value::Table;

use super::PdbError;

const AMINO_ACIDS: &str = include_str!("../../data/pdb/amino_acids.toml");
const BACKBONE: &str = include_str!("../../data/pdb/backbone_geometry.toml");

/// One standard residue from the library file.
#[derive(Clone, Debug)]
pub struct LibraryResidue {
    pub formal_charge: i32,
    /// Heavy-atom names. Bond endpoints must be in this list.
    pub atoms: Vec<String>,
    pub bonds: Vec<(String, String)>,
}

/// Extended-backbone geometry. Lengths are Ångströms. Angles are degrees.
#[derive(Clone, Debug)]
pub struct BackboneGeometry {
    pub phi_deg: f64,
    pub psi_deg: f64,
    pub omega_deg: f64,
    pub n_ca: f64,
    pub ca_c: f64,
    pub c_n: f64,
    pub c_o: f64,
    pub ca_cb: f64,
    pub angle_n_ca_c: f64,
    pub angle_ca_c_n: f64,
    pub angle_c_n_ca: f64,
    pub angle_ca_c_o: f64,
}

pub fn residues() -> Result<HashMap<String, LibraryResidue>, PdbError> {
    let table: Table = toml::from_str(AMINO_ACIDS).map_err(|err| PdbError::new(err.to_string()))?;
    let mut residues = HashMap::new();
    for (name, value) in &table {
        let entry = value
            .as_table()
            .ok_or_else(|| PdbError::new(format!("{name} must be a table")))?;
        let charge = entry
            .get("charge")
            .and_then(toml::Value::as_integer)
            .ok_or_else(|| PdbError::new(format!("{name} charge must be an integer")))?;
        let atoms = string_list(entry, "atoms", name)?;
        let bonds = entry
            .get("bonds")
            .and_then(toml::Value::as_array)
            .ok_or_else(|| PdbError::new(format!("{name} bonds must be an array")))?;
        let mut pairs = Vec::new();
        for bond in bonds {
            let pair = bond
                .as_array()
                .ok_or_else(|| PdbError::new(format!("{name} bond must be a pair")))?;
            if pair.len() != 2 {
                return Err(PdbError::new(format!("{name} bond must be a pair")));
            }
            let left = pair[0].as_str().ok_or_else(|| PdbError::new("bond name"))?.to_string();
            let right = pair[1].as_str().ok_or_else(|| PdbError::new("bond name"))?.to_string();
            if !atoms.iter().any(|atom| atom == &left) || !atoms.iter().any(|atom| atom == &right) {
                return Err(PdbError::new(format!(
                    "{name} bond {left}-{right} is not in the atom list"
                )));
            }
            pairs.push((left, right));
        }
        let _ = residues.insert(
            name.clone(),
            LibraryResidue {
                formal_charge: charge as i32,
                atoms,
                bonds: pairs,
            },
        );
    }
    if residues.len() != 20 {
        return Err(PdbError::new(format!(
            "residue library has {} names, expected 20",
            residues.len()
        )));
    }
    if residues.values().any(|residue| residue.atoms.is_empty()) {
        return Err(PdbError::new("a residue library entry has no atoms"));
    }
    Ok(residues)
}

pub fn backbone() -> Result<BackboneGeometry, PdbError> {
    let table: Table = toml::from_str(BACKBONE).map_err(|err| PdbError::new(err.to_string()))?;
    let number = |key: &str| -> Result<f64, PdbError> {
        match table.get(key) {
            Some(toml::Value::Float(value)) => Ok(*value),
            Some(toml::Value::Integer(value)) => Ok(*value as f64),
            _ => Err(PdbError::new(format!("backbone geometry missing {key}"))),
        }
    };
    Ok(BackboneGeometry {
        phi_deg: number("phi_deg")?,
        psi_deg: number("psi_deg")?,
        omega_deg: number("omega_deg")?,
        n_ca: number("n_ca")?,
        ca_c: number("ca_c")?,
        c_n: number("c_n")?,
        c_o: number("c_o")?,
        ca_cb: number("ca_cb")?,
        angle_n_ca_c: number("angle_n_ca_c")?,
        angle_ca_c_n: number("angle_ca_c_n")?,
        angle_c_n_ca: number("angle_c_n_ca")?,
        angle_ca_c_o: number("angle_ca_c_o")?,
    })
}

pub fn one_letter(code: char) -> Result<&'static str, PdbError> {
    let name = match code.to_ascii_uppercase() {
        'A' => "ALA",
        'C' => "CYS",
        'D' => "ASP",
        'E' => "GLU",
        'F' => "PHE",
        'G' => "GLY",
        'H' => "HIS",
        'I' => "ILE",
        'K' => "LYS",
        'L' => "LEU",
        'M' => "MET",
        'N' => "ASN",
        'P' => "PRO",
        'Q' => "GLN",
        'R' => "ARG",
        'S' => "SER",
        'T' => "THR",
        'V' => "VAL",
        'W' => "TRP",
        'Y' => "TYR",
        _ => return Err(PdbError::new(format!("unknown one-letter code '{code}'"))),
    };
    Ok(name)
}

fn string_list(table: &Table, key: &str, name: &str) -> Result<Vec<String>, PdbError> {
    let values = table
        .get(key)
        .and_then(toml::Value::as_array)
        .ok_or_else(|| PdbError::new(format!("{name} {key} must be an array")))?;
    let mut names = Vec::new();
    for value in values {
        names.push(
            value
                .as_str()
                .ok_or_else(|| PdbError::new(format!("{name} {key} entries must be strings")))?
                .to_string(),
        );
    }
    Ok(names)
}
