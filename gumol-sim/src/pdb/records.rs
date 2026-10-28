// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use gumol_core::sys::get_atomic_mass;
use gumol_core::{UnitCell, Vector3D};

use super::PdbError;

/// One kept or dropped atom before residues are grouped.
#[derive(Clone, Debug)]
pub struct RawAtom {
    pub serial: i32,
    pub name: String,
    pub alt_loc: String,
    pub residue_name: String,
    pub chain: String,
    pub sequence: i32,
    pub insertion: String,
    pub position: Vector3D,
    pub occupancy: f64,
    pub b_factor: f64,
    pub element: String,
    /// Formal charge from PDB columns 79–80, when those columns are present.
    pub charge: Option<f64>,
    pub model: usize,
}

/// Records the builder needs from one PDB file.
#[derive(Clone, Debug)]
pub struct PdbRecords {
    pub atoms: Vec<RawAtom>,
    pub alt_loc_dropped: usize,
    pub models: usize,
    pub cell: Option<UnitCell>,
    pub has_cryst1: bool,
    pub conect: Vec<(i32, i32)>,
}

pub fn parse_pdb(text: &str) -> Result<PdbRecords, PdbError> {
    let mut atoms = Vec::new();
    let mut dropped = 0_usize;
    let mut model_ordinal = 0_usize;
    let mut current_model = 0_usize;
    let mut saw_model = false;
    let mut cell = None;
    let mut has_cryst1 = false;
    let mut conect = Vec::new();
    for (number, line) in text.lines().enumerate() {
        let record = record_name(line);
        match record.as_str() {
            "MODEL" => {
                saw_model = true;
                model_ordinal += 1;
                current_model = model_number(line).unwrap_or(model_ordinal);
            }
            "ENDMDL" => current_model = 0,
            "END" => break,
            "CRYST1" => {
                cell = Some(
                    parse_cryst1(line)
                        .map_err(|err| PdbError::new(format!("line {}: {err}", number + 1)))?,
                );
                has_cryst1 = true;
            }
            "ATOM" | "HETATM" => {
                let model = if saw_model { current_model } else { 1 };
                if saw_model && model != 1 {
                    continue;
                }
                let atom = parse_atom(line)
                    .map_err(|err| PdbError::new(format!("line {}: {err}", number + 1)))?;
                if atom.alt_loc.is_empty() || atom.alt_loc == "A" {
                    let mut atom = atom;
                    atom.model = model;
                    atoms.push(atom);
                } else {
                    dropped += 1;
                }
            }
            "CONECT" => conect.extend(parse_conect(line)),
            _ => {}
        }
    }
    if atoms.is_empty() {
        return Err(PdbError::new("PDB file contains no kept atoms"));
    }
    let mut seen = std::collections::BTreeSet::new();
    for atom in &atoms {
        if !seen.insert(atom.serial) {
            return Err(PdbError::new(format!("duplicate atom serial {}", atom.serial)));
        }
    }
    let models = if saw_model { model_ordinal } else { 1 };
    if models > 1 {
        eprintln!("PDB file has {models} models; keeping model 1");
    }
    Ok(PdbRecords {
        atoms,
        alt_loc_dropped: dropped,
        models,
        cell,
        has_cryst1,
        conect,
    })
}

fn record_name(line: &str) -> String {
    cols(line, 1, 6).trim().to_string()
}

fn parse_atom(line: &str) -> Result<RawAtom, PdbError> {
    if line.len() < 54 {
        return Err(PdbError::new("truncated ATOM line"));
    }
    let serial = parse_i32(cols(line, 7, 11), "atom serial")?;
    let name = pad4(cols(line, 13, 16));
    let alt_loc = cols(line, 17, 17).trim().to_string();
    let residue_name = format!("{:<3}", cols(line, 18, 20).trim());
    if residue_name.trim().is_empty() {
        return Err(PdbError::new("ATOM line has an empty residue name"));
    }
    let chain_raw = cols(line, 22, 22);
    let chain = if chain_raw.trim().is_empty() {
        " ".to_string()
    } else {
        chain_raw.to_string()
    };
    let sequence = parse_i32(cols(line, 23, 26), "residue sequence")?;
    let insertion = cols(line, 27, 27).trim().to_string();
    let x = parse_f64(cols(line, 31, 38), "x")?;
    let y = parse_f64(cols(line, 39, 46), "y")?;
    let z = parse_f64(cols(line, 47, 54), "z")?;
    let occupancy = optional_f64(cols(line, 55, 60), 1.0)?;
    let b_factor = optional_f64(cols(line, 61, 66), 0.0)?;
    let element_col = cols(line, 77, 78).trim();
    let element = if element_col.is_empty() {
        infer_element(&name)
    } else {
        element_symbol(element_col)
    };
    Ok(RawAtom {
        serial,
        name,
        alt_loc,
        residue_name,
        chain,
        sequence,
        insertion,
        position: Vector3D::new(x, y, z),
        occupancy,
        b_factor,
        element,
        charge: parse_formal_charge(cols(line, 79, 80)),
        model: 1,
    })
}

/// PDB columns 79–80, for example `2+` or `1-`. Blank means the file did not say.
fn parse_formal_charge(text: &str) -> Option<f64> {
    let text = text.trim();
    if text.is_empty() {
        return None;
    }
    let (sign, digits) = if let Some(rest) = text.strip_prefix('+') {
        (1.0, rest)
    } else if let Some(rest) = text.strip_prefix('-') {
        (-1.0, rest)
    } else if let Some(rest) = text.strip_suffix('+') {
        (1.0, rest)
    } else if let Some(rest) = text.strip_suffix('-') {
        (-1.0, rest)
    } else {
        (1.0, text)
    };
    let magnitude: i32 = digits.parse().ok()?;
    Some(sign * f64::from(magnitude))
}

fn parse_cryst1(line: &str) -> Result<UnitCell, PdbError> {
    if line.len() < 54 {
        return Err(PdbError::new("truncated CRYST1 line"));
    }
    let a = parse_f64(cols(line, 7, 15), "cell a")?;
    let b = parse_f64(cols(line, 16, 24), "cell b")?;
    let c = parse_f64(cols(line, 25, 33), "cell c")?;
    let alpha = parse_f64(cols(line, 34, 40), "cell alpha")?;
    let beta = parse_f64(cols(line, 41, 47), "cell beta")?;
    let gamma = parse_f64(cols(line, 48, 54), "cell gamma")?;
    if a <= 0.0 || b <= 0.0 || c <= 0.0 {
        return Err(PdbError::new("CRYST1 lengths must be positive"));
    }
    let right = (alpha - 90.0).abs() < 1.0e-3
        && (beta - 90.0).abs() < 1.0e-3
        && (gamma - 90.0).abs() < 1.0e-3;
    if right {
        Ok(UnitCell::ortho(a, b, c))
    } else {
        Ok(UnitCell::triclinic(a, b, c, alpha, beta, gamma))
    }
}

fn parse_conect(line: &str) -> Vec<(i32, i32)> {
    let Ok(origin) = parse_i32(cols(line, 7, 11), "conect") else {
        return Vec::new();
    };
    let mut bonds = Vec::new();
    for (start, end) in [(12, 16), (17, 21), (22, 26), (27, 31)] {
        let text = cols(line, start, end).trim();
        if text.is_empty() {
            continue;
        }
        if let Ok(other) = parse_i32(text, "conect") {
            if other != origin {
                let (left, right) = if origin < other {
                    (origin, other)
                } else {
                    (other, origin)
                };
                bonds.push((left, right));
            }
        }
    }
    bonds
}

fn model_number(line: &str) -> Option<usize> {
    cols(line, 11, 14).trim().parse().ok()
}

fn infer_element(name: &str) -> String {
    let bytes = name.as_bytes();
    let first = bytes.first().copied().unwrap_or(b' ');
    if first == b' ' || first.is_ascii_digit() {
        let letter = name.chars().find(|c| c.is_ascii_alphabetic()).unwrap_or('X');
        return element_symbol(&letter.to_string());
    }
    element_symbol(&name.chars().take(2).collect::<String>())
}

fn element_symbol(raw: &str) -> String {
    let raw = raw.trim();
    let mut chars = raw.chars();
    let Some(first) = chars.next() else {
        return "X".to_string();
    };
    let first = first.to_ascii_uppercase();
    if let Some(second) = chars.next() {
        if second.is_ascii_alphabetic() {
            let symbol = format!("{first}{}", second.to_ascii_lowercase());
            if get_atomic_mass(&symbol).is_some() {
                return symbol;
            }
        }
    }
    first.to_string()
}

fn cols(line: &str, start: usize, end_inclusive: usize) -> &str {
    let bytes = line.as_bytes();
    let from = start - 1;
    if from >= bytes.len() {
        return "";
    }
    let to = end_inclusive.min(bytes.len());
    if from >= to {
        return "";
    }
    std::str::from_utf8(&bytes[from..to]).unwrap_or("")
}

fn pad4(text: &str) -> String {
    let mut name = text.to_string();
    while name.len() < 4 {
        name.push(' ');
    }
    name.chars().take(4).collect()
}

fn parse_f64(text: &str, what: &str) -> Result<f64, PdbError> {
    let text = text.trim();
    if text.is_empty() {
        return Err(PdbError::new(format!("{what} is missing")));
    }
    text.parse::<f64>()
        .map_err(|_| PdbError::new(format!("{what} is not a number")))
}

fn optional_f64(text: &str, default: f64) -> Result<f64, PdbError> {
    let text = text.trim();
    if text.is_empty() {
        Ok(default)
    } else {
        parse_f64(text, "real field")
    }
}

fn parse_i32(text: &str, what: &str) -> Result<i32, PdbError> {
    let text = text.trim();
    if text.is_empty() {
        return Err(PdbError::new(format!("{what} is missing")));
    }
    text.parse::<i32>()
        .map_err(|_| PdbError::new(format!("{what} is not an integer")))
}
