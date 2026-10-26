// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Element assignment for analysis.
//!
//! A topology atomic number wins. Otherwise an exact element symbol wins
//! (`Ca` is calcium, `C` is carbon). A longer name such as an Amber type or a
//! PDB atom name uses its first letter, so `CA`, `CT`, and `CB` are carbon
//! and `OH` is oxygen. That keeps alpha carbon distinct from the symbol `Ca`.

use gumol_core::System;

const SYMBOLS: &[(&str, u8)] = &[
    ("H", 1),
    ("C", 6),
    ("N", 7),
    ("O", 8),
    ("F", 9),
    ("Na", 11),
    ("Mg", 12),
    ("P", 15),
    ("S", 16),
    ("Cl", 17),
    ("K", 19),
    ("Ca", 20),
    ("Fe", 26),
    ("Cu", 29),
    ("Zn", 30),
    ("Br", 35),
];

/// van der Waals radius in Å. Organic values are Bondi, J. Phys. Chem. 68,
/// 441–451 (1964). Any other element uses 2.0 Å, which is only an occluding
/// radius and is not a Bondi value.
pub fn vdw_radius(atomic_number: u8) -> f64 {
    match atomic_number {
        1 => 1.20,
        6 => 1.70,
        7 => 1.55,
        8 => 1.52,
        9 => 1.47,
        15 | 16 => 1.80,
        17 => 1.75,
        _ => 2.0,
    }
}

pub fn atomic_number(system: &System, index: usize) -> u8 {
    if let Some(label) = system.atom_labels().get(index) {
        if label.atomic_number > 0 {
            return label.atomic_number;
        }
        if !label.atom.is_empty() {
            let from_atom = from_name(&label.atom);
            if from_atom > 0 {
                return from_atom;
            }
        }
    }
    from_name(&system.particles().name[index])
}

/// Exact element symbol, such as `C` or `Ca`. `CA` is not calcium.
pub fn parse_symbol(symbol: &str) -> Option<u8> {
    lookup(symbol)
}

pub fn from_name(name: &str) -> u8 {
    if let Some(number) = lookup(name) {
        return number;
    }
    name.chars()
        .next()
        .and_then(|letter| lookup(&letter.to_ascii_uppercase().to_string()))
        .unwrap_or(0)
}

fn lookup(name: &str) -> Option<u8> {
    SYMBOLS.iter().find(|(symbol, _)| *symbol == name).map(|(_, number)| *number)
}
