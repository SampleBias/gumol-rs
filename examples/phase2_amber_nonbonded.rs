// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Evaluate a neutral Amber fixture for the Phase 2 independent comparison.

use std::{env, fs};

use gumol_core::units;
use gumol_input::{read_amber, AmberOptions};
use serde_json::json;

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected Amber topology and coordinates");
    let topology = fs::read_to_string(&args[1]).expect("read topology");
    let coordinates = fs::read_to_string(&args[2]).expect("read coordinates");
    let options = AmberOptions {
        cutoff: Some(10.0),
        ..AmberOptions::default()
    };
    let mut system = read_amber(&topology, &coordinates, &options).expect("load Amber system");
    system.enable_neighbor_list();
    let energy = system.energy_evaluator();
    let pair = units::to(energy.pairs(), "kJ/mol").unwrap();
    let other = units::to(
        energy.pairs_tail()
            + energy.bonds()
            + energy.angles()
            + energy.dihedrals()
            + energy.coulomb(),
        "kJ/mol",
    )
    .unwrap();
    let forces: Vec<[f64; 3]> = system
        .forces()
        .iter()
        .map(|force| {
            [
                units::to(force[0], "kJ/mol/nm").unwrap(),
                units::to(force[1], "kJ/mol/nm").unwrap(),
                units::to(force[2], "kJ/mol/nm").unwrap(),
            ]
        })
        .collect();
    println!(
        "{}",
        json!({"schema_version": 1, "pair_energy_kj_mol": pair, "other_energy_kj_mol": other, "forces_kj_mol_nm": forces})
    );
}
