// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Diagnostic only: compare Amber import with existing pair-tail formulas
//! enabled after loading. This does not change an importer or a default.

#[cfg(feature = "pme")]
use std::{collections::BTreeMap, env, fs};

#[cfg(feature = "pme")]
use gumol_core::units;
#[cfg(feature = "pme")]
use gumol_input::{read_amber, AmberCoulomb, AmberOptions};

#[cfg(feature = "pme")]
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "usage: amber_tail_audit topology.prmtop coordinates.inpcrd");
    let topology = fs::read_to_string(&args[1]).expect("read topology");
    let coordinates = fs::read_to_string(&args[2]).expect("read coordinates");
    // Coulomb is irrelevant to a tail on/off difference. The same unchanged
    // settings are used on both sides, and a neighbor list limits the work.
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Pme,
        ..AmberOptions::default()
    };
    let mut system = read_amber(&topology, &coordinates, &options).expect("load Amber system");
    system.enable_neighbor_list();
    let before_tail = system.energy_evaluator().pairs_tail();
    let before_pressure = system.pressure();
    let mut types = BTreeMap::new();
    for (index, name) in system.particles().name.iter().enumerate() {
        types.entry(name.clone()).or_insert(index);
    }
    let types: Vec<_> = types.into_iter().collect();
    let mut enabled = 0;
    for (i, (name_i, index_i)) in types.iter().enumerate() {
        for (name_j, index_j) in types.iter().skip(i) {
            if let Some(mut pair) = system.pair_potential(*index_i, *index_j).cloned() {
                pair.enable_tail_corrections();
                system.set_pair_potential((name_i, name_j), pair);
                enabled += 1;
            }
        }
    }
    let after_tail = system.energy_evaluator().pairs_tail();
    let after_pressure = system.pressure();
    println!("enabled_type_pairs {enabled}");
    println!("initial_tail_kj_mol {:.12}", units::to(before_tail, "kJ/mol").unwrap());
    println!(
        "tail_energy_delta_kj_mol {:.12}",
        units::to(after_tail - before_tail, "kJ/mol").unwrap()
    );
    println!(
        "pressure_delta_bar {:.12}",
        units::to(after_pressure - before_pressure, "bar").unwrap()
    );
}

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("amber_tail_audit requires the pme feature");
}
