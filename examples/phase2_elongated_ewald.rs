// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Static Ewald diagnostic; this is not a production configuration.

use std::{env, fs};

use gumol_core::{units, Ewald};
use gumol_input::{read_amber, AmberCoulomb, AmberOptions};

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 4, "expected Amber topology, coordinates and Ewald accuracy");
    let top = fs::read_to_string(&args[1]).expect("topology");
    let crd = fs::read_to_string(&args[2]).expect("coordinates");
    let accuracy: f64 = args[3].parse().expect("accuracy");
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Ewald,
        ewald_accuracy: accuracy,
        ..AmberOptions::default()
    };
    let mut system = read_amber(&top, &crd, &options).expect("Amber system");
    system.enable_neighbor_list();
    let parameters = Ewald::with_accuracy(10.0, accuracy, &system);
    eprintln!("alpha_per_angstrom {:.17} kmax {}", parameters.alpha, parameters.kmax);
    let evaluator = system.energy_evaluator();
    for (name, value) in [
        ("pairs", evaluator.pairs()),
        ("pairs_tail", evaluator.pairs_tail()),
        ("bonds", evaluator.bonds()),
        ("angles", evaluator.angles()),
        ("dihedrals", evaluator.dihedrals()),
        ("coulomb", evaluator.coulomb()),
    ] {
        eprintln!("{name} {:.12}", units::to(value, "kJ/mol").unwrap());
    }
    println!("energy_kj_mol {:.12}", units::to(system.potential_energy(), "kJ/mol").unwrap());
    for force in system.forces() {
        println!(
            "{:.12} {:.12} {:.12}",
            units::to(force[0], "kJ/mol/nm").unwrap(),
            units::to(force[1], "kJ/mol/nm").unwrap(),
            units::to(force[2], "kJ/mol/nm").unwrap()
        );
    }
}
