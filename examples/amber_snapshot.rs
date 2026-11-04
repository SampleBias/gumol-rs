// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Print a static Amber snapshot's energy and forces for external comparison.
//! Build with `--features pme`; arguments are topology, coordinate paths, and
//! optionally `pme` (default) or `ewald`, an Ewald accuracy estimate, and a
//! PME grid spacing in Å.

#[cfg(feature = "pme")]
use std::{env, fs};

#[cfg(feature = "pme")]
use gumol_core::units;
#[cfg(feature = "pme")]
use gumol_input::{read_amber, AmberCoulomb, AmberOptions};

#[cfg(feature = "pme")]
fn main() {
    let args: Vec<_> = env::args().collect();
    assert!(
        (3..=6).contains(&args.len()),
        "usage: amber_snapshot topology.prmtop coordinates.inpcrd [pme|ewald] [accuracy] [spacing_A]"
    );
    let coulomb = match args.get(3).map(String::as_str).unwrap_or("pme") {
        "pme" => AmberCoulomb::Pme,
        "ewald" => AmberCoulomb::Ewald,
        other => panic!("unknown Coulomb solver {other}; use pme or ewald"),
    };
    let topology = fs::read_to_string(&args[1]).expect("read topology");
    let coordinates = fs::read_to_string(&args[2]).expect("read coordinates");
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb,
        ewald_accuracy: args.get(4).map(|s| s.parse().expect("invalid accuracy")).unwrap_or(1.0e-5),
        pme_spacing: args.get(5).map(|s| s.parse().expect("invalid PME spacing")).unwrap_or(1.0),
    };
    let mut system = read_amber(&topology, &coordinates, &options).expect("load Amber system");
    system.enable_neighbor_list();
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
    for f in system.forces() {
        println!(
            "{:.12} {:.12} {:.12}",
            units::to(f[0], "kJ/mol/nm").unwrap(),
            units::to(f[1], "kJ/mol/nm").unwrap(),
            units::to(f[2], "kJ/mol/nm").unwrap()
        );
    }
}

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("amber_snapshot requires the pme feature");
}
