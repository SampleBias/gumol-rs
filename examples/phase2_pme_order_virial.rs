// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Static research-only PME mesh-order diagnostic for unbonded particles.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("this diagnostic requires the pme feature");
}

#[cfg(feature = "pme")]
fn main() {
    use std::{env, fs};

    use gumol_core::{units, Ewald, Pme, SharedPme};
    use gumol_input::{read_amber, AmberCoulomb, AmberOptions};

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 6, "expected topology, coordinates, accuracy, spacing and order");
    let top = fs::read_to_string(&args[1]).expect("topology");
    let crd = fs::read_to_string(&args[2]).expect("coordinates");
    let accuracy: f64 = args[3].parse().expect("accuracy");
    let spacing: f64 = args[4].parse().expect("spacing");
    let order: usize = args[5].parse().expect("order");
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: accuracy,
        pme_spacing: spacing,
        ..AmberOptions::default()
    };
    let mut system = read_amber(&top, &crd, &options).expect("Amber system");
    let parameters = Ewald::with_accuracy(10.0, accuracy, &system);
    // This replaces the imported solver and is intended only for unbonded
    // synthetic cases without exclusion or special-pair scales.
    system.set_coulomb_potential(Box::new(SharedPme::new(Pme::new(
        10.0,
        spacing,
        order,
        parameters.alpha,
    ))));
    eprintln!("alpha_per_angstrom {:.17} kmax {}", parameters.alpha, parameters.kmax);
    println!("energy {:.15}", units::to(system.potential_energy(), "kJ/mol").unwrap());
    for force in system.forces() {
        println!(
            "force {:.15} {:.15} {:.15}",
            units::to(force[0], "kJ/mol/nm").unwrap(),
            units::to(force[1], "kJ/mol/nm").unwrap(),
            units::to(force[2], "kJ/mol/nm").unwrap()
        );
    }
    let virial = system.virial();
    for i in 0..3 {
        println!(
            "virial {:.15} {:.15} {:.15}",
            units::to(virial[i][0], "kJ/mol").unwrap(),
            units::to(virial[i][1], "kJ/mol").unwrap(),
            units::to(virial[i][2], "kJ/mol").unwrap()
        );
    }
}
