// Gumol — BSD license
//! Count the experimental constraint model without advancing a simulation.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::units;
    use gumol_input::{read_amber_with_pme_order, AmberCoulomb, AmberOptions};
    use gumol_sim::md::ExperimentalSynchronizedBarostat;
    use serde_json::json;
    use std::{env, fs};

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected topology and coordinates");
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: 0.5,
        ..AmberOptions::default()
    };
    let system = read_amber_with_pme_order(
        &fs::read_to_string(&args[1]).unwrap(),
        &fs::read_to_string(&args[2]).unwrap(),
        &options,
        6,
    )
    .expect("Amber import");
    let integrator = ExperimentalSynchronizedBarostat::new(
        0.1,
        20000.0,
        units::from(4.5e-5, "bar^-1").unwrap(),
        units::from(1.0, "bar").unwrap(),
        units::from(1.0, "bar").unwrap(),
    )
    .unwrap()
    .with_molecular_scaling();
    println!(
        "{}",
        json!({"atoms": system.size(), "molecules": system.molecules().count(),
            "constraints": integrator.constrained_degrees_of_freedom(&system)})
    );
}
