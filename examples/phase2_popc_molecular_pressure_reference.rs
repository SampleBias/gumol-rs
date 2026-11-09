// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Post-constraint cropped POPC molecular-pressure reference diagnostic.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("this diagnostic requires the pme feature");
}

#[cfg(feature = "pme")]
fn main() {
    use std::{env, fs};

    use gumol_core::units;
    use gumol_input::{read_amber_with_pme_order, AmberCoulomb, AmberOptions};
    use gumol_sim::md::ExperimentalSynchronizedBarostat;
    use serde_json::json;

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected Amber topology and coordinates");
    let top = fs::read_to_string(&args[1]).expect("topology");
    let crd = fs::read_to_string(&args[2]).expect("coordinates");
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: 0.5,
        ..AmberOptions::default()
    };
    let mut system = read_amber_with_pme_order(&top, &crd, &options, 6).expect("Amber system");
    let atoms = system.size();
    let molecules = system.molecules().count();
    assert_eq!(atoms, 8273);
    let mut integrator = ExperimentalSynchronizedBarostat::new(
        0.1,
        20000.0,
        units::from(4.5e-5, "bar^-1").unwrap(),
        units::from(1.0, "bar").unwrap(),
        units::from(1.0, "bar").unwrap(),
    )
    .expect("settings")
    .with_molecular_scaling()
    .with_saved_constraint_monitor();
    integrator.setup(&mut system).expect("constraint setup");
    let constraints = integrator.constrained_degrees_of_freedom(&system);
    assert!(constraints > 0);
    let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
    let initial_cell: [f64; 3] = std::array::from_fn(|axis| system.cell.lengths()[axis] / 10.0);
    let positions: Vec<[f64; 3]> = system
        .particles()
        .position
        .iter()
        .map(|position| [position[0] / 10.0, position[1] / 10.0, position[2] / 10.0])
        .collect();
    let velocities: Vec<[f64; 3]> = system
        .particles()
        .velocity
        .iter()
        .map(|velocity| {
            [
                velocity[0] * 100.0,
                velocity[1] * 100.0,
                velocity[2] * 100.0,
            ]
        })
        .collect();
    let forces: Vec<[f64; 3]> = system
        .forces()
        .iter()
        .map(|force| std::array::from_fn(|axis| units::to(force[axis], "kJ/mol/nm").unwrap()))
        .collect();
    let mut force_max = 0.0_f64;
    for force in &forces {
        for axis in 0..3 {
            let value = force[axis];
            assert!(value.is_finite());
            force_max = force_max.max(value.abs());
        }
    }
    assert!(energy.is_finite() && force_max.is_finite());
    let trace = integrator.step(&mut system).expect("molecular-scaling step");
    let pressure: [f64; 3] =
        std::array::from_fn(|axis| units::to(trace.pressure[axis][axis], "bar").unwrap());
    let scale: [f64; 3] = std::array::from_fn(|axis| trace.applied_scale[axis][axis]);
    let cell: [f64; 3] = std::array::from_fn(|axis| system.cell.lengths()[axis] / 10.0);
    assert!(pressure.iter().all(|x| x.is_finite()));
    assert!(scale.iter().chain(cell.iter()).all(|x| x.is_finite() && *x > 0.0));
    println!(
        "{}",
        json!({"schema_version": 1, "atoms": atoms, "molecules": molecules,
               "constraints": constraints, "initial_energy_kj_mol": energy,
               "initial_cell_nm": initial_cell,
               "initial_max_force_kj_mol_nm": force_max, "positions_nm": positions,
               "velocities_nm_ps": velocities,
               "forces_kj_mol_nm": forces, "pressure_bar": pressure,
               "scale": scale, "cell_nm": cell, "completed_steps": 1})
    );
}
