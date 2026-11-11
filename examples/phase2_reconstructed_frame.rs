// Gumol — BSD license
//! Fixed-state force diagnostic for a constraint-projected membrane frame.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::units;
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::ConstraintMonitor;
    use serde_json::json;
    use std::{env, fs};

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected topology and projected coordinates");
    let mut system = read_amber_with_nonbonded_options(
        &fs::read_to_string(&args[1]).unwrap(),
        &fs::read_to_string(&args[2]).unwrap(),
        &AmberOptions {
            cutoff: Some(10.0),
            coulomb: AmberCoulomb::Pme,
            ewald_accuracy: 1e-9,
            pme_spacing: 0.5,
        },
        &AmberNonbondedOptions {
            pme_order: 6,
            dispersion_correction: true,
            lj_energy_shift: false,
        },
    )
    .unwrap();
    assert_eq!(system.size(), 32512);
    let geometry = ConstraintMonitor::hydrogen_bonds(&system).unwrap().inspect(&system).unwrap();
    assert_eq!(geometry.distances, 25856);
    system.enable_neighbor_list();
    let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
    let forces: Vec<[f64; 3]> = system
        .forces()
        .iter()
        .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
        .collect();
    assert!(energy.is_finite() && forces.iter().flatten().all(|x| x.is_finite()));
    println!(
        "{}",
        json!({"schema_version":1, "atoms":system.size(), "energy_kj_mol":energy,
               "forces_kj_mol_nm":forces, "constraints":geometry.distances,
               "maximum_relative_constraint_error":geometry.maximum_relative_error,
               "box_nm":std::array::from_fn::<_,3,_>(|i| system.cell.lengths()[i]/10.0),
               "scope":"Fixed reconstructed geometry; not a dynamics or equilibration check."})
    );
}
