// Gumol — BSD license
//! Device-required finer-mesh TIP3P pressure diagnostic, not production.

#[cfg(not(all(feature = "pme", feature = "gpu")))]
fn main() {
    panic!("requires the pme and gpu features");
}

#[cfg(all(feature = "pme", feature = "gpu"))]
fn main() {
    use gumol_core::{units, DegreesOfFreedom};
    use gumol_gpu::{GpuAccelerator, GpuForceProvider, GpuProfile};
    use gumol_input::{read_amber_with_pme_order, AmberCoulomb, AmberOptions};
    use gumol_sim::md::{BerendsenThermostat, ExperimentalSynchronizedBarostat};
    use gumol_sim::{BoltzmannVelocities, InitVelocities};
    use serde_json::json;
    use std::{env, fs, sync::Arc};

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 4, "expected topology, coordinates and timestep");
    let timestep: f64 = args[3].parse().expect("timestep");
    assert!(timestep == 1.0 || timestep == 2.0);
    let options = AmberOptions {
        cutoff: Some(7.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: 0.2,
        ..AmberOptions::default()
    };
    let mut system = read_amber_with_pme_order(
        &fs::read_to_string(&args[1]).expect("topology"),
        &fs::read_to_string(&args[2]).expect("coordinates"),
        &options,
        6,
    )
    .expect("Amber import");
    assert_eq!(system.size(), 342);
    assert_eq!(system.molecules().count(), 114);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(342);
    let mut initial = BoltzmannVelocities::new(303.15);
    initial.seed(20261109);
    initial.init(&mut system);
    system.enable_neighbor_list();
    let mut profile = GpuProfile::from_compute_capability(7, 5);
    profile.min_atoms_for_gpu = 342;
    let provider = Arc::new(
        GpuForceProvider::new(GpuAccelerator::with_profile(profile).expect("CUDA required"))
            .with_strict_mode(true),
    );
    let stats = provider.stats();
    system.set_force_provider(provider);
    let mut integrator = ExperimentalSynchronizedBarostat::new(
        timestep,
        2000.0 / timestep,
        units::from(4.5e-5, "bar^-1").unwrap(),
        units::from(1.0, "bar").unwrap(),
        units::from(1.0, "bar").unwrap(),
    )
    .expect("settings")
    .with_molecular_scaling()
    .with_saved_constraint_monitor();
    integrator
        .setup_with_projected_temperature(&mut system, 303.15)
        .expect("constraint and temperature setup");
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 342);
    let mut thermostat = BerendsenThermostat::new(303.15, 1000.0 / timestep);
    let mut frames = Vec::with_capacity(500);
    for step in 0..500 {
        let positions: Vec<[f64; 3]> = system
            .particles()
            .position
            .iter()
            .map(|p| [p[0] / 10.0, p[1] / 10.0, p[2] / 10.0])
            .collect();
        let velocities: Vec<[f64; 3]> = system
            .particles()
            .velocity
            .iter()
            .map(|v| [v[0] * 100.0, v[1] * 100.0, v[2] * 100.0])
            .collect();
        let forces: Vec<[f64; 3]> = system
            .forces()
            .iter()
            .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
            .collect();
        let cell: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
        let temperature = system.temperature();
        let trace = integrator
            .step_with_reference_bounded_berendsen_thermostat(&mut system, &mut thermostat)
            .expect("experimental thermostat and pressure step");
        let pressure: [f64; 3] =
            std::array::from_fn(|i| units::to(trace.pressure[i][i], "bar").unwrap());
        let scale: [f64; 3] = std::array::from_fn(|i| trace.applied_scale[i][i]);
        frames.push(
            json!({"step": step, "positions_nm": positions, "velocities_nm_ps": velocities,
            "forces_kj_mol_nm": forces, "box_nm": cell, "temperature_k": temperature,
            "pressure_bar": pressure, "scale": scale}),
        );
    }
    let final_positions: Vec<[f64; 3]> = system
        .particles()
        .position
        .iter()
        .map(|p| [p[0] / 10.0, p[1] / 10.0, p[2] / 10.0])
        .collect();
    let final_velocities: Vec<[f64; 3]> = system
        .particles()
        .velocity
        .iter()
        .map(|v| [v[0] * 100.0, v[1] * 100.0, v[2] * 100.0])
        .collect();
    let final_cell: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
    assert_eq!(stats.snapshot(), (1001, 0, 0));
    assert_eq!(stats.coulomb_snapshot(), (1001, 0, 0));
    println!(
        "{}",
        json!({"schema_version": 1, "atoms": 342, "waters": 114,
        "constraints": 342, "timestep_fs": timestep, "completed_steps": 500, "frames": frames,
        "pair_stats": stats.snapshot(), "coulomb_stats": stats.coulomb_snapshot(),
        "final_state": {"positions_nm": final_positions, "velocities_nm_ps": final_velocities,
                        "box_nm": final_cell, "temperature_k": system.temperature()}})
    );
}
