// Gumol — BSD license
//! Bounded molecular Metropolis/CSVR water validation; not production.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::{units, DegreesOfFreedom};
    use gumol_input::{read_amber_with_pme_order, AmberCoulomb, AmberOptions};
    use gumol_sim::md::{
        CSVRThermostat, ConstraintPolicy, ExperimentalMolecularMonteCarloBarostat,
        MolecularDynamics, MolecularVolumeCoupling, VelocityVerlet,
    };
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::{BoltzmannVelocities, InitVelocities, Propagator};
    use serde_json::json;
    use std::{env, fs};

    let args: Vec<_> = env::args().collect();
    assert!(
        args.len() == 5 || (args.len() == 6 && args[5] == "--gpu"),
        "expected topology, coordinates, timestep, constraint history and optional --gpu"
    );
    let require_gpu = args.len() == 6;
    #[cfg(not(feature = "gpu"))]
    assert!(!require_gpu, "GPU execution requires the gpu build feature");
    let dt: f64 = args[3].parse().expect("timestep");
    assert!(dt == 1.0 || dt == 2.0);
    let options = AmberOptions {
        cutoff: Some(7.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: 0.2,
    };
    let mut system = read_amber_with_pme_order(
        &fs::read_to_string(&args[1]).unwrap(),
        &fs::read_to_string(&args[2]).unwrap(),
        &options,
        6,
    )
    .expect("Amber import");
    assert_eq!(system.size(), 342);
    assert_eq!(system.molecules().count(), 114);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(342);
    let mut initial = BoltzmannVelocities::new(303.15);
    initial.seed(20261110);
    initial.init(&mut system);
    system.enable_neighbor_list();
    #[cfg(feature = "gpu")]
    let gpu_stats = if require_gpu {
        use gumol_gpu::{GpuAccelerator, GpuForceProvider};
        let mut accelerator = GpuAccelerator::new().expect("GPU required");
        let mut profile = accelerator.profile().clone();
        // Explicit diagnostic override for this 342-atom fixture.
        profile.min_atoms_for_gpu = 342;
        accelerator.set_profile(profile);
        let provider =
            std::sync::Arc::new(GpuForceProvider::new(accelerator).with_strict_mode(true));
        let stats = provider.stats();
        system.set_force_provider(provider);
        Some(stats)
    } else {
        None
    };
    let mut md = MolecularDynamics::from_integrator(Box::new(
        VelocityVerlet::new(dt).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
    ));
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(303.15, 1000.0 / dt, 20261112)));
    md.set_experimental_molecular_barostat(
        ExperimentalMolecularMonteCarloBarostat::new(
            303.15,
            units::from(1.0, "bar").unwrap(),
            10.0,
            25,
            MolecularVolumeCoupling::SemiIsotropic,
            20261111,
        )
        .unwrap(),
    )
    .unwrap();
    md.setup(&mut system);
    let factor = (303.15 / system.temperature()).sqrt();
    assert!(factor.is_finite() && factor > 0.0);
    for velocity in system.particles_mut().velocity {
        *velocity *= factor;
    }
    let mut history = ConstraintHistoryOutput::new(&args[4]).expect("new constraint history");
    history.setup(&system);
    let mut trials = Vec::new();
    for step in 1..=1000 {
        system.step = step;
        md.propagate(&mut system);
        history.write(&system);
        if let Some(trial) = md.molecular_volume_trial() {
            let positions: Vec<[f64; 3]> = system
                .particles()
                .position
                .iter()
                .map(|p| [p[0] / 10.0, p[1] / 10.0, p[2] / 10.0])
                .collect();
            let forces: Vec<[f64; 3]> = system
                .forces()
                .iter()
                .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
                .collect();
            let energy_change = trial.energy_change.map(|e| units::to(e, "kJ/mol").unwrap());
            let box_nm: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
            trials.push(json!({"step": step, "accepted": trial.accepted,
                "old_volume_nm3": trial.old_volume / 1000.0,
                "proposed_volume_nm3": trial.proposed_volume / 1000.0,
                "scale": trial.length_scale, "uniform": trial.acceptance_uniform,
                "energy_change_kj_mol": energy_change, "cost": trial.cost,
                "positions_nm": positions, "box_nm": box_nm,
                "forces_kj_mol_nm": forces, "temperature_k": system.temperature()}));
        }
    }
    history.finish(&system);
    #[cfg(feature = "gpu")]
    let device = gpu_stats.map(|stats| {
        json!({"required": true, "minimum_atoms_override": 342,
        "pair_stats": stats.snapshot(), "coulomb_stats": stats.coulomb_snapshot()})
    });
    #[cfg(not(feature = "gpu"))]
    let device: Option<serde_json::Value> = None;
    println!(
        "{}",
        json!({"schema_version": 1, "completed_steps": 1000,
        "atoms": 342, "waters": 114, "constraints": 342,
        "timestep_fs": dt, "temperature_k": 303.15, "pressure_bar": 1.0,
        "trial_interval": 25, "maximum_volume_change_angstrom3": 10.0,
        "coupling": "semi-isotropic", "trials": trials, "device": device})
    );
}
