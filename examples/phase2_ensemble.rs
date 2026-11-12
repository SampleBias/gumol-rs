// Gumol — BSD license
//! Stream bounded ensemble diagnostics from an explicit JSON configuration.

#[cfg(feature = "pme")]
fn remove_center_of_mass_velocity(system: &mut gumol_core::System) {
    use gumol_core::Vector3D;
    let mut momentum = Vector3D::zero();
    let mut mass = 0.0;
    for (&m, v) in system.particles().mass.iter().zip(system.particles().velocity.iter()) {
        assert!(m.is_finite() && m > 0.0 && v.iter().all(|x| x.is_finite()));
        mass += m;
        momentum += m * *v;
    }
    assert!(mass.is_finite() && mass > 0.0);
    let bulk = momentum / mass;
    for v in system.particles_mut().velocity {
        *v -= bulk;
    }
}

#[cfg(feature = "pme")]
fn momentum_record(
    system: &gumol_core::System,
    step: u64,
    reported_dof: usize,
) -> serde_json::Value {
    use gumol_core::{consts::K_BOLTZMANN, units, Vector3D};

    let particles = system.particles();
    let mut momentum = Vector3D::zero();
    let mut mass = 0.0;
    for (&m, v) in particles.mass.iter().zip(particles.velocity.iter()) {
        assert!(m.is_finite() && m > 0.0 && v.iter().all(|x| x.is_finite()));
        mass += m;
        momentum += m * *v;
    }
    assert!(mass.is_finite() && mass > 0.0);
    let translational_energy = momentum.norm2() / (2.0 * mass);
    let kinetic = system.kinetic_energy();
    let internal = kinetic - translational_energy;
    assert!(internal.is_finite() && internal >= 0.0);
    assert!([681, 684].contains(&reported_dof));
    let mut record = serde_json::json!({
        "step": step,
        "momentum_da_angstrom_per_fs": [momentum[0], momentum[1], momentum[2]],
        "total_mass_da": mass,
        "translation_kinetic_kj_mol": units::to(translational_energy, "kJ/mol").unwrap(),
        "total_kinetic_kj_mol": units::to(kinetic, "kJ/mol").unwrap(),
        "internal_kinetic_kj_mol": units::to(internal, "kJ/mol").unwrap(),
        "internal_temperature_681_dof_k": 2.0 * internal / (681.0 * K_BOLTZMANN)
    });
    let field = if reported_dof == 681 {
        "reported_temperature_681_dof_k"
    } else {
        "reported_temperature_684_dof_k"
    };
    record[field] = serde_json::json!(system.temperature());
    record
}

#[cfg(all(test, feature = "pme"))]
mod momentum_tests {
    use super::{momentum_record, remove_center_of_mass_velocity};
    use gumol_core::{DegreesOfFreedom, Molecule, Particle, System, Vector3D};

    #[test]
    fn translation_energy_and_internal_energy_are_mass_weighted() {
        let mut system = System::new();
        for (mass, velocity) in [(2.0, 3.0), (1.0, -3.0)] {
            let mut particle = Particle::new("H");
            particle.mass = mass;
            particle.velocity = Vector3D::new(velocity, 0.0, 0.0);
            system.add_molecule(Molecule::new(particle));
        }
        let first = momentum_record(&system, 7, 684);
        assert_eq!(first["step"], 7);
        assert_eq!(first["momentum_da_angstrom_per_fs"], serde_json::json!([3.0, 0.0, 0.0]));
        let translation = first["translation_kinetic_kj_mol"].as_f64().unwrap();
        let expected = gumol_core::units::to(1.5, "kJ/mol").unwrap();
        assert!((translation - expected).abs() < 1e-10);
        for velocity in system.particles_mut().velocity {
            velocity[0] += 2.0;
        }
        let shifted = momentum_record(&system, 8, 684);
        assert_eq!(shifted["momentum_da_angstrom_per_fs"], serde_json::json!([9.0, 0.0, 0.0]));
        let a = first["internal_kinetic_kj_mol"].as_f64().unwrap();
        let b = shifted["internal_kinetic_kj_mol"].as_f64().unwrap();
        assert!((a - b).abs() < 1e-8);
    }

    #[test]
    fn reports_the_selected_water_degrees_and_removes_bulk_kinetic_energy() {
        let mut system = System::new();
        for _ in 0..342 {
            let mut particle = Particle::new("H");
            particle.mass = 1.0;
            particle.velocity = Vector3D::new(1.0, 0.0, 0.0);
            system.add_molecule(Molecule::new(particle));
        }
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(345);
        assert_eq!(system.degrees_of_freedom(), 681);
        let record = momentum_record(&system, 0, 681);
        assert_eq!(record["internal_kinetic_kj_mol"], 0.0);
        assert_eq!(record["internal_temperature_681_dof_k"], 0.0);
        assert!(record.get("reported_temperature_681_dof_k").is_some());
        assert!(record.get("reported_temperature_684_dof_k").is_none());
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(342);
        let record = momentum_record(&system, 0, 684);
        assert!(record.get("reported_temperature_684_dof_k").is_some());
        assert!(record.get("reported_temperature_681_dof_k").is_none());
    }

    #[test]
    fn mass_weighted_projection_removes_bulk_motion_without_changing_relative_velocities() {
        let mut system = System::new();
        for (mass, velocity) in [(2.0, [3.0, -1.0, 4.0]), (1.0, [-3.0, 2.0, 1.0])] {
            let mut particle = Particle::new("H");
            particle.mass = mass;
            particle.velocity = Vector3D::new(velocity[0], velocity[1], velocity[2]);
            system.add_molecule(Molecule::new(particle));
        }
        let relative = system.particles().velocity[0] - system.particles().velocity[1];
        remove_center_of_mass_velocity(&mut system);
        let particles = system.particles();
        let momentum =
            particles.mass[0] * particles.velocity[0] + particles.mass[1] * particles.velocity[1];
        assert!(momentum.norm() < 1e-12);
        assert!((particles.velocity[0] - particles.velocity[1] - relative).norm() < 1e-12);
    }
}

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::{units, DegreesOfFreedom};
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::{
        CSVRThermostat, ConstraintPolicy, ExperimentalMolecularMonteCarloBarostat,
        MolecularDynamics, MolecularVolumeCoupling, VelocityVerlet,
    };
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::{BoltzmannVelocities, InitVelocities, Propagator};
    use serde::Deserialize;
    use serde_json::json;
    use std::{
        env,
        fs::{self, OpenOptions},
        io::{BufWriter, Write},
        path::Path,
    };
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Settings {
        timestep_fs: f64,
        warmup_steps: u64,
        sample_steps: u64,
        sample_interval: u64,
        trial_interval: u64,
        volume_change_angstrom3: f64,
        temperature_k: f64,
        csvr_relaxation_fs: f64,
        velocity_seed: u64,
        thermostat_seed: u64,
        barostat_seed: u64,
        pme_spacing_angstrom: f64,
        lj_energy_shift: bool,
        gpu: bool,
    }
    let args: Vec<_> = env::args().collect();
    assert!(
        args.len() == 5 || (args.len() == 6 && ["--static", "--momentum", "--internal-dof-momentum", "--matched-com"].contains(&args[5].as_str())),
        "expected topology, coordinates, settings JSON, output directory and optional --static, --momentum, --internal-dof-momentum or --matched-com"
    );
    let matched_com = args.get(5).is_some_and(|arg| arg == "--matched-com");
    let internal_dof =
        matched_com || args.get(5).is_some_and(|arg| arg == "--internal-dof-momentum");
    let reported_dof = if internal_dof { 681 } else { 684 };
    let c: Settings = serde_json::from_str(&fs::read_to_string(&args[3]).unwrap()).unwrap();
    assert!([1.0, 2.0].contains(&c.timestep_fs));
    assert!(c.sample_steps > 0 && c.warmup_steps + c.sample_steps <= 1_000_000);
    assert!(
        c.sample_interval > 0
            && c.sample_steps.is_multiple_of(c.sample_interval)
            && c.warmup_steps.is_multiple_of(c.sample_interval)
    );
    assert!(
        c.velocity_seed != c.thermostat_seed
            && c.velocity_seed != c.barostat_seed
            && c.thermostat_seed != c.barostat_seed
    );
    let out = Path::new(&args[4]);
    let options = AmberOptions {
        cutoff: Some(7.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: c.pme_spacing_angstrom,
    };
    let mut system = read_amber_with_nonbonded_options(
        &fs::read_to_string(&args[1]).unwrap(),
        &fs::read_to_string(&args[2]).unwrap(),
        &options,
        &AmberNonbondedOptions {
            pme_order: 6,
            lj_energy_shift: c.lj_energy_shift,
            dispersion_correction: false,
        },
    )
    .unwrap();
    assert_eq!(system.size(), 342);
    assert_eq!(system.molecules().count(), 114);
    system.simulated_degrees_of_freedom =
        DegreesOfFreedom::Frozen(if internal_dof { 345 } else { 342 });
    assert_eq!(system.degrees_of_freedom(), reported_dof);
    let mut initial = BoltzmannVelocities::new(c.temperature_k);
    initial.seed(c.velocity_seed);
    initial.init(&mut system);
    system.enable_neighbor_list();
    #[cfg(not(feature = "gpu"))]
    assert!(!c.gpu, "GPU was required but not compiled");
    #[cfg(feature = "gpu")]
    let gpu_stats = if c.gpu {
        use gumol_gpu::{GpuAccelerator, GpuForceProvider};
        let mut accelerator = GpuAccelerator::new().expect("GPU required");
        let mut profile = accelerator.profile().clone();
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
    if args.get(5).is_some_and(|arg| arg == "--static") {
        let positions: Vec<[f64; 3]> = system
            .particles()
            .position
            .iter()
            .map(|p| std::array::from_fn(|i| p[i] / 10.0))
            .collect();
        let forces: Vec<[f64; 3]> = system
            .forces()
            .iter()
            .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
            .collect();
        let lengths: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
        let report = json!({"positions_nm":positions,"forces_kj_mol_nm":forces,"box_nm":lengths,
            "energy_kj_mol":units::to(system.potential_energy(),"kJ/mol").unwrap()});
        let mut file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(out.join("capture.json"))
            .unwrap();
        writeln!(file, "{report}").unwrap();
        file.sync_all().unwrap();
        return;
    }
    let mut md = MolecularDynamics::from_integrator(Box::new(
        VelocityVerlet::new(c.timestep_fs).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
    ));
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(
        c.temperature_k,
        c.csvr_relaxation_fs / c.timestep_fs,
        c.thermostat_seed,
    )));
    md.set_experimental_molecular_barostat(
        ExperimentalMolecularMonteCarloBarostat::new(
            c.temperature_k,
            units::from(1.0, "bar").unwrap(),
            c.volume_change_angstrom3,
            c.trial_interval,
            MolecularVolumeCoupling::Isotropic,
            c.barostat_seed,
        )
        .unwrap(),
    )
    .unwrap();
    md.setup(&mut system);
    assert_eq!(system.degrees_of_freedom(), reported_dof);
    if matched_com {
        remove_center_of_mass_velocity(&mut system);
    }
    let factor = (c.temperature_k / system.temperature()).sqrt();
    for velocity in system.particles_mut().velocity {
        *velocity *= factor;
    }
    let mut momentum = if internal_dof || args.get(5).is_some_and(|arg| arg == "--momentum") {
        let mut file = BufWriter::new(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(out.join("momentum.jsonl"))
                .unwrap(),
        );
        writeln!(file, "{}", momentum_record(&system, 0, reported_dof)).unwrap();
        Some(file)
    } else {
        None
    };
    let mut history = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
    history.setup(&system);
    let mut samples = BufWriter::new(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(out.join("samples.jsonl"))
            .unwrap(),
    );
    let mut checkpoints = Vec::new();
    let (mut trials, mut accepted, mut count) = (0_u64, 0_u64, 0_u64);
    let total = c.warmup_steps + c.sample_steps;
    let started = std::time::Instant::now();
    let checkpoint_interval = (total / 5).max(1);
    for step in 1..=total {
        system.step = step;
        md.propagate(&mut system);
        if matched_com {
            remove_center_of_mass_velocity(&mut system);
        }
        history.write(&system);
        if step.is_multiple_of(c.sample_interval) {
            if let Some(file) = momentum.as_mut() {
                writeln!(file, "{}", momentum_record(&system, step, reported_dof)).unwrap();
            }
        }
        if let Some(trial) = md.molecular_volume_trial() {
            trials += 1;
            accepted += u64::from(trial.accepted);
        }
        if step > c.warmup_steps && (step - c.warmup_steps).is_multiple_of(c.sample_interval) {
            let row = json!({"step": step, "time_ps": step as f64*c.timestep_fs/1000.0,
                "temperature_k": system.temperature(), "kinetic_kj_mol": units::to(system.kinetic_energy(),"kJ/mol").unwrap(),
                "potential_kj_mol": units::to(system.potential_energy(),"kJ/mol").unwrap(), "volume_nm3": system.volume()/1000.0});
            writeln!(samples, "{row}").unwrap();
            count += 1;
        }
        if step.is_multiple_of(checkpoint_interval) {
            let positions: Vec<[f64; 3]> = system
                .particles()
                .position
                .iter()
                .map(|p| std::array::from_fn(|i| p[i] / 10.0))
                .collect();
            let forces: Vec<[f64; 3]> = system
                .forces()
                .iter()
                .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
                .collect();
            let lengths: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
            checkpoints.push(json!({"step":step,"positions_nm":positions,"forces_kj_mol_nm":forces,"box_nm":lengths,
                "energy_kj_mol":units::to(system.potential_energy(),"kJ/mol").unwrap()}));
        }
    }
    history.finish(&system);
    samples.flush().unwrap();
    samples.get_ref().sync_all().unwrap();
    if let Some(file) = momentum.as_mut() {
        file.flush().unwrap();
        file.get_ref().sync_all().unwrap();
    }
    #[cfg(feature = "gpu")]
    let device = gpu_stats.map(|s| json!({"pair":s.snapshot(),"coulomb":s.coulomb_snapshot(),"minimum_atoms_override":342}));
    #[cfg(not(feature = "gpu"))]
    let device: Option<serde_json::Value> = None;
    let report = json!({"schema_version":1,"completed_steps":total,"samples":count,"trial_count":trials,"accepted_trials":accepted,
        "degrees_of_freedom":reported_dof,"checkpoint_count":checkpoints.len(),"device":device,"checkpoints":checkpoints,
        "momentum_projection":if matched_com {"mass-weighted-after-each-step"} else {"not-applied-after-each-step"},
        "integration_loop_wall_seconds":started.elapsed().as_secs_f64()});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file, "{report}").unwrap();
    file.sync_all().unwrap();
}
