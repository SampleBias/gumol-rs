// Gumol — BSD license
//! Stream bounded ensemble diagnostics from an explicit JSON configuration.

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
        args.len() == 5 || (args.len() == 6 && args[5] == "--static"),
        "expected topology, coordinates, settings JSON, output directory and optional --static"
    );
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
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(342);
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
    if args.len() == 6 {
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
    let factor = (c.temperature_k / system.temperature()).sqrt();
    for velocity in system.particles_mut().velocity {
        *velocity *= factor;
    }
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
    let checkpoint_interval = (total / 5).max(1);
    for step in 1..=total {
        system.step = step;
        md.propagate(&mut system);
        history.write(&system);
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
    #[cfg(feature = "gpu")]
    let device = gpu_stats.map(|s| json!({"pair":s.snapshot(),"coulomb":s.coulomb_snapshot(),"minimum_atoms_override":342}));
    #[cfg(not(feature = "gpu"))]
    let device: Option<serde_json::Value> = None;
    let report = json!({"schema_version":1,"completed_steps":total,"samples":count,"trial_count":trials,"accepted_trials":accepted,
        "degrees_of_freedom":684,"checkpoint_count":checkpoints.len(),"device":device,"checkpoints":checkpoints});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file, "{report}").unwrap();
    file.sync_all().unwrap();
}
