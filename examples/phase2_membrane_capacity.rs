// Gumol — BSD license
//! Bounded full membrane capacity measurements. These do not accept an ensemble.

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
        CSVRThermostat, ConstraintMonitor, ConstraintPolicy, MolecularDynamics, VelocityVerlet,
    };
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::{BoltzmannVelocities, InitVelocities, Propagator};
    use serde_json::json;
    use std::{env, fs, fs::OpenOptions, io::Write, path::Path, time::Instant};
    let args: Vec<_> = env::args().collect();
    assert!(
        args.len() == 5 || (args.len() == 6 && args[5] == "--gpu"),
        "expected topology coordinates output-directory steps[0, 10, or 100] [--gpu]"
    );
    let steps: u64 = args[4].parse().unwrap();
    assert!([0, 10, 100].contains(&steps));
    let gpu = args.len() == 6;
    let out = Path::new(&args[3]);
    let start = Instant::now();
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
    assert!([32512, 30976].contains(&system.size()));
    let import_seconds = start.elapsed().as_secs_f64();
    system.enable_neighbor_list();
    #[cfg(not(feature = "gpu"))]
    assert!(!gpu, "GPU required but not compiled");
    #[cfg(feature = "gpu")]
    let device = if gpu {
        use gumol_gpu::{GpuAccelerator, GpuForceProvider};
        let provider = std::sync::Arc::new(
            GpuForceProvider::new(GpuAccelerator::new().expect("GPU required"))
                .with_strict_mode(true),
        );
        let stats = provider.stats();
        system.set_force_provider(provider);
        Some(stats)
    } else {
        None
    };
    // First evaluation includes neighbor-list initialization and GPU compilation.
    let start = Instant::now();
    let initial_forces = system.forces();
    assert!(initial_forces.iter().all(|f| f.iter().all(|x| x.is_finite())));
    let first_force_seconds = start.elapsed().as_secs_f64();
    let mut force_seconds = Vec::new();
    for _ in 0..5 {
        let start = Instant::now();
        let forces = system.forces();
        assert!(forces.iter().all(|f| f.iter().all(|x| x.is_finite())));
        force_seconds.push(start.elapsed().as_secs_f64());
    }
    let mut step_seconds = Vec::new();
    let mut md = MolecularDynamics::from_integrator(Box::new(
        VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
    ));
    let mut constraints = 0;
    if steps > 0 {
        let monitor = ConstraintMonitor::hydrogen_bonds(&system).unwrap();
        constraints = monitor.targets().len();
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(constraints);
        let mut initial = BoltzmannVelocities::new(303.15);
        initial.seed(20261151);
        initial.init(&mut system);
        md.set_thermostat(Box::new(CSVRThermostat::with_seed(303.15, 100.0, 20261152)));
        md.setup(&mut system);
        let factor = (303.15 / system.temperature()).sqrt();
        for v in system.particles_mut().velocity {
            *v *= factor;
        }
        let mut output = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
        output.setup(&system);
        for step in 1..=steps {
            system.step = step;
            let start = Instant::now();
            md.propagate(&mut system);
            output.write(&system);
            step_seconds.push(start.elapsed().as_secs_f64());
        }
        output.finish(&system);
    }
    let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
    assert!(energy.is_finite());
    let forces: Vec<[f64; 3]> = system
        .forces()
        .iter()
        .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
        .collect();
    let positions: Vec<[f64; 3]> = system
        .particles()
        .position
        .iter()
        .map(|q| std::array::from_fn(|i| q[i] / 10.0))
        .collect();
    #[cfg(feature = "gpu")]
    let counters = device.map(|s| json!({"pair":s.snapshot(),"coulomb":s.coulomb_snapshot()}));
    #[cfg(not(feature = "gpu"))]
    let counters: Option<serde_json::Value> = None;
    let result = json!({"schema_version":1,"status":"capacity_measurement_only", "atoms":system.size(),"steps":steps,"constraints":constraints,
        "import_seconds":import_seconds,"first_force_seconds":first_force_seconds,"force_seconds":force_seconds,"step_seconds":step_seconds,
        "energy_kj_mol":energy,"forces_kj_mol_nm":forces,"positions_nm":positions,"box_nm":std::array::from_fn::<_,3,_>(|i| system.cell.lengths()[i]/10.0),"device":counters,
        "limitations":"No barostat, equilibration or physical membrane acceptance; bounded steps at 1 fs only when preparation screens pass"});
    let mut file = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file, "{result}").unwrap();
    file.sync_all().unwrap();
}
