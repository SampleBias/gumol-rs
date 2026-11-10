// Gumol — BSD license
//! A short, fixed-cell membrane engineering pilot; not an equilibration run.

#[cfg(not(all(feature = "pme", feature = "gpu")))]
fn main() {
    panic!("this pilot requires the pme and gpu features");
}

#[cfg(all(feature = "pme", feature = "gpu"))]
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
    use std::{
        env, fs,
        fs::OpenOptions,
        io::{BufWriter, Write},
        path::Path,
        time::Instant,
    };

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 4, "expected topology coordinates output-directory");
    let out = Path::new(&args[3]);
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
    let constraints = ConstraintMonitor::hydrogen_bonds(&system).unwrap().targets().len();
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(constraints);
    let mut initial = BoltzmannVelocities::new(303.15);
    initial.seed(20261151);
    initial.init(&mut system);
    system.enable_neighbor_list();
    let device = {
        use gumol_gpu::{GpuAccelerator, GpuForceProvider};
        let provider = std::sync::Arc::new(
            GpuForceProvider::new(GpuAccelerator::new().expect("GPU required"))
                .with_strict_mode(true),
        );
        let stats = provider.stats();
        system.set_force_provider(provider);
        stats
    };
    let mut md = MolecularDynamics::from_integrator(Box::new(
        VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
    ));
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(303.15, 100.0, 20261152)));
    md.setup(&mut system);
    let factor = (303.15 / system.temperature()).sqrt();
    for v in system.particles_mut().velocity {
        *v *= factor;
    }
    let volume = system.volume();
    let mut history = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
    history.setup(&system);
    let mut samples = BufWriter::new(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(out.join("samples.jsonl"))
            .unwrap(),
    );
    let started = Instant::now();
    for step in 1..=1000 {
        system.step = step;
        let start = Instant::now();
        md.propagate(&mut system);
        history.write(&system);
        let step_seconds = start.elapsed().as_secs_f64();
        let temperature = system.temperature();
        assert!(temperature.is_finite() && temperature > 0.0 && temperature < 1000.0);
        assert_eq!(system.volume(), volume, "NVT cell changed");
        if step % 10 == 0 {
            let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
            assert!(energy.is_finite());
            writeln!(samples, "{}", json!({
                "step":step, "time_ps":step as f64/1000.0, "temperature_k":temperature,
                "potential_kj_mol":energy, "kinetic_kj_mol":units::to(system.kinetic_energy(),"kJ/mol").unwrap(),
                "volume_nm3":volume/1000.0, "step_seconds":step_seconds,
                "elapsed_seconds":started.elapsed().as_secs_f64()
            })).unwrap();
            samples.flush().unwrap();
        }
        if step % 250 == 0 {
            let q: Vec<[f64; 3]> = system
                .particles()
                .position
                .iter()
                .map(|q| std::array::from_fn(|i| q[i] / 10.0))
                .collect();
            let v: Vec<[f64; 3]> = system
                .particles()
                .velocity
                .iter()
                .map(|v| std::array::from_fn(|i| v[i] * 100.0))
                .collect();
            let cell: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
            let mut file = OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(out.join(format!("state-{step}.json")))
                .unwrap();
            writeln!(
                file,
                "{}",
                json!({"schema_version":1, "kind":"geometry-frame-not-restart",
                "step":step, "positions_nm":q, "velocities_nm_ps":v, "box_nm":cell,
                "temperature_k":temperature})
            )
            .unwrap();
            file.sync_all().unwrap();
        }
    }
    history.finish(&system);
    samples.flush().unwrap();
    samples.get_ref().sync_all().unwrap();
    let counters = json!({"pair":device.snapshot(),"coulomb":device.coulomb_snapshot()});
    let report = json!({"schema_version":1, "completed_steps":1000, "atoms":system.size(),
        "constraints":constraints, "elapsed_seconds":started.elapsed().as_secs_f64(), "device":counters,
        "limitations":"1 ps fixed-cell NVT pilot; no pressure coupling, equilibration, physical benchmark or exact restart"});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file, "{report}").unwrap();
    file.sync_all().unwrap();
}
