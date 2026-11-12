// Gumol — BSD license
//! Repeated bounded POPC/WALP pressure-coupled timing.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::{units, DegreesOfFreedom, UnitCell, Vector3D};
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::{
        CSVRThermostat, ConstraintMonitor, ConstraintPolicy,
        ExperimentalMolecularMonteCarloBarostat, MolecularDynamics, MolecularVolumeCoupling,
        VelocityVerlet,
    };
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::Propagator;
    use serde_json::{json, Value};
    use std::{env, fs, fs::OpenOptions, io::Write, path::Path};

    let args: Vec<_> = env::args().collect();
    assert_eq!(
        args.len(),
        6,
        "expected topology coordinates saved-frame expected-step output-directory"
    );
    let expected_step: u64 = args[4].parse().unwrap();
    assert!([1000, 2010].contains(&expected_step));
    let out = Path::new(&args[5]);
    let interval = 4;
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
    let frame: Value = serde_json::from_str(&fs::read_to_string(&args[3]).unwrap()).unwrap();
    assert_eq!(frame["kind"], "geometry-frame-not-restart");
    assert_eq!(frame["step"], expected_step);
    let q: Vec<[f64; 3]> = serde_json::from_value(frame["positions_nm"].clone()).unwrap();
    let v: Vec<[f64; 3]> = serde_json::from_value(frame["velocities_nm_ps"].clone()).unwrap();
    let cell: [f64; 3] = serde_json::from_value(frame["box_nm"].clone()).unwrap();
    assert_eq!(q.len(), system.size());
    assert_eq!(v.len(), system.size());
    assert!(q.iter().chain(&v).flatten().all(|x| x.is_finite()));
    assert!(cell.iter().all(|x| x.is_finite() && *x > 2.0));
    system.cell = UnitCell::ortho(cell[0] * 10.0, cell[1] * 10.0, cell[2] * 10.0);
    for (i, position) in system.particles_mut().position.iter_mut().enumerate() {
        *position = Vector3D::new(q[i][0] * 10.0, q[i][1] * 10.0, q[i][2] * 10.0);
    }
    for (i, velocity) in system.particles_mut().velocity.iter_mut().enumerate() {
        *velocity = Vector3D::new(v[i][0] / 100.0, v[i][1] / 100.0, v[i][2] / 100.0);
    }
    let count = ConstraintMonitor::hydrogen_bonds(&system).unwrap().targets().len();
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(count);
    system.enable_neighbor_list();
    let mut md = MolecularDynamics::from_integrator(Box::new(
        VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
    ));
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(303.15, 100.0, 20261202)));
    md.set_experimental_molecular_barostat(
        ExperimentalMolecularMonteCarloBarostat::new(
            303.15,
            units::from(1.0, "bar").unwrap(),
            100.0,
            interval,
            MolecularVolumeCoupling::SemiIsotropic,
            20261111,
        )
        .unwrap(),
    )
    .unwrap();
    md.setup(&mut system);
    let mut history = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
    history.setup(&system);
    let mut trials = 0;
    let mut accepted = 0;
    let mut samples = Vec::new();
    let started = std::time::Instant::now();
    let mut durations = Vec::new();
    let mut decisions = Vec::new();
    for step in 1..=8 {
        system.step = step;
        let step_started = std::time::Instant::now();
        md.propagate(&mut system);
        history.write(&system);
        if let Some(trial) = md.molecular_volume_trial() {
            trials += 1;
            accepted += u64::from(trial.accepted);
            decisions.push(trial.accepted);
        }
        let temperature = system.temperature();
        assert!(temperature.is_finite() && temperature > 0.0 && temperature < 1000.0);
        if step == 8 {
            let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
            assert!(energy.is_finite());
            samples.push(json!({"step":step,"temperature_k":temperature,"potential_kj_mol":energy,
                                "volume_nm3":system.volume()/1000.0}));
        }
        durations.push(step_started.elapsed().as_secs_f64());
    }
    history.finish(&system);
    let elapsed = started.elapsed().as_secs_f64();
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file, "{}", json!({"schema_version":1,"atoms":system.size(),"molecules":system.molecules().count(),
        "constraints":count,"completed_steps":8,"trial_interval":interval,"trial_count":trials,
        "accepted_trials":accepted,"decisions":decisions,"step_seconds":durations,"loop_wall_seconds":elapsed,"samples":samples,
        "scope":"Bounded paired CPU timing from a saved frame; not production throughput or equilibrium."})).unwrap();
    file.sync_all().unwrap();
}
