// Gumol — BSD license
//! Bounded moving-state POPC profiling, not production or equilibration.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::{sys::compute::Forces, units, DegreesOfFreedom, UnitCell, Vector3D};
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
    use std::{env, fs, fs::OpenOptions, io::Write, path::Path, time::Instant};

    let args: Vec<_> = env::args().collect();
    assert_eq!(
        args.len(),
        6,
        "expected topology coordinates saved-frame expected-step output-directory"
    );
    let expected_step: u64 = args[4].parse().unwrap();
    assert_eq!(expected_step, 1000);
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
    assert_eq!(system.size(), 32512);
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
    for step in 1..=8 {
        system.step = step;
        let previous = system.particles().position.to_vec();
        let started_step = Instant::now();
        md.propagate(&mut system);
        let propagate_seconds = started_step.elapsed().as_secs_f64();
        let started_geometry = Instant::now();
        history.write(&system);
        let geometry_seconds = started_geometry.elapsed().as_secs_f64();
        if let Some(trial) = md.molecular_volume_trial() {
            trials += 1;
            accepted += u64::from(trial.accepted);
        }
        let temperature = system.temperature();
        assert!(temperature.is_finite() && temperature > 0.0 && temperature < 1000.0);
        let current = system.particles().position.to_vec();
        assert!(current.iter().zip(&previous).any(|(a, b)| (a - b).norm2() > 0.0));
        system.particles_mut().position.copy_from_slice(&previous);
        let mut previous_reciprocal = vec![Vector3D::zero(); system.size()];
        system
            .coulomb_potential()
            .unwrap()
            .add_reciprocal_forces(&system, &mut previous_reciprocal);
        system.particles_mut().position.copy_from_slice(&current);
        let mut reciprocal = vec![Vector3D::zero(); system.size()];
        let began = Instant::now();
        system
            .coulomb_potential()
            .unwrap()
            .add_reciprocal_forces(&system, &mut reciprocal);
        let reciprocal_seconds = began.elapsed().as_secs_f64();
        let mut coulomb = vec![Vector3D::zero(); system.size()];
        let began = Instant::now();
        system.coulomb_potential().unwrap().forces(&system, &mut coulomb);
        let coulomb_seconds = began.elapsed().as_secs_f64();
        let mut non_coulomb = Vec::new();
        let began = Instant::now();
        Forces.compute_without_coulomb(&system, &mut non_coulomb);
        let non_coulomb_seconds = began.elapsed().as_secs_f64();
        let mut full = Vec::new();
        system.forces_into(&mut full);
        let mut error = 0.0_f64;
        for i in 0..system.size() {
            for axis in 0..3 {
                let a = units::to(full[i][axis], "kJ/mol/nm").unwrap();
                let b = units::to(coulomb[i][axis] + non_coulomb[i][axis], "kJ/mol/nm").unwrap();
                assert!(a.is_finite() && b.is_finite() && reciprocal[i][axis].is_finite());
                error = error.max((a - b).abs());
            }
        }
        assert!(error <= 1e-5);
        samples.push(json!({"step":step,"temperature_k":temperature,
            "volume_nm3":system.volume()/1000.0,"propagate_seconds":propagate_seconds,
            "constraint_output_seconds":geometry_seconds,"cold_reciprocal_seconds":reciprocal_seconds,
            "coulomb_after_reciprocal_seconds":coulomb_seconds,"non_coulomb_seconds":non_coulomb_seconds,
            "force_component_sum_error_kj_mol_nm":error}));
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
        "accepted_trials":accepted,"loop_wall_seconds":elapsed,"samples":samples,
        "scope":"Eight real MD steps with separate component timing and cache invalidation on visited coordinates; not production throughput or equilibration."})).unwrap();
    file.sync_all().unwrap();
}
