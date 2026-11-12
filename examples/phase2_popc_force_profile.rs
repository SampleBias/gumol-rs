// Gumol — BSD license
//! Short fixed-state force-component timings for POPC, not dynamics throughput.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::sys::compute::Forces;
    use gumol_core::{units, UnitCell, Vector3D};
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::ConstraintMonitor;
    use serde_json::{json, Value};
    use std::{env, fs, fs::OpenOptions, hint::black_box, io::Write, path::Path, time::Instant};

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 5, "expected topology coordinates pressure-capture output-directory");
    let output = Path::new(&args[4]);
    let capture: Value = serde_json::from_str(&fs::read_to_string(&args[3]).unwrap()).unwrap();
    let q: Vec<[f64; 3]> = serde_json::from_value(capture["positions_nm"].clone()).unwrap();
    let v: Vec<[f64; 3]> = serde_json::from_value(capture["velocities_nm_ps"].clone()).unwrap();
    let expected: Vec<[f64; 3]> =
        serde_json::from_value(capture["forces_kj_mol_nm"].clone()).unwrap();
    let cell: [f64; 3] = serde_json::from_value(capture["box_nm"].clone()).unwrap();
    let expected_energy = capture["energy_kj_mol"].as_f64().unwrap();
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
    assert_eq!(q.len(), system.size());
    assert_eq!(v.len(), system.size());
    assert_eq!(expected.len(), system.size());
    assert!(q.iter().chain(&v).chain(&expected).flatten().all(|x| x.is_finite()));
    assert!(cell.iter().all(|x| x.is_finite() && *x > 2.0));
    system.cell = UnitCell::ortho(cell[0] * 10.0, cell[1] * 10.0, cell[2] * 10.0);
    for (i, position) in system.particles_mut().position.iter_mut().enumerate() {
        *position = Vector3D::new(q[i][0] * 10.0, q[i][1] * 10.0, q[i][2] * 10.0);
    }
    for (i, velocity) in system.particles_mut().velocity.iter_mut().enumerate() {
        *velocity = Vector3D::new(v[i][0] / 100.0, v[i][1] / 100.0, v[i][2] / 100.0);
    }
    system.enable_neighbor_list();
    system.update_neighbor_list();
    let pairs = system.neighbor_list().expect("neighbor list enabled").pairs_slice().len();
    let monitor = ConstraintMonitor::hydrogen_bonds(&system).unwrap();
    let mut full = Vec::new();
    system.forces_into(&mut full);
    let mut samples = Vec::new();
    for iteration in 1..=3 {
        let started = Instant::now();
        system.forces_into(&mut full);
        let full_seconds = started.elapsed().as_secs_f64();
        let mut non_coulomb = Vec::new();
        let started = Instant::now();
        Forces.compute_without_coulomb(&system, &mut non_coulomb);
        let non_coulomb_seconds = started.elapsed().as_secs_f64();
        let mut coulomb = vec![Vector3D::zero(); system.size()];
        let started = Instant::now();
        system.coulomb_potential().expect("PME required").forces(&system, &mut coulomb);
        let coulomb_seconds = started.elapsed().as_secs_f64();
        let mut reciprocal = vec![Vector3D::zero(); system.size()];
        let started = Instant::now();
        system
            .coulomb_potential()
            .expect("PME required")
            .add_reciprocal_forces(&system, &mut reciprocal);
        let reciprocal_seconds = started.elapsed().as_secs_f64();
        let started = Instant::now();
        let energy = units::to(black_box(system.potential_energy()), "kJ/mol").unwrap();
        let energy_seconds = started.elapsed().as_secs_f64();
        let started = Instant::now();
        let geometry = monitor.inspect(&system).unwrap();
        let geometry_seconds = started.elapsed().as_secs_f64();
        assert!(energy.is_finite() && (energy - expected_energy).abs() <= 0.01);
        assert_eq!(geometry.distances, 25856);
        assert!(geometry.maximum_relative_error <= 1e-4);
        let mut captured_error = 0.0_f64;
        let mut sum_error = 0.0_f64;
        for i in 0..system.size() {
            for axis in 0..3 {
                let actual = units::to(full[i][axis], "kJ/mol/nm").unwrap();
                let recombined =
                    units::to(non_coulomb[i][axis] + coulomb[i][axis], "kJ/mol/nm").unwrap();
                assert!(
                    actual.is_finite() && recombined.is_finite() && reciprocal[i][axis].is_finite()
                );
                captured_error = captured_error.max((actual - expected[i][axis]).abs());
                sum_error = sum_error.max((actual - recombined).abs());
            }
        }
        assert!(captured_error <= 1e-5 && sum_error <= 1e-5);
        samples.push(json!({"iteration":iteration,"full_force_seconds":full_seconds,
            "non_coulomb_force_seconds":non_coulomb_seconds,"full_coulomb_force_seconds":coulomb_seconds,
            "reciprocal_force_seconds":reciprocal_seconds,"potential_energy_seconds":energy_seconds,
            "constraint_inspection_seconds":geometry_seconds,"max_captured_force_error_kj_mol_nm":captured_error,
            "max_component_sum_error_kj_mol_nm":sum_error,"energy_error_kj_mol":(energy-expected_energy).abs(),
            "maximum_relative_constraint_error":geometry.maximum_relative_error}));
    }
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output.join("capture.json"))
        .unwrap();
    writeln!(file, "{}", json!({"schema_version":1,"atoms":system.size(),"neighbor_pairs":pairs,
        "warmup_full_force_calls":1,"samples":samples,"scope":"Fixed-state CPU component calls; not moving-trajectory or GPU throughput."})).unwrap();
    file.sync_all().unwrap();
}
