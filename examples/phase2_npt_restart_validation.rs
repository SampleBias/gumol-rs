// Gumol — BSD license
//! Bounded full-membrane experimental checkpoint continuation.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::{units, System, UnitCell, Vector3D};
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::{
        CSVRThermostat, ConstraintMonitor, ConstraintPolicy,
        ExperimentalMolecularMonteCarloBarostat, MolecularDynamics, MolecularVolumeCoupling,
        VelocityVerlet,
    };
    use gumol_sim::output::Output;
    use gumol_sim::recovery::ExperimentalNptCheckpoint;
    use gumol_sim::Simulation;
    use serde_json::{json, Value};
    use std::{cell::RefCell, env, fs, fs::OpenOptions, io::Write, path::Path, rc::Rc};

    struct Saved(Rc<RefCell<Vec<Value>>>);
    impl Output for Saved {
        fn supports_experimental_npt_resume(&self) -> bool {
            true
        }
        fn write(&mut self, system: &System) {
            let geometry =
                ConstraintMonitor::hydrogen_bonds(system).unwrap().inspect(system).unwrap();
            assert!(geometry.maximum_relative_error <= geometry.tolerance);
            let q: Vec<[f64; 3]> = system
                .particles()
                .position
                .iter()
                .map(|p| std::array::from_fn(|i| p[i] / 10.0))
                .collect();
            let v: Vec<[f64; 3]> = system
                .particles()
                .velocity
                .iter()
                .map(|p| std::array::from_fn(|i| p[i] * 100.0))
                .collect();
            let cell = system.cell.lengths();
            self.0.borrow_mut().push(json!({"step":system.step,"positions_nm":q,"velocities_nm_ps":v,
                "box_nm":[cell[0]/10.0,cell[1]/10.0,cell[2]/10.0],
                "constraint_count":geometry.distances,"constraint_error":geometry.maximum_relative_error}));
        }
    }
    let args: Vec<_> = env::args().collect();
    assert!(
        args.len() == 8 || args.len() == 9,
        "topology coordinates frame expected-step output-directory input-digest bundle-digest [split-step]"
    );
    let split: usize = args.get(8).map_or(5, |value| value.parse().unwrap());
    assert!((1..8).contains(&split));
    let expected: u64 = args[4].parse().unwrap();
    assert!([1000, 2010].contains(&expected));
    let out = Path::new(&args[5]);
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
    assert_eq!(frame["step"], expected);
    let q: Vec<[f64; 3]> = serde_json::from_value(frame["positions_nm"].clone()).unwrap();
    let v: Vec<[f64; 3]> = serde_json::from_value(frame["velocities_nm_ps"].clone()).unwrap();
    let cell: [f64; 3] = serde_json::from_value(frame["box_nm"].clone()).unwrap();
    assert_eq!(q.len(), system.size());
    assert_eq!(v.len(), system.size());
    assert!(q.iter().chain(&v).flatten().all(|x| x.is_finite()));
    assert!(cell.iter().all(|x| x.is_finite() && *x > 2.0));
    system.cell = UnitCell::ortho(cell[0] * 10.0, cell[1] * 10.0, cell[2] * 10.0);
    for (i, p) in system.particles_mut().position.iter_mut().enumerate() {
        *p = Vector3D::new(q[i][0] * 10.0, q[i][1] * 10.0, q[i][2] * 10.0);
    }
    for (i, p) in system.particles_mut().velocity.iter_mut().enumerate() {
        *p = Vector3D::new(v[i][0] / 100.0, v[i][1] / 100.0, v[i][2] / 100.0);
    }
    system.enable_neighbor_list();
    let initial = system.clone();
    let make_integrator =
        || VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    let make_barostat = |seed| {
        ExperimentalMolecularMonteCarloBarostat::new(
            303.15,
            units::from(1.0, "bar").unwrap(),
            100.0,
            1,
            MolecularVolumeCoupling::SemiIsotropic,
            seed,
        )
        .unwrap()
    };
    let mut md = MolecularDynamics::from_integrator(Box::new(make_integrator()));
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(303.15, 100.0, 20261202)));
    md.set_experimental_molecular_barostat(make_barostat(20261111)).unwrap();
    let saved = Rc::new(RefCell::new(Vec::new()));
    let mut first = Simulation::new(Box::new(md));
    first.add_output(Box::new(Saved(saved.clone())));
    first.run(&mut system, split);
    assert_eq!(system.step, split as u64);
    let input = &args[6];
    let bundle = &args[7];
    let checkpoint = first.capture_experimental_npt_checkpoint(&system, input, bundle).unwrap();
    checkpoint.write_file_new(out.join("checkpoint.json")).unwrap();
    let checkpoint = ExperimentalNptCheckpoint::read_file(out.join("checkpoint.json")).unwrap();
    let (md, mut resumed) = MolecularDynamics::from_experimental_npt_checkpoint(
        &checkpoint,
        initial,
        make_integrator(),
        CSVRThermostat::with_seed(303.15, 100.0, 99),
        make_barostat(99),
        input,
        bundle,
    )
    .unwrap();
    let mut second = Simulation::new(Box::new(md));
    second.add_output(Box::new(Saved(saved.clone())));
    second.run(&mut resumed, 8 - split);
    assert_eq!(resumed.step, 8);
    let values = saved.borrow();
    assert_eq!(values.len(), 8);
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file,"{}",json!({"schema_version":1,"atoms":resumed.size(),"split_step":split,
        "completed_steps":8,"states":*values,"scope":"Eight-step restart validation; not equilibration or production."})).unwrap();
    file.sync_all().unwrap();
}
