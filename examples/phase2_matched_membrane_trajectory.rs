// Gumol — BSD license
//! Record a bounded pressure trajectory and the schedule for reference replay.

#[cfg(feature = "pme")]
struct RecordedThermostat {
    inner: gumol_sim::md::CSVRThermostat,
    scales: std::rc::Rc<std::cell::RefCell<Vec<f64>>>,
}

#[cfg(feature = "pme")]
impl gumol_sim::md::Thermostat for RecordedThermostat {
    fn canonical_temperature(&self) -> Option<f64> {
        gumol_sim::md::Thermostat::canonical_temperature(&self.inner)
    }

    fn apply(&mut self, system: &mut gumol_core::System) {
        let before = system.particles().velocity.to_vec();
        gumol_sim::md::Thermostat::apply(&mut self.inner, system);
        let after = system.particles().velocity;
        let mut dot = 0.0;
        let mut norm = 0.0;
        for (a, b) in before.iter().zip(after.iter()) {
            for axis in 0..3 {
                dot += a[axis] * b[axis];
                norm += a[axis] * a[axis];
            }
        }
        assert!(norm.is_finite() && norm > 0.0);
        let alpha = dot / norm;
        assert!(alpha.is_finite());
        for (a, b) in before.iter().zip(after.iter()) {
            for axis in 0..3 {
                assert!((b[axis] - alpha * a[axis]).abs() < 1e-12);
            }
        }
        self.scales.borrow_mut().push(alpha);
    }
}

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
    use std::{cell::RefCell, env, fs, fs::OpenOptions, io::Write, path::Path, rc::Rc};

    let args: Vec<_> = env::args().collect();
    assert_eq!(
        args.len(),
        6,
        "expected topology coordinates saved-frame expected-step output-directory"
    );
    let expected_step: u64 = args[4].parse().unwrap();
    assert!([1000, 2010].contains(&expected_step));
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
    let scales = Rc::new(RefCell::new(Vec::new()));
    md.set_thermostat(Box::new(RecordedThermostat {
        inner: CSVRThermostat::with_seed(303.15, 100.0, 20261202),
        scales: scales.clone(),
    }));
    md.set_experimental_molecular_barostat(
        ExperimentalMolecularMonteCarloBarostat::new(
            303.15,
            units::from(1.0, "bar").unwrap(),
            100.0,
            1,
            MolecularVolumeCoupling::SemiIsotropic,
            20261111,
        )
        .unwrap(),
    )
    .unwrap();
    md.setup(&mut system);
    let snapshot = |system: &gumol_core::System| {
        let positions: Vec<[f64; 3]> = system
            .particles()
            .position
            .iter()
            .map(|q| std::array::from_fn(|i| q[i] / 10.0))
            .collect();
        let velocities: Vec<[f64; 3]> = system
            .particles()
            .velocity
            .iter()
            .map(|v| std::array::from_fn(|i| v[i] * 100.0))
            .collect();
        let cell: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
        json!({"positions_nm":positions,"velocities_nm_ps":velocities,"box_nm":cell,
               "temperature_k":system.temperature()})
    };
    let initial = snapshot(&system);
    let initial_forces: Vec<[f64; 3]> = system
        .forces()
        .iter()
        .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
        .collect();
    let mut history = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
    history.setup(&system);
    let mut trials = Vec::new();
    for step in 1..=8 {
        system.step = step;
        md.propagate(&mut system);
        history.write(&system);
        let trial = md.molecular_volume_trial().expect("one scheduled trial per step");
        let temperature = system.temperature();
        assert!(temperature.is_finite() && temperature > 0.0 && temperature < 1000.0);
        let alpha = *scales.borrow().last().expect("thermostat multiplier");
        trials.push(json!({"step":step,"accepted":trial.accepted,"old_volume_nm3":trial.old_volume/1000.0,
            "proposed_volume_nm3":trial.proposed_volume/1000.0,"scale":trial.length_scale,"uniform":trial.acceptance_uniform,
            "energy_change_kj_mol":units::to(trial.energy_change.expect("valid trial"),"kJ/mol").unwrap(),"cost":trial.cost.expect("finite cost"),
            "thermostat_multiplier":alpha,"state":snapshot(&system)}));
    }
    history.finish(&system);
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file, "{}", json!({"schema_version":1,"atoms":system.size(),"molecules":system.molecules().count(),
        "constraints":count,"completed_steps":8,"initial":initial,"initial_forces_kj_mol_nm":initial_forces,"trials":trials,
        "scope":"Pressure trajectory and recorded stochastic schedule; thermostat multipliers are native-derived, not independent random draws."})).unwrap();
    file.sync_all().unwrap();
}
