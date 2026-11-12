// Gumol — BSD license
//! Create a fresh bounded WALP/POPC geometry from a saved non-restart frame.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::{DegreesOfFreedom, UnitCell, Vector3D};
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::{ConstraintMonitor, ConstraintPolicy, Integrator, VelocityVerlet};
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use serde_json::{json, Value};
    use std::{env, fs, fs::OpenOptions, io::Write, path::Path};

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 5, "expected topology coordinates saved-frame output-directory");
    let out = Path::new(&args[4]);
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
    assert_eq!(system.size(), 30976);
    let frame: Value = serde_json::from_str(&fs::read_to_string(&args[3]).unwrap()).unwrap();
    assert_eq!(frame["kind"], "geometry-frame-not-restart");
    assert_eq!(frame["step"], 2000);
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
    let mut integrator =
        VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    integrator.setup(&mut system);
    system.step = 2000;
    let mut history = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
    history.setup(&system);
    for _ in 0..10 {
        integrator.integrate(&mut system);
        system.step += 1;
        history.write(&system);
    }
    history.finish(&system);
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
        .open(out.join("state-2010.json"))
        .unwrap();
    writeln!(file, "{}", json!({"schema_version":1,"kind":"geometry-frame-not-restart", "step":2010,
        "positions_nm":q,"velocities_nm_ps":v,"box_nm":cell,"temperature_k":system.temperature(),
        "scope":"Ten new constrained 1 fs NVE steps from a saved heating frame after integrator setup; not an exact restart or equilibrated state."})).unwrap();
    file.sync_all().unwrap();
}
