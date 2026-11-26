// Gumol — BSD license
//! Saved-state molecular pressure diagnostic; not ensemble validation.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::{units, UnitCell, Vector3D};
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::{ConstraintMonitor, ExperimentalSynchronizedBarostat};
    use serde::Deserialize;
    use serde_json::json;
    use std::{env, fs};

    let args: Vec<_> = env::args().collect();
    assert!(
        args.len() >= 3 && args.len() <= 7,
        "expected topology coordinates [state-json] [--no-dispersion] [--state-step=N] [--expect-atoms=N]"
    );
    let mut state = None;
    let mut dispersion = true;
    let mut expected_step = None;
    let mut expected_atoms = None;
    for arg in &args[3..] {
        if arg == "--no-dispersion" {
            assert!(dispersion, "duplicate --no-dispersion");
            dispersion = false;
        } else if let Some(value) = arg.strip_prefix("--state-step=") {
            assert!(
                expected_step.replace(value.parse::<u64>().unwrap()).is_none(),
                "duplicate --state-step"
            );
        } else if let Some(value) = arg.strip_prefix("--expect-atoms=") {
            assert!(
                expected_atoms.replace(value.parse::<usize>().unwrap()).is_none(),
                "duplicate --expect-atoms"
            );
        } else {
            assert!(state.replace(arg).is_none(), "multiple state files");
        }
    }
    assert!(state.is_some() || expected_step.is_none(), "--state-step requires a state file");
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
            dispersion_correction: dispersion,
            lj_energy_shift: false,
        },
    )
    .unwrap();
    assert!(
        expected_atoms
            .map_or_else(|| [32512, 30976].contains(&system.size()), |n| n == system.size()),
        "unexpected membrane atom count"
    );
    if let Some(state) = state {
        #[derive(Deserialize)]
        struct Frame {
            kind: String,
            step: u64,
            positions_nm: Vec<[f64; 3]>,
            velocities_nm_ps: Vec<[f64; 3]>,
            box_nm: [f64; 3],
        }
        let frame: Frame = serde_json::from_slice(&fs::read(state).unwrap()).unwrap();
        assert_eq!(frame.kind, "geometry-frame-not-restart");
        assert_eq!(frame.step, expected_step.unwrap_or(2000));
        let (q, v, cell) = (frame.positions_nm, frame.velocities_nm_ps, frame.box_nm);
        assert_eq!(q.len(), system.size());
        assert_eq!(v.len(), system.size());
        assert!(cell.iter().all(|x| x.is_finite() && *x > 2.0));
        assert!(q.iter().chain(&v).flatten().all(|x| x.is_finite()));
        system.cell = UnitCell::ortho(cell[0] * 10.0, cell[1] * 10.0, cell[2] * 10.0);
        for (i, position) in system.particles_mut().position.iter_mut().enumerate() {
            *position = Vector3D::new(q[i][0] * 10.0, q[i][1] * 10.0, q[i][2] * 10.0);
        }
        for (i, velocity) in system.particles_mut().velocity.iter_mut().enumerate() {
            *velocity = Vector3D::new(v[i][0] / 100.0, v[i][1] / 100.0, v[i][2] / 100.0);
        }
    }
    system.enable_neighbor_list();
    let mut diagnostic = ExperimentalSynchronizedBarostat::new(
        0.1,
        20000.0,
        units::from(4.5e-5, "bar^-1").unwrap(),
        units::from(1.0, "bar").unwrap(),
        units::from(1.0, "bar").unwrap(),
    )
    .unwrap()
    .with_molecular_scaling()
    .with_saved_constraint_monitor();
    diagnostic.setup(&mut system).unwrap();
    let monitor = ConstraintMonitor::hydrogen_bonds(&system).unwrap();
    let initial_geometry = monitor.inspect(&system).unwrap();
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
    let forces: Vec<[f64; 3]> = system
        .forces()
        .iter()
        .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
        .collect();
    let cell: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
    let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
    let trace = diagnostic.step(&mut system).unwrap();
    let pressure: [f64; 3] =
        std::array::from_fn(|i| units::to(trace.pressure[i][i], "bar").unwrap());
    let geometry = monitor.inspect(&system).unwrap();
    assert!(pressure.iter().all(|x| x.is_finite()));
    println!(
        "{}",
        json!({"schema_version":1,"atoms":system.size(),"molecules":system.molecules().count(),
        "positions_nm":q,"velocities_nm_ps":v,"forces_kj_mol_nm":forces,"box_nm":cell,
        "energy_kj_mol":energy,"pressure_bar":pressure,"constraints":geometry.distances,"dispersion_correction":dispersion,
        "initial_geometry_error":initial_geometry.maximum_relative_error,"post_step_geometry_error":geometry.maximum_relative_error,
        "scope":"Pressure at saved setup state after the documented half-kick/velocity projection. One diagnostic step only; no thermostat, NPT ensemble or production pressure acceptance."})
    );
}
