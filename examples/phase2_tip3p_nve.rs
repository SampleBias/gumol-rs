// Gumol — BSD license
//! Fixed-cell constrained TIP3P energy diagnostic; not production.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    use gumol_core::{units, DegreesOfFreedom, Ewald};
    use gumol_input::{read_amber_with_pme_order, AmberCoulomb, AmberOptions};
    use gumol_sim::md::{ConstraintPolicy, Integrator, VelocityVerlet};
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::{BoltzmannVelocities, InitVelocities};
    use serde_json::{json, Value};
    use std::{env, fs};

    let args: Vec<_> = env::args().collect();
    assert!(
        args.len() == 4 || args.len() == 5,
        "expected topology, coordinates, timestep and optional constraint-history path"
    );
    let dt: f64 = args[3].parse().expect("timestep");
    assert!(dt == 1.0 || dt == 2.0);
    let options = AmberOptions {
        cutoff: Some(7.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: 0.2,
        ..AmberOptions::default()
    };
    let mut system = read_amber_with_pme_order(
        &fs::read_to_string(&args[1]).unwrap(),
        &fs::read_to_string(&args[2]).unwrap(),
        &options,
        6,
    )
    .expect("Amber import");
    assert_eq!(system.size(), 342);
    assert_eq!(system.molecules().count(), 114);
    let alpha_per_nm = Ewald::with_accuracy(7.0, 1e-9, &system).alpha * 10.0;
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(342);
    let mut velocities = BoltzmannVelocities::new(303.15);
    velocities.seed(20261110);
    velocities.init(&mut system);
    system.enable_neighbor_list();
    let mut integrator =
        VelocityVerlet::new(dt).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    integrator.setup(&mut system);
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 342);
    let temperature = system.temperature();
    assert!(temperature.is_finite() && temperature > 0.0);
    let factor = (303.15 / temperature).sqrt();
    for velocity in system.particles_mut().velocity {
        *velocity *= factor;
    }
    let mut history = args.get(4).map(|path| {
        let mut output = ConstraintHistoryOutput::new(path).expect("new constraint history");
        output.setup(&system);
        output
    });
    let mut frames = Vec::<Value>::with_capacity(501);
    for step in 0..=5000 {
        if step % 10 == 0 {
            let positions: Vec<[f64; 3]> = system
                .particles()
                .position
                .iter()
                .map(|p| [p[0] / 10.0, p[1] / 10.0, p[2] / 10.0])
                .collect();
            let mut frame = json!({"step": step, "positions_nm": positions,
                "potential_kj_mol": units::to(system.potential_energy(), "kJ/mol").unwrap(),
                "kinetic_kj_mol": units::to(system.kinetic_energy(), "kJ/mol").unwrap(),
                "temperature_k": system.temperature()});
            if step % 500 == 0 {
                let forces: Vec<[f64; 3]> = system
                    .forces()
                    .iter()
                    .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
                    .collect();
                frame["forces_kj_mol_nm"] = json!(forces);
            }
            frames.push(frame);
        }
        if step < 5000 {
            integrator.integrate(&mut system);
            system.step += 1;
            if let Some(history) = &mut history {
                history.write(&system);
            }
        }
    }
    if let Some(history) = &mut history {
        history.finish(&system);
    }
    let cell: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
    println!(
        "{}",
        json!({"schema_version": 1, "atoms": 342, "waters": 114, "constraints": 342,
            "timestep_fs": dt, "completed_steps": 5000, "box_nm": cell,
            "ewald_alpha_per_nm": alpha_per_nm, "frames": frames})
    );
}
