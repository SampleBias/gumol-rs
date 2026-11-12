// Gumol — BSD license
//! Bounded fixed-cell constrained POPC trajectories for reference comparison.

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
    use gumol_sim::md::{ConstraintMonitor, ConstraintPolicy, Integrator, VelocityVerlet};
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::{BoltzmannVelocities, InitVelocities};
    use serde_json::json;
    use std::{env, fs, fs::OpenOptions, io::Write, path::Path};

    let args: Vec<_> = env::args().collect();
    assert!(
        (5..=6).contains(&args.len()),
        "expected topology coordinates output-directory velocity-seed [steps]"
    );
    let out = Path::new(&args[3]);
    let seed: u64 = args[4].parse().unwrap();
    let steps: usize = args.get(5).map(|x| x.parse().unwrap()).unwrap_or(10);
    assert!([10, 100, 1000].contains(&steps), "unsupported step count");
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
    assert_eq!(constraints, 25856);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(constraints);
    let mut initial = BoltzmannVelocities::new(303.15);
    initial.seed(seed);
    initial.init(&mut system);
    system.enable_neighbor_list();
    let mut integrator =
        VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    integrator.setup(&mut system);
    let factor = (303.15 / system.temperature()).sqrt();
    for velocity in system.particles_mut().velocity {
        *velocity *= factor;
    }
    let mut history = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
    history.setup(&system);
    for step in 0..=steps {
        if [0, 1, 5, 10, 50, 100, 500, 1000].contains(&step) {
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
            let frame = json!({"schema_version":1, "step":step, "positions_nm":q,
                "velocities_nm_ps":v, "forces_kj_mol_nm":forces, "box_nm":cell,
                "potential_kj_mol":units::to(system.potential_energy(),"kJ/mol").unwrap(),
                "kinetic_kj_mol":units::to(system.kinetic_energy(),"kJ/mol").unwrap(),
                "temperature_k":system.temperature()});
            let mut file = OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(out.join(format!("state-{step}.json")))
                .unwrap();
            writeln!(file, "{frame}").unwrap();
            file.sync_all().unwrap();
        }
        if step < steps {
            integrator.integrate(&mut system);
            system.step += 1;
            history.write(&system);
        }
    }
    history.finish(&system);
}
