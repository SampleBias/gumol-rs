// Gumol — BSD license
//! Bounded full-membrane molecular volume trials; no ensemble acceptance.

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
    use gumol_sim::md::{
        CSVRThermostat, ConstraintMonitor, ConstraintPolicy,
        ExperimentalMolecularMonteCarloBarostat, MolecularDynamics, MolecularVolumeCoupling,
        VelocityVerlet,
    };
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::{BoltzmannVelocities, InitVelocities, Propagator};
    use serde_json::json;
    use std::{env, fs, fs::OpenOptions, io::Write, path::Path};
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 4, "expected topology coordinates new output directory");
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
    assert!([32512, 30976].contains(&system.size()));
    let count = ConstraintMonitor::hydrogen_bonds(&system).unwrap().targets().len();
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(count);
    let mut initial = BoltzmannVelocities::new(303.15);
    initial.seed(20261201);
    initial.init(&mut system);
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
            1,
            MolecularVolumeCoupling::SemiIsotropic,
            20261111,
        )
        .unwrap(),
    )
    .unwrap();
    md.setup(&mut system);
    let factor = (303.15 / system.temperature()).sqrt();
    for v in system.particles_mut().velocity {
        *v *= factor;
    }
    let mut history = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
    history.setup(&system);
    let mut trials = Vec::new();
    for step in 1..=8 {
        system.step = step;
        md.propagate(&mut system);
        history.write(&system);
        let trial = md.molecular_volume_trial().expect("one scheduled trial per step");
        let positions: Vec<[f64; 3]> = system
            .particles()
            .position
            .iter()
            .map(|q| std::array::from_fn(|i| q[i] / 10.0))
            .collect();
        let forces: Vec<[f64; 3]> = system
            .forces()
            .iter()
            .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
            .collect();
        let cell: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
        trials.push(json!({"step":step,"accepted":trial.accepted,"old_volume_nm3":trial.old_volume/1000.0,
            "proposed_volume_nm3":trial.proposed_volume/1000.0,"scale":trial.length_scale,"uniform":trial.acceptance_uniform,
            "energy_change_kj_mol":units::to(trial.energy_change.expect("valid trial"),"kJ/mol").unwrap(),"cost":trial.cost.expect("finite cost"),
            "positions_nm":positions,"box_nm":cell,"forces_kj_mol_nm":forces,"temperature_k":system.temperature()}));
    }
    history.finish(&system);
    let report = json!({"schema_version":1,"atoms":system.size(),"molecules":system.molecules().count(),"constraints":count,"completed_steps":8,"trials":trials});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file, "{report}").unwrap();
    file.sync_all().unwrap();
}
