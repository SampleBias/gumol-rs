// Gumol — BSD license
//! Bounded full-membrane molecular volume trials; no ensemble acceptance.

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() -> Result<(), Box<dyn std::error::Error>> {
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
    use serde::Serialize;
    use std::{
        env, fs,
        io::{BufWriter, Write},
        path::Path,
    };
    #[derive(Serialize)]
    struct Trial {
        accepted: bool,
        box_nm: [f64; 3],
        cost: f64,
        energy_change_kj_mol: f64,
        forces_kj_mol_nm: Vec<[f64; 3]>,
        old_volume_nm3: f64,
        positions_nm: Vec<[f64; 3]>,
        proposed_volume_nm3: f64,
        scale: [f64; 3],
        step: u64,
        temperature_k: f64,
        uniform: f64,
    }

    #[derive(Serialize)]
    struct Capture {
        atoms: usize,
        completed_steps: usize,
        constraints: usize,
        molecules: usize,
        schema_version: u32,
        trials: Vec<Trial>,
    }
    let args: Vec<_> = env::args().collect();
    let expected_atoms = match args.as_slice() {
        [_, _, _, _] => None,
        [_, _, _, _, option, count] if option == "--expect-atoms" => Some(count.parse::<usize>()?),
        _ => {
            return Err(
                "expected topology coordinates new output directory [--expect-atoms N]".into()
            )
        }
    };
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
    if let Some(count) = expected_atoms {
        if system.size() != count {
            return Err("prepared system size differs".into());
        }
    } else {
        assert!([32512, 30976].contains(&system.size()));
    }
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
        trials.push(Trial {
            step,
            accepted: trial.accepted,
            old_volume_nm3: trial.old_volume / 1000.0,
            proposed_volume_nm3: trial.proposed_volume / 1000.0,
            scale: trial.length_scale,
            uniform: trial.acceptance_uniform,
            energy_change_kj_mol: units::to(
                trial.energy_change.ok_or("invalid proposal geometry")?,
                "kJ/mol",
            )?,
            cost: trial.cost.ok_or("invalid proposal weight")?,
            positions_nm: positions,
            box_nm: cell,
            forces_kj_mol_nm: forces,
            temperature_k: system.temperature(),
        });
    }
    history.finish(&system);
    let report = Capture {
        schema_version: 1,
        atoms: system.size(),
        molecules: system.molecules().count(),
        constraints: count,
        completed_steps: trials.len(),
        trials,
    };
    let mut file = tempfile::NamedTempFile::new_in(out)?;
    {
        let mut writer = BufWriter::new(file.as_file_mut());
        serde_json::to_writer(&mut writer, &report)?;
        writeln!(writer)?;
        writer.flush()?;
    }
    file.as_file().sync_all()?;
    file.persist_noclobber(out.join("capture.json"))?;
    Ok(())
}
