// Gumol — BSD license
//! Bounded NVT heating and temperature relaxation, not membrane equilibration.

#[cfg(all(feature = "gpu", feature = "pme"))]
#[path = "support/rtx_pro_6000.rs"]
mod rtx_pro_6000;

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn heating_receipt(
    atoms: usize,
    constraints: usize,
    late: &[f64; 500],
    device: Option<serde_json::Value>,
) -> serde_json::Value {
    let mean = late.iter().sum::<f64>() / late.len() as f64;
    serde_json::json!({
        "schema_version": 2, "completed_steps": 2000, "atoms": atoms, "constraints": constraints,
        "late_temperatures_k": &late[..], "late_mean_temperature_k": mean,
        "temperature_screen_passed": (mean - 303.15).abs() <= 5.0, "device": device,
        "limitations": "1 ps stepped NVT ramp plus 1 ps temperature relaxation; no pressure coupling, structural equilibration, accepted sampling window or exact restart"
    })
}

#[cfg(feature = "pme")]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use gumol_core::{units, DegreesOfFreedom};
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::{
        CSVRThermostat, ConstraintMonitor, ConstraintPolicy, MolecularDynamics, VelocityVerlet,
    };
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::{BoltzmannVelocities, InitVelocities, Propagator};
    use serde_json::json;
    use std::{
        env, fs,
        fs::OpenOptions,
        io::{BufWriter, Write},
        path::Path,
    };
    let args: Vec<_> = env::args().collect();
    let (gpu, expected_atoms) = match args.as_slice() {
        [_, _, _, _] => (false, None),
        [_, _, _, _, flag] if flag == "--gpu" => (true, None),
        [_, _, _, _, flag, n] if flag == "--gpu-rtx-pro-6000" => (true, Some(n.parse::<usize>()?)),
        _ => {
            return Err(
                "expected topology coordinates output-directory [--gpu | --gpu-rtx-pro-6000 ATOMS]"
                    .into(),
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
    if let Some(n) = expected_atoms {
        if n != system.size() {
            return Err("prepared system size differs".into());
        }
    } else if ![32512, 30976].contains(&system.size()) {
        return Err("unsupported membrane fixture size".into());
    }
    let constraints = ConstraintMonitor::hydrogen_bonds(&system).unwrap().targets().len();
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(constraints);
    let mut initial = BoltzmannVelocities::new(50.0);
    initial.seed(20261250);
    initial.init(&mut system);
    system.enable_neighbor_list();
    #[cfg(not(feature = "gpu"))]
    assert!(!gpu, "GPU required but not compiled");
    #[cfg(feature = "gpu")]
    let (device, hardware) = if gpu {
        use gumol_gpu::{GpuAccelerator, GpuForceProvider};
        let mut accelerator = GpuAccelerator::new()?;
        let hardware = if let Some(n) = expected_atoms {
            Some(rtx_pro_6000::configure(&mut accelerator, n)?)
        } else {
            None
        };
        let provider =
            std::sync::Arc::new(GpuForceProvider::new(accelerator).with_strict_mode(true));
        let stats = provider.stats();
        system.set_force_provider(provider);
        (Some(stats), hardware)
    } else {
        (None, None)
    };
    let mut md = MolecularDynamics::from_integrator(Box::new(
        VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
    ));
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(50.0, 100.0, 20261300)));
    md.setup(&mut system);
    let factor = (50.0 / system.temperature()).sqrt();
    for v in system.particles_mut().velocity {
        *v *= factor;
    }
    let volume = system.volume();
    let mut history = ConstraintHistoryOutput::new(out.join("constraints.jsonl")).unwrap();
    history.setup(&system);
    let mut samples = BufWriter::new(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(out.join("samples.jsonl"))
            .unwrap(),
    );
    let mut late = Vec::new();
    for step in 1..=2000 {
        if step <= 1000 && (step - 1) % 100 == 0 {
            let stage = (step - 1) / 100;
            let target = 50.0 + (303.15 - 50.0) * stage as f64 / 9.0;
            md.set_thermostat(Box::new(CSVRThermostat::with_seed(target, 100.0, 20261300 + stage)));
        }
        if step == 1001 {
            md.set_thermostat(Box::new(CSVRThermostat::with_seed(303.15, 100.0, 20261310)));
        }
        system.step = step;
        md.propagate(&mut system);
        history.write(&system);
        let temperature = system.temperature();
        assert!(
            temperature.is_finite() && temperature > 0.0 && temperature < 1000.0,
            "heating temperature guard"
        );
        assert_eq!(system.volume(), volume, "NVT cell changed");
        if step > 1500 {
            late.push(temperature);
        }
        if step % 10 == 0 {
            let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
            assert!(energy.is_finite());
            writeln!(samples,"{}",json!({"step":step,"time_ps":step as f64/1000.0,"temperature_k":temperature,
                "potential_kj_mol":energy,"kinetic_kj_mol":units::to(system.kinetic_energy(),"kJ/mol").unwrap(),"volume_nm3":volume/1000.0})).unwrap();
            samples.flush().unwrap();
        }
        if step == 1000 || step == 2000 {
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
                .open(out.join(format!("state-{step}.json")))
                .unwrap();
            writeln!(file,"{}",json!({"schema_version":1,"kind":"geometry-frame-not-restart","step":step,"positions_nm":q,"velocities_nm_ps":v,"box_nm":cell,"temperature_k":temperature})).unwrap();
            file.sync_all().unwrap();
        }
    }
    history.finish(&system);
    samples.flush().unwrap();
    samples.get_ref().sync_all().unwrap();
    #[cfg(feature = "gpu")]
    let counters = device.map(|s| json!({"pair":s.snapshot(),"coulomb":s.coulomb_snapshot()}));
    #[cfg(not(feature = "gpu"))]
    let counters: Option<serde_json::Value> = None;
    let report = heating_receipt(system.size(), constraints, late.as_slice().try_into()?, counters);
    #[cfg(feature = "gpu")]
    let report = if let Some(hardware) = hardware {
        let mut report = report;
        report["hardware"] = hardware;
        report
    } else {
        report
    };
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("capture.json"))
        .unwrap();
    writeln!(file, "{report}").unwrap();
    file.sync_all()?;
    Ok(())
}

#[cfg(all(test, feature = "pme"))]
mod tests {
    use super::heating_receipt;

    #[test]
    fn receipt_preserves_the_entire_temperature_window() {
        let mut late = [300.0; 500];
        late[0] = 250.0;
        late[499] = 275.0;
        let report = heating_receipt(20, 3, &late, None);
        assert_eq!(report["schema_version"], 2);
        assert_eq!(report["late_temperatures_k"], serde_json::json!(&late[..]));
        assert_eq!(report["late_mean_temperature_k"], 299.85);
        assert_eq!(report["temperature_screen_passed"], true);
    }
}
