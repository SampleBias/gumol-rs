// Gumol, an extensible molecular simulation engine — BSD license
//! Bounded device-required diagnostic; not a physical membrane trajectory.

#[cfg(not(all(feature = "gpu", feature = "pme")))]
fn main() {
    panic!("requires gpu and pme features");
}

#[cfg(all(feature = "gpu", feature = "pme"))]
fn main() {
    use gumol_core::{units, DegreesOfFreedom};
    use gumol_gpu::{GpuAccelerator, GpuForceProvider};
    use gumol_input::{read_amber_with_pme_order, AmberCoulomb, AmberOptions};
    use gumol_sim::md::{BerendsenThermostat, ExperimentalSynchronizedBarostat};
    use gumol_sim::{BoltzmannVelocities, InitVelocities};
    use serde_json::json;
    use std::{env, fs, sync::Arc, time::Instant};

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected topology and coordinates");
    let top = fs::read_to_string(&args[1]).expect("topology");
    let crd = fs::read_to_string(&args[2]).expect("coordinates");
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: 0.5,
        ..AmberOptions::default()
    };
    let mut system = read_amber_with_pme_order(&top, &crd, &options, 6).expect("Amber import");
    assert_eq!(system.size(), 8273);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(6505);
    let mut initial = BoltzmannVelocities::new(303.15);
    initial.seed(20261108);
    initial.init(&mut system);
    system.enable_neighbor_list();
    let provider = Arc::new(
        GpuForceProvider::new(GpuAccelerator::new().expect("CUDA required")).with_strict_mode(true),
    );
    let stats = provider.stats();
    system.set_force_provider(provider);
    let mut integrator = ExperimentalSynchronizedBarostat::new(
        0.1,
        20000.0,
        units::from(4.5e-5, "bar^-1").unwrap(),
        units::from(1.0, "bar").unwrap(),
        units::from(1.0, "bar").unwrap(),
    )
    .unwrap()
    .with_molecular_scaling()
    .with_saved_constraint_monitor();
    let start = Instant::now();
    integrator
        .setup_with_projected_temperature(&mut system, 303.15)
        .expect("constraint setup and projected temperature");
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 6505);
    let initial_temperature = system.temperature();
    assert!(initial_temperature.is_finite() && (initial_temperature - 303.15).abs() <= 5.0);
    let mut thermostat = BerendsenThermostat::new(303.15, 10000.0);
    let mut frames = Vec::new();
    for step in 1..=10 {
        eprintln!("starting diagnostic step {step}");
        let trace = integrator
            .step_with_reference_bounded_berendsen_thermostat(&mut system, &mut thermostat)
            .expect("experimental step");
        let pressure: [f64; 3] =
            std::array::from_fn(|i| units::to(trace.pressure[i][i], "bar").unwrap());
        let scale: [f64; 3] = std::array::from_fn(|i| trace.applied_scale[i][i]);
        let lengths: [f64; 3] = std::array::from_fn(|i| system.cell.lengths()[i] / 10.0);
        let temperature = system.temperature();
        assert!(temperature.is_finite() && temperature > 0.0);
        assert!(pressure.iter().all(|v| v.is_finite()));
        assert!(scale.iter().chain(lengths.iter()).all(|v| v.is_finite() && *v > 0.0));
        assert!(system.particles().position.iter().all(|p| (0..3).all(|i| p[i].is_finite())));
        frames.push(json!({"step": step, "temperature_k": temperature, "pressure_bar": pressure,
            "scale": scale, "cell_nm": lengths}));
    }
    assert_eq!(stats.snapshot(), (11, 0, 0));
    assert_eq!(stats.coulomb_snapshot(), (11, 0, 0));
    println!(
        "{}",
        json!({"atoms":system.size(), "constraints":6505, "frames":frames,
        "initial_temperature_k": initial_temperature,
        "pair_stats":stats.snapshot(), "coulomb_stats":stats.coulomb_snapshot(),
        "setup_and_steps_seconds":start.elapsed().as_secs_f64()})
    );
}
