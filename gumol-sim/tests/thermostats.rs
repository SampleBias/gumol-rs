// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use gumol_core::consts::K_BOLTZMANN;
use gumol_core::{Molecule, Particle, System, UnitCell, Vector3D};

use gumol_sim::md::{BerendsenThermostat, CSVRThermostat, RescaleThermostat, Thermostat};
use gumol_sim::md::{Integrator, VelocityVerlet};
use gumol_sim::{BoltzmannVelocities, InitVelocities};

use approx::{assert_relative_eq, assert_ulps_eq};

// An ideal gas system
fn testing_system() -> System {
    let mut system = System::with_cell(UnitCell::cubic(20.0));

    for i in 0..10 {
        for j in 0..10 {
            for k in 0..10 {
                let mut particle = Particle::new("He");
                particle.position = Vector3D::new(i as f64 * 2.0, j as f64 * 2.0, k as f64 * 2.0);
                system.add_molecule(Molecule::new(particle));
            }
        }
    }

    let mut velocities = BoltzmannVelocities::new(300.0);
    velocities.init(&mut system);

    assert_ulps_eq!(system.temperature(), 300.0, epsilon = 1e-9);

    system
}

#[test]
fn rescale_thermostat() {
    let mut system = testing_system();
    let temperature = system.temperature();
    assert_ulps_eq!(temperature, 300.0, epsilon = 1e-12);

    let mut thermostat = RescaleThermostat::with_tolerance(250.0, 100.0);
    thermostat.apply(&mut system);
    let temperature = system.temperature();
    assert_ulps_eq!(temperature, 300.0, epsilon = 1e-12);

    let mut thermostat = RescaleThermostat::with_tolerance(250.0, 10.0);
    thermostat.apply(&mut system);
    let temperature = system.temperature();
    assert_ulps_eq!(temperature, 250.0, epsilon = 1e-12);
}

#[test]
fn berendsen_thermostat() {
    let mut system = testing_system();

    let mut thermostat = BerendsenThermostat::new(250.0, 10.0);
    let mut integrator = VelocityVerlet::new(1.0);
    integrator.setup(&mut system);
    thermostat.setup(&system);
    // equilibrate
    for _ in 0..100 {
        integrator.integrate(&mut system);
        thermostat.apply(&mut system);
    }

    // accumulate
    let mut temperatures = Vec::new();
    for _ in 0..100 {
        integrator.integrate(&mut system);
        thermostat.apply(&mut system);
        temperatures.push(system.temperature());
    }

    let mean = temperatures.iter().sum::<f64>() / temperatures.len() as f64;
    assert_relative_eq!(mean, 250.0, epsilon = 1e-3);
}

#[test]
fn csvr_canonical_distribution_across_seeds_and_degrees_of_freedom() {
    use rand::SeedableRng;
    for natoms in [2, 3, 10] {
        for seed in [17, 42, 1234] {
            let mut system = System::new();
            for _ in 0..natoms {
                let mut p = Particle::new("He");
                p.velocity = Vector3D::new(0.01, 0.02, -0.01);
                system.add_molecule(Molecule::new(p));
            }
            let rng = Box::new(rand_xorshift::XorShiftRng::seed_from_u64(seed));
            let mut thermostat = CSVRThermostat::from_rng(250.0, 1.0, rng);
            for _ in 0..1000 {
                thermostat.apply(&mut system);
            }
            let mut sum = 0.0;
            let mut sum2 = 0.0;
            let samples = 50000;
            for _ in 0..samples {
                thermostat.apply(&mut system);
                let scaled = system.kinetic_energy() / (K_BOLTZMANN * 250.0);
                sum += scaled;
                sum2 += scaled * scaled;
            }
            let mean = sum / samples as f64;
            let variance = sum2 / samples as f64 - mean * mean;
            let expected = system.degrees_of_freedom() as f64 / 2.0;
            // Fixed seeds and tolerances exceeding sampling error including correlation.
            assert_relative_eq!(mean, expected, max_relative = 0.025);
            assert_relative_eq!(variance, expected, max_relative = 0.06);
        }
    }
}
