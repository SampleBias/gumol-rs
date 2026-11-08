// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
//! Prospective constrained CSVR conditional-moment diagnostic.
use gumol_core::consts::K_BOLTZMANN;
use gumol_core::{DegreesOfFreedom, Harmonic, Molecule, Particle, System, UnitCell, Vector3D};
use gumol_sim::md::{CSVRThermostat, ConstraintPolicy, Integrator, Thermostat, VelocityVerlet};
use serde_json::json;

fn make_system() -> (System, VelocityVerlet) {
    let mut system = System::with_cell(UnitCell::cubic(30.0));
    for i in 0..2 {
        let mut c = Particle::new("C");
        c.mass = 12.0;
        c.position = Vector3D::new(5.0 + 8.0 * i as f64, 5.0, 5.0);
        c.velocity = Vector3D::new(0.003 + i as f64 * 0.001, 0.004, 0.002);
        let mut h = Particle::new("H");
        h.mass = 1.0;
        h.position = c.position + Vector3D::new(1.0, 0.0, 0.0);
        h.velocity = Vector3D::new(c.velocity[0], -0.003, 0.005);
        let mut molecule = Molecule::new(c);
        molecule.add_particle_bonded_to(0, h);
        system.add_molecule(molecule);
    }
    system.set_bond_potential(("C", "H"), Box::new(Harmonic { x0: 1.0, k: 0.0 }));
    let mut integrator =
        VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    integrator.setup(&mut system);
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 2);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(2);
    assert_eq!(system.degrees_of_freedom(), 10);
    (system, integrator)
}
fn main() {
    let (mut system, mut integrator) = make_system();
    let mut thermostat = CSVRThermostat::with_seed(300.0, 10.0, 99);
    for _ in 0..100 {
        integrator.integrate(&mut system);
        thermostat.apply(&mut system);
        assert!(system
            .particles()
            .velocity
            .iter()
            .all(|velocity| (0..3).all(|axis| velocity[axis].is_finite())));
        for i in [0, 2] {
            let difference = system.particles().position[i + 1] - system.particles().position[i];
            assert!((difference.norm() - 1.0).abs() < 1e-7);
            let relative = system.particles().velocity[i + 1] - system.particles().velocity[i];
            let radial: f64 = (0..3).map(|axis| difference[axis] * relative[axis]).sum();
            assert!(radial.abs() < 1e-7);
        }
    }
    let mut cases = Vec::new();
    for tau in [10.0_f64, 100.0] {
        for factor in [0.5_f64, 2.0] {
            for seed in [17_u64, 42, 1234] {
                let (mut system, _) = make_system();
                let e0 = factor * 5.0;
                let factor = (e0 * K_BOLTZMANN * 300.0 / system.kinetic_energy()).sqrt();
                for velocity in system.particles_mut().velocity.iter_mut() {
                    *velocity *= factor;
                }
                let original = system.particles().velocity.to_vec();
                let mut thermostat = CSVRThermostat::with_seed(300.0, tau, seed);
                let mut sum = 0.0;
                let mut sum2 = 0.0;
                let mut tangent_max = 0.0_f64;
                let n = 100_000_u64;
                for _ in 0..n {
                    system.particles_mut().velocity.copy_from_slice(&original);
                    thermostat.apply(&mut system);
                    let e = system.kinetic_energy() / (K_BOLTZMANN * 300.0);
                    assert!(e.is_finite());
                    sum += e;
                    sum2 += e * e;
                    for i in [0, 2] {
                        let dv =
                            system.particles().velocity[i + 1] - system.particles().velocity[i];
                        tangent_max = tangent_max.max(dv[0].abs());
                    }
                }
                let mean = sum / n as f64;
                cases.push(json!({"tau_steps":tau,"initial_energy_kbt":e0,"seed":seed,"samples":n,
                    "mean":mean,"variance":sum2/n as f64-mean*mean,"max_tangent_error":tangent_max}));
            }
        }
    }
    println!(
        "{}",
        json!({"schema_version":1,"dof":10,"constraints":2,"integration_steps":100,"cases":cases})
    );
}
