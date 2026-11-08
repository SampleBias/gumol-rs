// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Fixed-cell rotating-water constraint-pressure diagnostic.

use std::env;

use gumol_core::units;
use gumol_core::{DegreesOfFreedom, Harmonic, Molecule, Particle, System, UnitCell, Vector3D};
use gumol_sim::md::{ConstraintPolicy, Integrator, VelocityVerlet};
use serde_json::json;

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 2, "expected timestep in fs");
    let dt: f64 = args[1].parse().expect("invalid timestep");
    assert!(dt == 1.0 || dt == 2.0);
    let positions = [[12.0, 13.0, 14.0], [12.6, 13.8, 14.0], [11.52, 13.36, 14.8]];
    let velocities = [
        [0.020, -0.010, 0.015],
        [-0.020, 0.020, 0.015],
        [0.002, -0.034, 0.015],
    ];
    let mut particles = Vec::new();
    for i in 0..3 {
        let mut particle = Particle::new(if i == 0 { "O" } else { "H" });
        particle.mass = if i == 0 { 16.0 } else { 1.0 };
        particle.position = Vector3D::new(positions[i][0], positions[i][1], positions[i][2]);
        particle.velocity = Vector3D::new(
            0.01 * velocities[i][0],
            0.01 * velocities[i][1],
            0.01 * velocities[i][2],
        );
        particles.push(particle);
    }
    let mut water = Molecule::new(particles[0].clone());
    water.add_particle_bonded_to(0, particles[1].clone());
    water.add_particle_bonded_to(0, particles[2].clone());
    let mut system = System::with_cell(UnitCell::cubic(40.0));
    system.add_molecule(water);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(3);
    system.set_bond_potential(("O", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
    system.set_angle_potential(
        ("H", "O", "H"),
        Box::new(Harmonic {
            k: 0.0,
            x0: std::f64::consts::FRAC_PI_2,
        }),
    );
    let mut integrator = VelocityVerlet::new(dt)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
        .with_constraint_impulse_diagnostics();
    integrator.setup(&mut system);
    integrator.integrate(&mut system);
    let diagnostic = integrator
        .constraint_impulse_diagnostic()
        .expect("invalid diagnostic")
        .expect("missing diagnostic");
    let stress = system.stress();
    let positions: Vec<[f64; 3]> =
        system.particles().position.iter().map(|p| [p[0], p[1], p[2]]).collect();
    let velocities: Vec<[f64; 3]> =
        system.particles().velocity.iter().map(|v| [v[0], v[1], v[2]]).collect();
    let stress_bar: [[f64; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|j| units::to(stress[i][j], "bar").unwrap()));
    let virial: [[f64; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| units::to(diagnostic.step_average_virial[i][j], "kJ/mol").unwrap())
    });
    println!(
        "{}",
        json!({"schema_version": 1, "dt_fs": dt, "positions_a": positions, "velocities_a_fs": velocities,
                          "uncorrected_stress_bar": stress_bar, "constraint_virial_kj_mol": virial, "volume_nm3": system.volume() / 1000.0})
    );
}
