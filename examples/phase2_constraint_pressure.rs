// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Fixed-cell, one-step constraint-impulse pressure investigation.

use std::{env, fs};

use gumol_core::units;
use gumol_core::{
    DegreesOfFreedom, Harmonic, LennardJones, Molecule, PairInteraction, Particle, System,
    UnitCell, Vector3D,
};
use gumol_sim::md::{ConstraintPolicy, Integrator, VelocityVerlet};
use serde_json::{json, Value};

fn component(data: &Value, i: usize, j: usize) -> f64 {
    data[i][j].as_f64().expect("numeric component")
}

fn snapshot(system: &System) -> Value {
    let positions: Vec<[f64; 3]> = system
        .particles()
        .position
        .iter()
        .map(|p| [p[0] / 10.0, p[1] / 10.0, p[2] / 10.0])
        .collect();
    let velocities: Vec<[f64; 3]> = system
        .particles()
        .velocity
        .iter()
        .map(|v| [v[0] * 100.0, v[1] * 100.0, v[2] * 100.0])
        .collect();
    let forces: Vec<[f64; 3]> = system
        .forces()
        .iter()
        .map(|f| {
            [
                units::to(f[0], "kJ/mol/nm").unwrap(),
                units::to(f[1], "kJ/mol/nm").unwrap(),
                units::to(f[2], "kJ/mol/nm").unwrap(),
            ]
        })
        .collect();
    let stress = system.stress();
    let stress_bar: [[f64; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|j| units::to(stress[i][j], "bar").unwrap()));
    json!({"positions_nm": positions, "velocities_nm_ps": velocities, "forces_kj_mol_nm": forces, "uncorrected_stress_bar": stress_bar})
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected reference JSON and timestep in fs");
    let reference: Value =
        serde_json::from_str(&fs::read_to_string(&args[1]).expect("read fixture"))
            .expect("parse fixture");
    let dt: f64 = args[2].parse().expect("parse timestep");
    assert!(dt.is_finite() && dt > 0.0);
    let input = &reference["input"];
    let names = ["O", "H", "H", "X"];
    let particles: Vec<_> = names
        .iter()
        .enumerate()
        .map(|(i, name)| {
            let mut p = Particle::new(*name);
            p.mass = input["masses_u"][i].as_f64().unwrap();
            p.position = Vector3D::new(
                10.0 * component(&input["positions_nm"], i, 0),
                10.0 * component(&input["positions_nm"], i, 1),
                10.0 * component(&input["positions_nm"], i, 2),
            );
            p.velocity = Vector3D::new(
                0.01 * component(&input["velocities_nm_ps"], i, 0),
                0.01 * component(&input["velocities_nm_ps"], i, 1),
                0.01 * component(&input["velocities_nm_ps"], i, 2),
            );
            p
        })
        .collect();
    let mut water = Molecule::new(particles[0].clone());
    water.add_particle_bonded_to(0, particles[1].clone());
    water.add_particle_bonded_to(0, particles[2].clone());
    let mut system = System::with_cell(UnitCell::cubic(30.0));
    system.add_molecule(water);
    system.add_molecule(Molecule::new(particles[3].clone()));
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(3);
    system.set_pair_potential(
        ("O", "X"),
        PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.0,
                epsilon: units::from(0.4, "kJ/mol").unwrap(),
            }),
            8.0,
        ),
    );
    system.set_bond_potential(("O", "H"), Box::new(Harmonic { x0: 0.9572, k: 0.0 }));
    let theta = 2.0 * (1.513_900_655_f64 / (2.0 * 0.9572)).asin();
    system.set_angle_potential(("H", "O", "H"), Box::new(Harmonic { x0: theta, k: 0.0 }));
    let mut integrator = VelocityVerlet::new(dt)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
        .with_constraint_impulse_diagnostics();
    integrator.setup(&mut system);
    let initial = snapshot(&system);
    integrator.integrate(&mut system);
    let final_state = snapshot(&system);
    let diagnostic = integrator
        .constraint_impulse_diagnostic()
        .expect("diagnostic failed")
        .expect("missing diagnostic");
    let virial: [[f64; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| units::to(diagnostic.step_average_virial[i][j], "kJ/mol").unwrap())
    });
    println!(
        "{}",
        json!({"schema_version": 1, "dt_fs": dt, "initial": initial, "final": final_state, "step_average_constraint_virial_kj_mol": virial, "volume_nm3": system.volume() / 1000.0})
    );
}
