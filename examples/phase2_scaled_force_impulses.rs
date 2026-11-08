// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Force-driven, moving SETTLE water during controlled cell scaling.

use std::{env, fs};

use gumol_core::units;
use gumol_core::{
    DegreesOfFreedom, Harmonic, LennardJones, Matrix3, Molecule, PairInteraction, Particle, System,
    UnitCell, Vector3D,
};
use gumol_sim::md::{AnisoBerendsenBarostat, BarostatStepDiagnostic, ConstraintPolicy, Integrator};
use serde_json::{json, Value};

fn tensor(value: Matrix3, unit: Option<&str>) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| unit.map_or(value[i][j], |u| units::to(value[i][j], u).unwrap()))
    })
}

fn snapshot(system: &System, step: u32, trace: Option<BarostatStepDiagnostic>) -> Value {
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
        .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
        .collect();
    let cell = system.cell.lengths();
    let trace = trace.map(|t| {
        let impulse = t.constraint_impulse.expect("missing constraint impulse");
        let half: Vec<[f64; 3]> = t
            .feedback_velocities
            .iter()
            .map(|v| [v[0] * 100.0, v[1] * 100.0, v[2] * 100.0])
            .collect();
        json!({"applied_scale": tensor(t.applied_scale, None), "next_scale": tensor(t.next_scale, None),
               "feedback_bar": tensor(t.feedback_tensor, Some("bar")), "feedback_velocities_nm_ps": half,
               "position_virial_kj_mol": tensor(impulse.position_virial, Some("kJ/mol")),
               "velocity_virial_kj_mol": tensor(impulse.velocity_virial, Some("kJ/mol"))})
    });
    json!({"step": step, "positions_nm": positions, "velocities_nm_ps": velocities,
           "forces_kj_mol_nm": forces, "box_nm": [cell[0] / 10.0, cell[1] / 10.0, cell[2] / 10.0], "trace": trace})
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected fixture JSON and timestep in fs");
    let reference: Value = serde_json::from_str(&fs::read_to_string(&args[1]).expect("fixture"))
        .expect("parse fixture");
    let input = &reference["input"];
    let dt: f64 = args[2].parse().expect("timestep");
    assert!(dt == 1.0 || dt == 2.0);
    let particles: Vec<_> = ["O", "H", "H", "X"]
        .iter()
        .enumerate()
        .map(|(i, name)| {
            let mut particle = Particle::new(*name);
            particle.mass = input["masses_u"][i].as_f64().unwrap();
            let p = &input["positions_nm"][i];
            let v = &input["velocities_nm_ps"][i];
            particle.position = Vector3D::new(
                p[0].as_f64().unwrap() * 10.0,
                p[1].as_f64().unwrap() * 10.0,
                p[2].as_f64().unwrap() * 10.0,
            );
            particle.velocity = Vector3D::new(
                v[0].as_f64().unwrap() * 0.01,
                v[1].as_f64().unwrap() * 0.01,
                v[2].as_f64().unwrap() * 0.01,
            );
            particle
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
    let mut integrator = AnisoBerendsenBarostat::semi_isotropic_with_compressibility(
        dt,
        units::from(150.0, "bar").unwrap(),
        1250.0 / dt,
        units::from(0.005, "bar^-1").unwrap(),
    )
    .with_reference_linear_scaling()
    .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
    .with_step_diagnostics();
    integrator.setup(&mut system);
    let mut frames = vec![snapshot(&system, 0, None)];
    for step in 1..=3 {
        integrator.integrate(&mut system);
        frames.push(snapshot(&system, step, integrator.step_diagnostic().expect("invalid trace")));
    }
    println!("{}", json!({"schema_version": 1, "dt_fs": dt, "frames": frames}));
}
