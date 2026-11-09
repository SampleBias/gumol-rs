// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Small synthetic hydrogen-branch trajectory for an independent NVE check.

use std::env;

use gumol_core::units;
use gumol_core::{
    Harmonic, LennardJones, Molecule, PairInteraction, Particle, System, UnitCell, Vector3D,
};
use gumol_sim::md::{ConstraintPolicy, Integrator, VelocityVerlet};
use serde_json::{json, Value};

fn frame(system: &System, step: usize) -> Value {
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
    json!({"step": step, "positions_nm": positions, "velocities_nm_ps": velocities,
           "forces_kj_mol_nm": forces, "potential_kj_mol": units::to(system.potential_energy(), "kJ/mol").unwrap(),
           "kinetic_kj_mol": units::to(system.kinetic_energy(), "kJ/mol").unwrap()})
}

fn particle(name: &str, mass: f64, position: [f64; 3], velocity: [f64; 3]) -> Particle {
    let mut result = Particle::new(name);
    result.mass = mass;
    result.position = Vector3D::new(position[0] * 10.0, position[1] * 10.0, position[2] * 10.0);
    result.velocity = Vector3D::new(velocity[0] * 0.01, velocity[1] * 0.01, velocity[2] * 0.01);
    result
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected timestep in fs and cell index");
    let dt: f64 = args[1].parse().expect("timestep");
    let cell: usize = args[2].parse().expect("cell index");
    assert!(dt == 1.0 || dt == 2.0);
    assert!(cell < 2);
    let box_nm = [[3.1, 3.3, 8.0], [3.6, 4.0, 3.4]][cell];
    let center = [box_nm[0] - 0.04, 0.31 * box_nm[1], 0.45 * box_nm[2]];
    let length = f64::from(0.109_f32);
    let offsets = [
        [length, 0.0, 0.0],
        [-length / 3.0, length * 8.0_f64.sqrt() / 3.0, 0.0],
        [
            -length / 3.0,
            -length * 2.0_f64.sqrt() / 3.0,
            length * 6.0_f64.sqrt() / 3.0,
        ],
    ];
    let velocity = [
        [0.19, 0.04, -0.08],
        [0.07, -0.11, 0.03],
        [-0.15, 0.06, 0.11],
        [0.04, -0.08, -0.02],
    ];
    let mut branch = Molecule::new(particle("C", 12.0, center, velocity[0]));
    for (i, offset) in offsets.iter().enumerate() {
        let pos = std::array::from_fn(|axis| center[axis] + offset[axis]);
        branch.add_particle_bonded_to(0, particle("H", 1.0, pos, velocity[i + 1]));
    }
    let mut system =
        System::with_cell(UnitCell::ortho(box_nm[0] * 10.0, box_nm[1] * 10.0, box_nm[2] * 10.0));
    system.add_molecule(branch);
    system.add_molecule(Molecule::new(particle(
        "X",
        12.0,
        [center[0] + 0.36, center[1], center[2]],
        [0.03, 0.02, -0.04],
    )));
    system.set_bond_potential(
        ("C", "H"),
        Box::new(Harmonic {
            x0: length * 10.0,
            k: 0.0,
        }),
    );
    system.set_pair_potential(
        ("C", "X"),
        PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.0,
                epsilon: units::from(0.4, "kJ/mol").unwrap(),
            }),
            8.0,
        ),
    );
    let mut integrator =
        VelocityVerlet::new(dt).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    integrator.setup(&mut system);
    let mut frames = Vec::with_capacity(2001);
    frames.push(frame(&system, 0));
    for step in 1..=2000 {
        integrator.integrate(&mut system);
        frames.push(frame(&system, step));
    }
    println!(
        "{}",
        json!({"schema_version": 1, "timestep_fs": dt, "cell_index": cell, "frames": frames})
    );
}
