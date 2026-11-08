// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Controlled periodic-image comparison of existing constrained barostats.

use std::env;

use gumol_core::{Harmonic, Molecule, Particle, System, UnitCell};
use gumol_sim::md::{AnisoBerendsenBarostat, BerendsenBarostat, ConstraintPolicy, Integrator};
use serde_json::{json, Value};

fn system(translated: bool, axis: &str) -> System {
    let mut system = System::with_cell(UnitCell::cubic(40.0));
    let mut carbon = Particle::new("C");
    carbon.mass = 12.0;
    let mut hydrogen = Particle::new("H");
    hydrogen.mass = 1.0;
    let (c, h, translated_axis) = match axis {
        "x" => ([39.6, 20.0, 20.0], [0.4, 20.6, 20.0], 0),
        "y" => ([20.0, 39.64, 20.0], [20.8, 0.24, 20.0], 1),
        "z" => ([20.0, 20.0, 39.64], [20.8, 20.0, 0.24], 2),
        _ => panic!("axis must be x, y or z"),
    };
    carbon.position = c.into();
    hydrogen.position = h.into();
    if translated {
        hydrogen.position[translated_axis] += 40.0;
    }
    let mut molecule = Molecule::new(carbon);
    molecule.add_particle_bonded_to(0, hydrogen);
    system.add_molecule(molecule);
    system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
    system.simulated_temperature(Some(0.0));
    system
}

fn snapshot(system: &System, step: u32) -> Value {
    let positions: Vec<[f64; 3]> =
        system.particles().position.iter().map(|p| [p[0], p[1], p[2]]).collect();
    let velocities: Vec<[f64; 3]> =
        system.particles().velocity.iter().map(|v| [v[0], v[1], v[2]]).collect();
    let lengths = system.cell.lengths();
    let stress = system.stress();
    let tensor: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| stress[i][j]));
    json!({"step": step, "positions_a": positions, "velocities_a_fs": velocities, "cell_a": [lengths[0], lengths[1], lengths[2]], "bond_a": system.distance(0, 1), "pressure_internal": system.pressure(), "stress_internal": tensor})
}

fn run(mut integrator: Box<dyn Integrator>, translated: bool, axis: &str) -> Vec<Value> {
    let mut state = system(translated, axis);
    integrator.setup(&mut state);
    let mut frames = vec![snapshot(&state, 0)];
    for step in 1..=3 {
        integrator.integrate(&mut state);
        frames.push(snapshot(&state, step));
    }
    frames
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() <= 2, "expected optional x, y or z axis");
    let axis = args.get(1).map(String::as_str).unwrap_or("x");
    let isotropic = || {
        Box::new(
            BerendsenBarostat::with_compressibility(1.0, 1.0, 10.0, 0.6)
                .with_constraint_policy(ConstraintPolicy::HydrogenBonds),
        ) as Box<dyn Integrator>
    };
    let semi = || {
        Box::new(
            AnisoBerendsenBarostat::semi_isotropic_with_compressibility(1.0, 1.0, 10.0, 0.6)
                .with_reference_linear_scaling()
                .with_constraint_policy(ConstraintPolicy::HydrogenBonds),
        ) as Box<dyn Integrator>
    };
    println!(
        "{}",
        json!({"schema_version": 1, "isotropic": {"wrapped": run(isotropic(), false, axis), "translated": run(isotropic(), true, axis)}, "semi_isotropic": {"wrapped": run(semi(), false, axis), "translated": run(semi(), true, axis)}})
    );
}
