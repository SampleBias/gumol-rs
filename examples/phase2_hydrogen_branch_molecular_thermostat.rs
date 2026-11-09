// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Diagnostic molecular pressure coupling and Berendsen thermostat timing.

use std::{env, fs};

use gumol_core::units;
use gumol_core::{
    DegreesOfFreedom, Harmonic, LennardJones, Matrix3, Molecule, PairInteraction, Particle, System,
    UnitCell, Vector3D,
};
use gumol_sim::md::{BerendsenThermostat, ExperimentalSynchronizedBarostat};
use serde_json::{json, Value};

fn tensor(value: Matrix3, unit: Option<&str>) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| unit.map_or(value[i][j], |u| units::to(value[i][j], u).unwrap()))
    })
}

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
    let lengths = system.cell.lengths();
    json!({"step": step, "positions_nm": positions, "velocities_nm_ps": velocities,
           "forces_kj_mol_nm": forces, "temperature_k": system.temperature(),
           "box_nm": [lengths[0] / 10.0, lengths[1] / 10.0, lengths[2] / 10.0]})
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected fixture GRO and timestep in fs");
    let dt: f64 = args[2].parse().expect("timestep");
    assert!(dt == 1.0 || dt == 2.0);
    let text = fs::read_to_string(&args[1]).expect("fixture");
    let lines: Vec<_> = text.lines().collect();
    assert_eq!(lines.len(), 8);
    assert_eq!(lines[1].trim(), "5");
    let mut particles = Vec::new();
    for (i, line) in lines[2..7].iter().enumerate() {
        let values: Vec<f64> = line[20..].split_whitespace().map(|v| v.parse().unwrap()).collect();
        assert_eq!(values.len(), 6);
        assert!(values.iter().all(|v| v.is_finite()));
        let mut particle = Particle::new(["C", "H", "H", "H", "X"][i]);
        particle.mass = [12.0, 1.0, 1.0, 1.0, 12.0][i];
        particle.position = Vector3D::new(10.0 * values[0], 10.0 * values[1], 10.0 * values[2]);
        particle.velocity = Vector3D::new(0.01 * values[3], 0.01 * values[4], 0.01 * values[5]);
        particles.push(particle);
    }
    let cell: Vec<f64> = lines[7].split_whitespace().map(|v| v.parse().unwrap()).collect();
    assert_eq!(cell.len(), 3);
    assert!(cell.iter().all(|v| v.is_finite() && *v > 0.0));
    let mut molecule = Molecule::new(particles[0].clone());
    for particle in &particles[1..4] {
        molecule.add_particle_bonded_to(0, particle.clone());
    }
    let mut system =
        System::with_cell(UnitCell::ortho(cell[0] * 10.0, cell[1] * 10.0, cell[2] * 10.0));
    system.add_molecule(molecule);
    system.add_molecule(Molecule::new(particles[4].clone()));
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(3);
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
    system.set_bond_potential(("C", "H"), Box::new(Harmonic { x0: 1.09, k: 0.0 }));
    let mut integrator = ExperimentalSynchronizedBarostat::new(
        dt,
        2000.0 / dt,
        units::from(4.5e-5, "bar^-1").unwrap(),
        units::from(1.0, "bar").unwrap(),
        units::from(1.0, "bar").unwrap(),
    )
    .expect("settings")
    .with_molecular_scaling()
    .with_saved_constraint_monitor();
    integrator.setup(&mut system).expect("setup");
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 3);
    let mut thermostat = BerendsenThermostat::new(6.0, 1000.0 / dt);
    let mut frames = Vec::new();
    for step in 0..=3000 {
        let mut saved = frame(&system, step);
        let diagnostic = integrator
            .step_with_reference_bounded_berendsen_thermostat(&mut system, &mut thermostat)
            .expect("experimental step");
        saved["pressure_bar"] = json!(tensor(diagnostic.pressure, Some("bar")));
        saved["position_virial_kj_mol"] = json!(tensor(diagnostic.position_virial, Some("kJ/mol")));
        saved["applied_scale"] = json!(tensor(diagnostic.applied_scale, None));
        frames.push(saved);
    }
    println!("{}", json!({"schema_version": 1, "dt_fs": dt, "frames": frames}));
}
