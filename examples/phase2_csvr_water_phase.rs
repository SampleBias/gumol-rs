// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Experimental synchronized barostat and reference-bounded thermostat trajectory.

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

fn saved_state(system: &System, step: u32, dt: f64) -> Value {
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
    json!({"step": step, "time_ps": f64::from(step) * dt / 1000.0, "positions_nm": positions,
           "velocities_nm_ps": velocities, "forces_kj_mol_nm": forces,
           "box_nm": [lengths[0] / 10.0, lengths[1] / 10.0, lengths[2] / 10.0]})
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 4, "expected fixture GRO, timestep and fitted scale");
    let scale: f64 = args[3].parse().expect("scale");
    assert!(scale.is_finite() && (0.1..=5.0).contains(&scale));
    let dt: f64 = args[2].parse().expect("timestep");
    assert!(dt == 1.0 || dt == 2.0);
    let text = fs::read_to_string(&args[1]).expect("fixture");
    let lines: Vec<_> = text.lines().collect();
    assert_eq!(lines.len(), 7);
    assert_eq!(lines[1].trim(), "4");
    let mut particles = Vec::new();
    for (i, line) in lines[2..6].iter().enumerate() {
        let values: Vec<f64> = line[20..].split_whitespace().map(|v| v.parse().unwrap()).collect();
        assert_eq!(values.len(), 6);
        assert!(values.iter().all(|v| v.is_finite()));
        let mut particle = Particle::new(["O", "H", "H", "X"][i]);
        particle.mass = [15.9994, 1.008, 1.008, 12.0][i];
        particle.position = Vector3D::new(10.0 * values[0], 10.0 * values[1], 10.0 * values[2]);
        particle.velocity = Vector3D::new(0.01 * values[3], 0.01 * values[4], 0.01 * values[5]);
        particles.push(particle);
    }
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
    let mut prototype = ExperimentalSynchronizedBarostat::new(
        dt,
        1300.0 / dt,
        units::from(0.003, "bar^-1").unwrap(),
        units::from(110.0, "bar").unwrap(),
        units::from(90.0, "bar").unwrap(),
    )
    .expect("settings");
    prototype.setup(&mut system).expect("setup");
    let initial_temperature = system.temperature();
    assert!(initial_temperature.is_finite() && initial_temperature > 1e-10);
    let mut thermostat = BerendsenThermostat::new(initial_temperature * scale * scale, 1.0);
    let mut first = saved_state(&system, 0, dt);
    let diagnostic = prototype
        .step_with_berendsen_thermostat(&mut system, &mut thermostat)
        .expect("conditional experimental step");
    first["pressure_bar"] = json!(tensor(diagnostic.pressure, Some("bar")));
    first["applied_scale"] = json!(tensor(diagnostic.applied_scale, None));
    let last = saved_state(&system, 1, dt);
    println!(
        "{}",
        json!({"schema_version":1, "dt_fs":dt, "velocity_scale":scale, "initial_temperature":initial_temperature, "frames":[first,last]})
    );
}
