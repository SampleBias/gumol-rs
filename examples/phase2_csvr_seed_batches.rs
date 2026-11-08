// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
//! Conditional CSVR kinetic-energy draws from independently initialized seeds.

use std::{env, fs};

use gumol_core::consts::K_BOLTZMANN;
use gumol_core::units;
use gumol_core::{DegreesOfFreedom, Harmonic, Molecule, Particle, System, UnitCell, Vector3D};
use gumol_sim::md::{CSVRThermostat, ConstraintPolicy, Integrator, Thermostat, VelocityVerlet};
use serde_json::json;

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected fixture and seed-list paths");
    let text = fs::read_to_string(&args[1]).expect("fixture");
    let lines: Vec<_> = text.lines().collect();
    assert_eq!(lines.len(), 7);
    assert_eq!(lines[1].trim(), "4");
    let mut atoms = Vec::new();
    for (i, line) in lines[2..6].iter().enumerate() {
        let values: Vec<f64> = line[20..].split_whitespace().map(|v| v.parse().unwrap()).collect();
        assert_eq!(values.len(), 6);
        assert!(values.iter().all(|v| v.is_finite()));
        let mut p = Particle::new(if i % 2 == 0 { "C" } else { "H" });
        p.mass = if i % 2 == 0 { 12.0 } else { 1.0 };
        p.position = Vector3D::new(values[0] * 10.0, values[1] * 10.0, values[2] * 10.0);
        p.velocity = Vector3D::new(values[3] * 0.01, values[4] * 0.01, values[5] * 0.01);
        atoms.push(p);
    }
    let mut system = System::with_cell(UnitCell::cubic(30.0));
    for i in [0, 2] {
        let mut molecule = Molecule::new(atoms[i].clone());
        molecule.add_particle_bonded_to(0, atoms[i + 1].clone());
        system.add_molecule(molecule);
    }
    system.set_bond_potential(("C", "H"), Box::new(Harmonic { x0: 1.0, k: 0.0 }));
    let mut integrator =
        VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    integrator.setup(&mut system);
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 2);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(2);
    assert_eq!(system.degrees_of_freedom(), 10);
    let original = system.particles().velocity.to_vec();
    for i in [0, 2] {
        assert_eq!(original[i], original[i + 1], "expected translation-only dimers");
    }
    let input = fs::read_to_string(&args[2]).expect("seed list");
    let seeds: Vec<u64> = input.lines().map(|line| line.parse().expect("seed")).collect();
    assert!(!seeds.is_empty());
    let mut draws = Vec::with_capacity(seeds.len());
    for seed in seeds {
        system.particles_mut().velocity.copy_from_slice(&original);
        let initial = system.kinetic_energy() / (K_BOLTZMANN * 300.0);
        let mut thermostat = CSVRThermostat::with_seed(300.0, 250.0, seed);
        let mut first = 0.0;
        for step in 1..=100 {
            thermostat.apply(&mut system);
            if step == 1 {
                first = system.kinetic_energy() / (K_BOLTZMANN * 300.0);
            }
        }
        let last = system.kinetic_energy() / (K_BOLTZMANN * 300.0);
        assert!(initial.is_finite() && first.is_finite() && last.is_finite());
        draws.push(json!({"seed":seed,"energy_kbt":[initial,first,last]}));
    }
    let thermal_energy_kj_mol = units::to(K_BOLTZMANN * 300.0, "kJ/mol").unwrap();
    println!(
        "{}",
        json!({"schema_version":1,"dof":10,"thermal_energy_kj_mol":thermal_energy_kj_mol,"draws":draws})
    );
}
