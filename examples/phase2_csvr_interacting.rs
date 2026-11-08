// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
//! Fixed-cell constrained CSVR kinetic-energy trajectories for a reference comparison.
use gumol_core::consts::K_BOLTZMANN;
use gumol_core::units;
use gumol_core::{
    DegreesOfFreedom, Harmonic, LennardJones, Molecule, PairInteraction, Particle, System,
    UnitCell, Vector3D,
};
use gumol_sim::md::{CSVRThermostat, ConstraintPolicy, Integrator, Thermostat, VelocityVerlet};
use serde_json::json;
use std::{env, fs};
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3);
    let seed: u64 = args[2].parse().expect("seed");
    let text = fs::read_to_string(&args[1]).expect("GRO fixture");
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
    system.set_pair_potential(
        ("C", "C"),
        PairInteraction::shifted(
            Box::new(LennardJones {
                sigma: 3.0,
                epsilon: units::from(0.4, "kJ/mol").unwrap(),
            }),
            8.0,
        ),
    );
    system.update_neighbor_list();
    let mut integrator =
        VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    integrator.setup(&mut system);
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 2);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(2);
    let mut thermostat = CSVRThermostat::with_seed(300.0, 50.0, seed);
    let mut samples = Vec::new();
    let mut max_bond_error = 0.0_f64;
    let mut nonzero_lj_samples = 0;
    for step in 1..=120_000 {
        integrator.integrate(&mut system);
        thermostat.apply(&mut system);
        if step > 20_000 && step % 10 == 0 {
            let energy = system.kinetic_energy() / (K_BOLTZMANN * 300.0);
            assert!(energy.is_finite() && energy >= 0.0);
            for i in [0, 2] {
                let positions = system.particles().position;
                let d = system.cell.distance(&positions[i], &positions[i + 1]);
                max_bond_error = max_bond_error.max((d - 1.0).abs());
            }
            let potential = system.potential_energy();
            assert!(potential.is_finite());
            if potential.abs() > units::from(1e-8, "kJ/mol").unwrap() {
                nonzero_lj_samples += 1;
            }
            samples.push(energy);
        }
    }
    assert!(max_bond_error < 1e-6);
    println!(
        "{}",
        json!({"schema_version":1,"seed":seed,"dof":system.degrees_of_freedom(),"samples":samples,"max_bond_error_angstrom":max_bond_error,"nonzero_lj_samples":nonzero_lj_samples})
    );
}
