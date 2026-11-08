// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Static engine comparison with a force-driven GROMACS SETTLE reference.
//!
//! The constraint correction is read from an independent continuous diagnostic.
//! This does not implement it in Gumol or validate finite-step pressure coupling.

use gumol_core::units;
use gumol_core::{
    DegreesOfFreedom, Harmonic, LennardJones, Molecule, PairInteraction, Particle, System,
    UnitCell, Vector3D,
};
use gumol_sim::md::{ConstraintPolicy, Integrator, VelocityVerlet};
use serde_json::Value;

fn reference() -> Value {
    serde_json::from_str(include_str!(
        "../research-results/20261030-sod3-cxcr4/gates/20261105/dispersion/settle-lj-reference.json"
    ))
    .expect("reference JSON")
}

fn component(data: &Value, i: usize, j: usize) -> f64 {
    data[i][j].as_f64().expect("numeric component")
}

fn system_from_reference(input: &Value) -> System {
    let names = ["O", "H", "H", "X"];
    let mut particles = Vec::new();
    for (i, name) in names.iter().enumerate() {
        let mut particle = Particle::new(*name);
        particle.mass = input["masses_u"][i].as_f64().unwrap();
        // nm -> Å; nm/ps -> Å/fs.
        particle.position = Vector3D::new(
            10.0 * component(&input["positions_nm"], i, 0),
            10.0 * component(&input["positions_nm"], i, 1),
            10.0 * component(&input["positions_nm"], i, 2),
        );
        particle.velocity = Vector3D::new(
            0.01 * component(&input["velocities_nm_ps"], i, 0),
            0.01 * component(&input["velocities_nm_ps"], i, 1),
            0.01 * component(&input["velocities_nm_ps"], i, 2),
        );
        particles.push(particle);
    }
    let mut water = Molecule::new(particles[0].clone());
    water.add_particle_bonded_to(0, particles[1].clone());
    water.add_particle_bonded_to(0, particles[2].clone());
    let solute = Molecule::new(particles[3].clone());
    let mut system = System::with_cell(UnitCell::cubic(30.0));
    system.add_molecule(water);
    system.add_molecule(solute);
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
    system
}

#[test]
fn forced_settle_initial_state_matches_reference_after_external_constraint_virial() {
    let reference = reference();
    let system = system_from_reference(&reference["input"]);
    let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
    let expected_energy = reference["gromacs_lj_energy_kj_mol"].as_f64().unwrap();
    assert!((energy - expected_energy).abs() < 1e-6, "energy: {energy} vs {expected_energy}");
    let forces = system.forces();
    for (i, force) in forces.iter().enumerate() {
        for j in 0..3 {
            let actual = units::to(force[j], "kJ/mol/nm").unwrap();
            let expected = component(&reference["gromacs_physical_forces_kj_mol_nm"], i, j);
            assert!((actual - expected).abs() < 1e-5, "force {i},{j}: {actual} vs {expected}");
        }
    }
    let stress = system.stress();
    let constraint = &reference["continuous_diagnostic"]["constraint_virial_kj_mol"];
    let target = &reference["gromacs_pressure_tensor_bar"];
    let mut largest_missing = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            let uncorrected = units::to(stress[i][j], "bar").unwrap();
            let correction = component(constraint, i, j) / 27.0 * 16.605_390_671_738_47;
            let expected = component(target, i, j);
            largest_missing = largest_missing.max((uncorrected - expected).abs());
            assert!(
                (uncorrected + correction - expected).abs() < 2e-5,
                "stress {i},{j}: {} vs {expected}",
                uncorrected + correction
            );
        }
    }
    assert!(largest_missing > 0.02, "reference should expose the missing virial");
}

#[test]
fn forced_settle_one_step_matches_gromacs_positions_and_velocities() {
    // Thresholds were recorded in SETTLE_DYNAMICS_PROTOCOL.md before this test.
    let reference = reference();
    let mut system = system_from_reference(&reference["input"]);
    let mut integrator =
        VelocityVerlet::new(0.1).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 3);
    integrator.setup(&mut system);
    integrator.integrate(&mut system);
    let expected = &reference["exploratory_final_frame"];
    let particles = system.particles();
    let mut max_position_error = 0.0_f64;
    let mut max_velocity_error = 0.0_f64;
    for i in 0..4 {
        for j in 0..3 {
            let expected_position = 10.0 * component(&expected["positions_nm"], i, j);
            let expected_velocity = 0.01 * component(&expected["velocities_nm_ps"], i, j);
            max_position_error =
                max_position_error.max((particles.position[i][j] - expected_position).abs());
            max_velocity_error =
                max_velocity_error.max((particles.velocity[i][j] - expected_velocity).abs());
            assert!(
                (particles.position[i][j] - expected_position).abs() < 1e-6,
                "position {i},{j}: {} vs {expected_position}",
                particles.position[i][j]
            );
            assert!(
                (particles.velocity[i][j] - expected_velocity).abs() < 1e-7,
                "velocity {i},{j}: {} vs {expected_velocity}",
                particles.velocity[i][j]
            );
        }
    }
    println!("max position error: {max_position_error:.12e} Å; max velocity error: {max_velocity_error:.12e} Å/fs");
}

#[test]
fn forced_settle_2fs_trajectory_matches_gromacs() {
    // These limits were set before comparing Gumol in SETTLE_TWOFS_PROTOCOL.md.
    let reference: Value = serde_json::from_str(include_str!(
        "../research-results/20261030-sod3-cxcr4/gates/20261105/dispersion/settle-lj-2fs-reference.json"
    ))
    .expect("2 fs reference JSON");
    let mut initial = reference["frames"][0].clone();
    initial["masses_u"] = reference["masses_u"].clone();
    let mut system = system_from_reference(&initial);
    let mut integrator =
        VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    assert_eq!(integrator.constrained_degrees_of_freedom(&system), 3);
    integrator.setup(&mut system);
    let mut max_position_error = 0.0_f64;
    let mut max_velocity_error = 0.0_f64;
    for step in 0..=100 {
        if step % 10 == 0 {
            let expected = &reference["frames"][step / 10];
            assert_eq!(expected["step"].as_u64().unwrap(), step as u64);
            let particles = system.particles();
            for i in 0..4 {
                for j in 0..3 {
                    let position = 10.0 * component(&expected["positions_nm"], i, j);
                    let velocity = 0.01 * component(&expected["velocities_nm_ps"], i, j);
                    max_position_error =
                        max_position_error.max((particles.position[i][j] - position).abs());
                    max_velocity_error =
                        max_velocity_error.max((particles.velocity[i][j] - velocity).abs());
                }
            }
        }
        if step < 100 {
            integrator.integrate(&mut system);
        }
    }
    println!("2 fs max position error: {max_position_error:.12e} Å; max velocity error: {max_velocity_error:.12e} Å/fs");
    assert!(max_position_error < 1e-5, "position limit exceeded: {max_position_error}");
    assert!(max_velocity_error < 1e-6, "velocity limit exceeded: {max_velocity_error}");
}

#[test]
fn forced_settle_impulses_match_independent_dense_reference() {
    // Limits were fixed in CONSTRAINT_IMPULSE_SETTLE_PROTOCOL.md.
    let original = reference();
    let dense: Value = serde_json::from_str(include_str!(
        "../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/constraint-impulse-settle-reference.json"
    )).expect("dense reference");
    let mut max_position = 0.0_f64;
    let mut max_velocity = 0.0_f64;
    let mut max_force = 0.0_f64;
    let mut max_virial = 0.0_f64;
    for (index, dt) in [1.0, 2.0].into_iter().enumerate() {
        for periodic in [false, true] {
            let mut system = system_from_reference(&original["input"]);
            if periodic {
                system.particles_mut().position[0][0] += 30.0;
            }
            let expected = &dense["results"][index];
            let check_forces = |system: &System, key: &str| {
                let mut maximum = 0.0_f64;
                for (atom, force) in system.forces().iter().enumerate() {
                    for axis in 0..3 {
                        let actual = units::to(force[axis], "kJ/mol/nm").unwrap();
                        let want = expected[key][atom][axis].as_f64().unwrap();
                        maximum = maximum.max((actual - want).abs());
                        assert!(
                            (actual - want).abs() < 1e-5,
                            "{key} {atom}:{axis}: {actual} vs {want}"
                        );
                    }
                }
                maximum
            };
            max_force = max_force.max(check_forces(&system, "initial_forces_kj_mol_nm"));
            let mut plain_system = system.clone();
            let mut diagnostic = VelocityVerlet::new(dt)
                .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
                .with_constraint_impulse_diagnostics();
            let mut plain =
                VelocityVerlet::new(dt).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
            diagnostic.setup(&mut system);
            plain.setup(&mut plain_system);
            diagnostic.integrate(&mut system);
            plain.integrate(&mut plain_system);
            max_force = max_force.max(check_forces(&system, "final_forces_kj_mol_nm"));
            let result = diagnostic.constraint_impulse_diagnostic().unwrap().unwrap();
            for atom in 0..system.size() {
                for axis in 0..3 {
                    let shift = if periodic && atom == 0 && axis == 0 {
                        30.0
                    } else {
                        0.0
                    };
                    let position = 10.0 * component(&expected["positions_nm"], atom, axis);
                    let velocity = 0.01 * component(&expected["velocities_nm_ps"], atom, axis);
                    let actual_position = system.particles().position[atom][axis];
                    let actual_velocity = system.particles().velocity[atom][axis];
                    max_position = max_position.max((actual_position - shift - position).abs());
                    max_velocity = max_velocity.max((actual_velocity - velocity).abs());
                    assert!((actual_position - shift - position).abs() < 1e-5);
                    assert!((actual_velocity - velocity).abs() < 1e-6);
                    assert!(
                        (actual_position - plain_system.particles().position[atom][axis]).abs()
                            < 1e-14
                    );
                    assert!(
                        (actual_velocity - plain_system.particles().velocity[atom][axis]).abs()
                            < 1e-14
                    );
                }
            }
            for (field, tensor) in [
                ("position_projection_virial_kj_mol", result.position_virial),
                ("velocity_projection_virial_kj_mol", result.velocity_virial),
                ("candidate_step_average_virial_kj_mol", result.step_average_virial),
            ] {
                for i in 0..3 {
                    for j in 0..3 {
                        let actual = units::to(tensor[i][j], "kJ/mol").unwrap();
                        let want = component(&expected[field], i, j);
                        max_virial = max_virial.max((actual - want).abs());
                        assert!(
                            (actual - want).abs() < 0.003,
                            "dt={dt} periodic={periodic} {field} {i}:{j}: {actual} vs {want}"
                        );
                    }
                }
            }
        }
    }
    eprintln!("SETTLE impulse max errors: positions_A={max_position:e} velocities_A_fs={max_velocity:e} forces_kj_mol_nm={max_force:e} virial_kj_mol={max_virial:e}");
}
