// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Diagnostic for the pressure of an isolated, rotating constrained dimer.
//! The centre of mass is stationary and there are no external forces. A rigid
//! dimer's centripetal constraint virial exactly cancels its internal kinetic
//! contribution to scalar pressure. This is an analytical check, not a
//! simulation of water or an NPT validation.

use gumol_core::{
    units, DegreesOfFreedom, Harmonic, Molecule, Particle, System, UnitCell, Vector3D,
};
use gumol_sim::md::{ConstraintPolicy, Integrator, VelocityVerlet};

fn main() {
    let mut carbon = Particle::new("C");
    carbon.mass = 12.0;
    carbon.position = Vector3D::new(10.0 - 1.0 / 13.0, 10.0, 10.0);
    carbon.velocity = Vector3D::new(0.0, -0.01 / 13.0, 0.0);
    let mut hydrogen = Particle::new("H");
    hydrogen.mass = 1.0;
    hydrogen.position = Vector3D::new(10.0 + 12.0 / 13.0, 10.0, 10.0);
    hydrogen.velocity = Vector3D::new(0.0, 0.12 / 13.0, 0.0);
    let mut molecule = Molecule::new(carbon);
    molecule.add_particle_bonded_to(0, hydrogen);
    let mut system = System::with_cell(UnitCell::cubic(30.0));
    system.add_molecule(molecule);
    system.set_bond_potential(("C", "H"), Box::new(Harmonic { x0: 1.0, k: 1.0 }));
    let mut integrator =
        VelocityVerlet::new(0.01).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    let frozen = integrator.constrained_degrees_of_freedom(&system);
    assert_eq!(frozen, 1);
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(frozen);
    integrator.setup(&mut system);
    integrator.integrate(&mut system);
    let particles = system.particles();
    let v0 = particles.velocity[0];
    let v1 = particles.velocity[1];
    let r = system.nearest_image(0, 1);
    let relative_velocity = v1 - v0;
    let reduced_mass = 12.0 / 13.0;
    let constraint_virial_trace = -reduced_mass * relative_velocity.norm2();
    let correction = constraint_virial_trace / (3.0 * system.volume());
    println!("bond_length_A {:.12}", r.norm());
    println!("radial_relative_velocity_A_fs {:.12}", (r * relative_velocity) / r.norm());
    println!(
        "gumol_reported_pressure_bar {:.12}",
        units::to(system.pressure(), "bar").unwrap()
    );
    println!(
        "analytical_constraint_pressure_bar {:.12}",
        units::to(correction, "bar").unwrap()
    );
    println!(
        "analytically_corrected_pressure_bar {:.12}",
        units::to(system.pressure() + correction, "bar").unwrap()
    );
    let stress = system.stress();
    for (axis, name) in ["xx", "yy", "zz"].iter().enumerate() {
        let contribution =
            constraint_virial_trace * r[axis] * r[axis] / (r.norm2() * system.volume());
        println!("gumol_stress_{name}_bar {:.12}", units::to(stress[axis][axis], "bar").unwrap());
        println!(
            "corrected_stress_{name}_bar {:.12}",
            units::to(stress[axis][axis] + contribution, "bar").unwrap()
        );
    }
}
