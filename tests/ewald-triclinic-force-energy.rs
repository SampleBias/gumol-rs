// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! F3: triclinic Ewald real-space energy/force geometry uses consistent
//! minimum-image distances (finite-difference check on the integration path).

use approx::assert_relative_eq;
use gumol::energy::Ewald;
use gumol::{Molecule, Particle, System, UnitCell, Vector3D};

fn triclinic_charged_system() -> System {
    let cell = UnitCell::triclinic(18.0, 16.0, 14.0, 75.0, 80.0, 85.0);
    let mut system = System::with_cell(cell);
    let positions = [
        Vector3D::new(1.0, 1.5, 2.0),
        Vector3D::new(4.0, 2.5, 3.0),
        Vector3D::new(7.0, 5.0, 4.0),
        Vector3D::new(10.0, 6.0, 5.0),
    ];
    let charges = [1.0, -1.0, 0.5, -0.5];
    for (pos, charge) in positions.iter().zip(charges.iter()) {
        let mut particle = Particle::new("ion");
        particle.position = *pos;
        particle.charge = *charge;
        system.add_molecule(Molecule::new(particle));
    }
    system
}

#[test]
fn triclinic_real_space_energy_force_geometry() {
    let system = triclinic_charged_system();
    let ewald = Ewald::new(9.0, 8, None);

    let energy = ewald.real_space_energy_direct(&system);
    let mut forces = vec![Vector3D::zero(); system.size()];
    ewald.real_space_forces_direct(&system, &mut forces);

    let eps = 1e-8;
    for (atom, force) in forces.iter().enumerate() {
        for (dim, component) in force.iter().enumerate() {
            let mut perturbed = system.clone();
            perturbed.particles_mut().position[atom][dim] += eps;
            let e1 = ewald.real_space_energy_direct(&perturbed);
            let force_component = -(e1 - energy) / eps;
            assert_relative_eq!(*component, force_component, epsilon = 1e-5);
        }
    }
}
