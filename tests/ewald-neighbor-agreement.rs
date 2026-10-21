// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Verify that Ewald real-space summation via a cell-linked neighbor list
//! matches the direct O(N²) implementation on identical configurations.

use approx::assert_relative_eq;
use gumol::energy::{Ewald, PairRestriction};
use gumol::sys::{Molecule, Particle, System, UnitCell};
use gumol::Vector3D;

fn random_charged_lattice(n_side: usize, spacing: f64, cell_length: f64) -> System {
    let mut system = System::with_cell(UnitCell::cubic(cell_length));
    let n = n_side * n_side * n_side;
    for i in 0..n {
        let x = (i % n_side) as f64 * spacing;
        let y = ((i / n_side) % n_side) as f64 * spacing;
        let z = (i / (n_side * n_side)) as f64 * spacing;
        let mut particle = Particle::new(if i % 2 == 0 { "Na" } else { "Cl" });
        particle.charge = if i % 2 == 0 { 1.0 } else { -1.0 };
        particle.position = Vector3D::new(x, y, z);
        system.add_molecule(Molecule::new(particle));
    }
    system
}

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

fn assert_ewald_real_space_paths_agree(system: &System, ewald: &Ewald) {
    let e_direct = ewald.real_space_energy_direct(system);
    let e_nl = ewald.real_space_energy_with_neighbor_list(system);
    assert_relative_eq!(e_direct, e_nl, epsilon = 1e-10);
    let gen_after_energy = ewald.neighbor_list_generation().expect("neighbor list cached");

    let mut forces_direct = vec![Vector3D::zero(); system.size()];
    let mut forces_nl = vec![Vector3D::zero(); system.size()];
    ewald.real_space_forces_direct(system, &mut forces_direct);
    ewald.real_space_forces_with_neighbor_list(system, &mut forces_nl);
    assert_eq!(
        ewald.neighbor_list_generation(),
        Some(gen_after_energy),
        "Ewald should reuse cached neighbor list for forces on the same configuration"
    );
    for (direct, nl) in forces_direct.iter().zip(forces_nl.iter()) {
        assert_relative_eq!(direct[0], nl[0], epsilon = 1e-10);
        assert_relative_eq!(direct[1], nl[1], epsilon = 1e-10);
        assert_relative_eq!(direct[2], nl[2], epsilon = 1e-10);
    }

    let virial_direct = ewald.real_space_atomic_virial_direct(system);
    let virial_nl = ewald.real_space_atomic_virial_with_neighbor_list(system);
    assert_eq!(
        ewald.neighbor_list_generation(),
        Some(gen_after_energy),
        "Ewald should reuse cached neighbor list for virial on the same configuration"
    );
    for i in 0..3 {
        for j in 0..3 {
            assert_relative_eq!(virial_direct[i][j], virial_nl[i][j], epsilon = 1e-10);
        }
    }
}

#[test]
fn nacl_pair() {
    let mut system = System::with_cell(UnitCell::cubic(20.0));
    let mut cl = Particle::new("Cl");
    cl.charge = -1.0;
    cl.position = Vector3D::new(0.0, 0.0, 0.0);
    let mut na = Particle::new("Na");
    na.charge = 1.0;
    na.position = Vector3D::new(1.5, 0.0, 0.0);
    system.add_molecule(Molecule::new(cl));
    system.add_molecule(Molecule::new(na));

    assert_ewald_real_space_paths_agree(&system, &Ewald::new(8.0, 10, None));
}

#[test]
fn small_lattice() {
    assert_ewald_real_space_paths_agree(
        &random_charged_lattice(3, 3.0, 20.0),
        &Ewald::new(10.0, 8, None),
    );
}

#[test]
fn medium_lattice() {
    assert_ewald_real_space_paths_agree(
        &random_charged_lattice(5, 2.5, 30.0),
        &Ewald::new(12.0, 8, None),
    );
}

#[test]
fn triclinic_cell() {
    assert_ewald_real_space_paths_agree(&triclinic_charged_system(), &Ewald::new(9.0, 8, None));
}

#[test]
fn with_alpha_and_restrictions() {
    let system = random_charged_lattice(3, 3.0, 20.0);
    let mut ewald = Ewald::new(10.0, 8, std::f64::consts::PI / 10.0 * 0.35);
    ewald.set_restriction(PairRestriction::InterMolecular);
    assert_ewald_real_space_paths_agree(&system, &ewald);
}
