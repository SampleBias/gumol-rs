// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Verify that Wolf summation via a cell-linked neighbor list matches the
//! direct O(N²) implementation on identical configurations.

use approx::assert_relative_eq;
use gumol::energy::{CoulombicPotential, PairRestriction, Wolf};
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

fn assert_wolf_paths_agree(system: &System, wolf: &Wolf) {
    let e_direct = wolf.energy_direct(system);
    let e_nl = wolf.energy_with_neighbor_list(system);
    assert_relative_eq!(e_direct, e_nl, epsilon = 1e-10);
    let gen_after_energy = wolf.neighbor_list_generation().expect("neighbor list cached");

    let mut forces_direct = vec![Vector3D::zero(); system.size()];
    let mut forces_nl = vec![Vector3D::zero(); system.size()];
    wolf.forces_direct(system, &mut forces_direct);
    wolf.forces_with_neighbor_list(system, &mut forces_nl);
    assert_eq!(
        wolf.neighbor_list_generation(),
        Some(gen_after_energy),
        "Wolf should reuse cached neighbor list for forces on the same configuration"
    );
    for (direct, nl) in forces_direct.iter().zip(forces_nl.iter()) {
        assert_relative_eq!(direct[0], nl[0], epsilon = 1e-10);
        assert_relative_eq!(direct[1], nl[1], epsilon = 1e-10);
        assert_relative_eq!(direct[2], nl[2], epsilon = 1e-10);
    }

    assert_virial_agree(system, wolf);
    assert_eq!(
        wolf.neighbor_list_generation(),
        Some(gen_after_energy),
        "Wolf should reuse cached neighbor list for virial on the same configuration"
    );
}

fn assert_virial_agree(system: &System, wolf: &Wolf) {
    let direct = wolf.atomic_virial_direct(system);
    let nl = wolf.atomic_virial_with_neighbor_list(system);
    for i in 0..3 {
        for j in 0..3 {
            assert_relative_eq!(direct[i][j], nl[i][j], epsilon = 1e-10);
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

    assert_wolf_paths_agree(&system, &Wolf::new(8.0));
}

#[test]
fn small_lattice() {
    assert_wolf_paths_agree(&random_charged_lattice(3, 3.0, 20.0), &Wolf::new(10.0));
}

#[test]
fn medium_lattice() {
    assert_wolf_paths_agree(&random_charged_lattice(5, 2.5, 30.0), &Wolf::new(12.0));
}

#[test]
fn triclinic_cell() {
    assert_wolf_paths_agree(&triclinic_charged_system(), &Wolf::new(9.0));
}

#[test]
fn with_alpha_and_restrictions() {
    let mut system = random_charged_lattice(3, 3.0, 20.0);
    let mut wolf = Wolf::with_alpha(10.0, 0.35);
    wolf.set_restriction(PairRestriction::InterMolecular);
    assert_wolf_paths_agree(&system, &wolf);

    // Add a bonded pair inside one molecule to exercise exclusions.
    system.add_molecule(Molecule::new({
        let mut a = Particle::new("A");
        a.charge = 1.0;
        a.position = Vector3D::new(1.0, 1.0, 1.0);
        a
    }));
    system.add_molecule(Molecule::new({
        let mut b = Particle::new("B");
        b.charge = -1.0;
        b.position = Vector3D::new(1.2, 1.0, 1.0);
        b
    }));
    let bond_i = system.size() - 2;
    let bond_j = system.size() - 1;
    assert!(system.add_bond(bond_i, bond_j).is_empty());
    assert_wolf_paths_agree(&system, &wolf);
}
