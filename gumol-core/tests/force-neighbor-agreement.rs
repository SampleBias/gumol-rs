// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Verify that neighbor-list pair forces match the O(N²) fallback.

use approx::assert_relative_eq;
use gumol_core::sys::compute::{Compute, Forces};
use gumol_core::sys::{Molecule, NeighborList, Particle, System, UnitCell};
use gumol_core::{Harmonic, LennardJones, NullPotential, PairInteraction, Vector3D};
use gumol_core::units;

fn lj_lattice(n_side: usize, spacing: f64, cell_length: f64, cutoff: f64) -> System {
    let mut system = System::with_cell(UnitCell::cubic(cell_length));
    let n = n_side * n_side * n_side;
    for i in 0..n {
        let x = (i % n_side) as f64 * spacing;
        let y = ((i / n_side) % n_side) as f64 * spacing;
        let z = (i / (n_side * n_side)) as f64 * spacing;
        let mut particle = Particle::new("Ar");
        particle.position = Vector3D::new(x, y, z);
        system.add_molecule(Molecule::new(particle));
    }

    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(
            Box::new(LennardJones {
                epsilon: units::from(1.0, "kJ/mol").unwrap(),
                sigma: units::from(3.0, "A").unwrap(),
            }),
            cutoff,
        ),
    );
    system
}

fn triclinic_lj_system(cutoff: f64) -> System {
    let cell = UnitCell::triclinic(18.0, 16.0, 14.0, 75.0, 80.0, 85.0);
    let mut system = System::with_cell(cell);
    let positions = [
        Vector3D::new(1.0, 1.5, 2.0),
        Vector3D::new(4.0, 2.5, 3.0),
        Vector3D::new(7.0, 5.0, 4.0),
        Vector3D::new(10.0, 6.0, 5.0),
        Vector3D::new(12.0, 8.0, 6.0),
        Vector3D::new(14.0, 9.0, 7.0),
    ];
    for pos in positions {
        let mut particle = Particle::new("Ar");
        particle.position = pos;
        system.add_molecule(Molecule::new(particle));
    }

    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(
            Box::new(LennardJones {
                epsilon: units::from(1.0, "kJ/mol").unwrap(),
                sigma: units::from(3.0, "A").unwrap(),
            }),
            cutoff,
        ),
    );
    system
}

fn assert_forces_agree(system: &System, cutoff: f64) {
    let mut with_nl = system.clone();
    with_nl.set_neighbor_list(NeighborList::new(cutoff));
    with_nl.update_neighbor_list();

    let mut without_nl = system.clone();
    without_nl.clear_neighbor_list();

    let forces_direct = Forces.compute(&without_nl);
    let forces_nl = Forces.compute(&with_nl);

    for (direct, nl) in forces_direct.iter().zip(forces_nl.iter()) {
        assert_relative_eq!(direct[0], nl[0], epsilon = 1e-10);
        assert_relative_eq!(direct[1], nl[1], epsilon = 1e-10);
        assert_relative_eq!(direct[2], nl[2], epsilon = 1e-10);
    }
}

#[test]
fn small_lattice() {
    assert_forces_agree(&lj_lattice(3, 3.0, 20.0, 10.0), 10.0);
}

#[test]
fn medium_lattice() {
    assert_forces_agree(&lj_lattice(5, 2.5, 30.0, 12.0), 12.0);
}

#[test]
fn triclinic_cell() {
    assert_forces_agree(&triclinic_lj_system(6.0), 6.0);
}

#[test]
fn with_bonded_exclusions() {
    let mut system = System::with_cell(UnitCell::cubic(20.0));
    for i in 0..4 {
        let mut particle = Particle::new("F");
        particle.position = Vector3D::new(i as f64, 0.0, 0.0);
        system.add_molecule(Molecule::new(particle));
    }
    assert!(system.add_bond(0, 1).is_empty());
    assert!(system.add_bond(1, 2).is_empty());
    assert!(system.add_bond(2, 3).is_empty());

    system.set_pair_potential(
        ("F", "F"),
        PairInteraction::new(
            Box::new(LennardJones {
                epsilon: units::from(1.0, "kJ/mol").unwrap(),
                sigma: units::from(3.0, "A").unwrap(),
            }),
            8.0,
        ),
    );
    system.set_bond_potential(
        ("F", "F"),
        Box::new(Harmonic {
            k: units::from(100.0, "kJ/mol/A^2").unwrap(),
            x0: units::from(1.0, "A").unwrap(),
        }),
    );
    system.set_pair_potential(("H", "O"), PairInteraction::new(Box::new(NullPotential), 0.0));

    assert_forces_agree(&system, 8.0);
}
