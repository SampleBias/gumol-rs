// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Verify that Smooth Particle-Mesh Ewald (`--features pme`) reproduces the
//! classical [`Ewald`] reference for energy, forces and the atomic virial on
//! small charged systems.
//!
//! This mirrors `tests/ewald-neighbor-agreement.rs`: it pins PME to a
//! sufficiently fine grid and high interpolation order, and Ewald to a
//! sufficiently large `kmax`, so that both are converged to the same physical
//! reciprocal-space limit.

#![cfg(feature = "pme")]

use approx::assert_relative_eq;
use gumol::energy::{CoulombicPotential, Ewald, GlobalPotential, PairRestriction, Pme, SharedEwald, SharedPme};
use gumol::sys::{Molecule, Particle, System, UnitCell};
use gumol::Vector3D;

/// A small NaCl-style lattice of alternating unit charges.
fn charged_lattice(n_side: usize, spacing: f64, cell_length: f64) -> System {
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

/// A handful of off-lattice charges of mixed magnitude.
fn charged_cluster() -> System {
    let mut system = System::with_cell(UnitCell::cubic(24.0));
    let data = [
        (Vector3D::new(2.0, 2.0, 2.0), 1.0),
        (Vector3D::new(5.0, 3.0, 2.5), -1.0),
        (Vector3D::new(3.5, 6.0, 4.0), 0.5),
        (Vector3D::new(7.0, 5.0, 6.5), -0.5),
        (Vector3D::new(4.0, 8.0, 3.0), 1.0),
        (Vector3D::new(8.5, 7.5, 8.0), -1.0),
        (Vector3D::new(11.0, 4.0, 9.0), 0.5),
        (Vector3D::new(6.0, 10.0, 11.0), -0.5),
    ];
    for (position, charge) in data {
        let mut particle = Particle::new("ion");
        particle.position = position;
        particle.charge = charge;
        system.add_molecule(Molecule::new(particle));
    }
    system
}

/// Assert that PME and Ewald agree on energy, forces and the atomic virial.
fn assert_pme_matches_ewald(
    system: &System,
    cutoff: f64,
    kmax: usize,
    spacing: f64,
    order: usize,
    restriction: Option<PairRestriction>,
) {
    let mut ewald = SharedEwald::new(Ewald::new(cutoff, kmax, None));
    let mut pme = SharedPme::new(Pme::new(cutoff, spacing, order, None));
    if let Some(restriction) = restriction {
        ewald.set_restriction(restriction);
        pme.set_restriction(restriction);
    }

    let e_ewald = ewald.energy(system);
    let e_pme = pme.energy(system);
    assert_relative_eq!(e_ewald, e_pme, max_relative = 1e-4);

    let mut forces_ewald = vec![Vector3D::zero(); system.size()];
    let mut forces_pme = vec![Vector3D::zero(); system.size()];
    ewald.forces(system, &mut forces_ewald);
    pme.forces(system, &mut forces_pme);

    // Scale the force tolerance by the largest force magnitude present.
    let max_force = forces_ewald
        .iter()
        .map(|f| f.norm())
        .fold(0.0_f64, f64::max)
        .max(1.0);
    for (a, b) in forces_ewald.iter().zip(forces_pme.iter()) {
        for dim in 0..3 {
            assert_relative_eq!(a[dim], b[dim], epsilon = 1e-3 * max_force);
        }
    }

    let virial_ewald = ewald.atomic_virial(system);
    let virial_pme = pme.atomic_virial(system);
    let max_virial = (0..3)
        .flat_map(|i| (0..3).map(move |j| (i, j)))
        .map(|(i, j)| virial_ewald[i][j].abs())
        .fold(0.0_f64, f64::max)
        .max(1.0);
    for i in 0..3 {
        for j in 0..3 {
            assert_relative_eq!(virial_ewald[i][j], virial_pme[i][j], epsilon = 1e-3 * max_virial);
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

    assert_pme_matches_ewald(&system, 8.0, 12, 0.5, 8, None);
}

#[test]
fn cluster() {
    assert_pme_matches_ewald(&charged_cluster(), 9.0, 14, 0.5, 8, None);
}

#[test]
fn small_lattice() {
    assert_pme_matches_ewald(&charged_lattice(3, 3.0, 20.0), 9.0, 12, 0.5, 8, None);
}

#[test]
fn medium_lattice() {
    assert_pme_matches_ewald(&charged_lattice(4, 2.5, 24.0), 10.0, 12, 0.5, 8, None);
}

#[test]
fn with_explicit_alpha() {
    let system = charged_cluster();
    let alpha = std::f64::consts::PI / 9.0 * 0.9;
    let ewald = SharedEwald::new(Ewald::new(9.0, 14, alpha));
    let pme = SharedPme::new(Pme::new(9.0, 0.5, 8, alpha));

    let e_ewald = ewald.energy(&system);
    let e_pme = pme.energy(&system);
    assert_relative_eq!(e_ewald, e_pme, max_relative = 1e-4);
}

#[test]
fn water_with_exclusions() {
    // Bonded water with intramolecular exclusions must agree between the two
    // reciprocal-space methods (the excluded-pair correction lives in the
    // shared real-space path).
    let mut system = System::with_cell(UnitCell::cubic(20.0));
    let mut oxygen = Particle::new("O");
    oxygen.charge = -0.8476;
    oxygen.position = Vector3D::new(0.0, 0.0, 0.0);
    let mut h1 = Particle::new("H");
    h1.charge = 0.4238;
    h1.position = Vector3D::new(-0.7, -0.7, 0.3);
    let mut h2 = Particle::new("H");
    h2.charge = 0.4238;
    h2.position = Vector3D::new(0.3, -0.3, -0.8);
    let mut molecule = Molecule::new(oxygen);
    molecule.add_particle_bonded_to(0, h1);
    molecule.add_particle_bonded_to(0, h2);
    system.add_molecule(molecule);

    assert_pme_matches_ewald(&system, 8.0, 12, 0.5, 8, Some(PairRestriction::InterMolecular));
}
