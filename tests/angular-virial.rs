// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Independent finite-strain checks for bonded contributions to stress.

use std::f64::consts::PI;

use gumol_core::units;
use gumol_core::{
    CmapGrid, CmapTerm, Harmonic, Molecule, Particle, System, Torsion, UnitCell, Vector3D,
};

fn chain() -> System {
    let positions = [
        Vector3D::new(5.0, 5.4, 5.1),
        Vector3D::new(6.33, 5.0, 5.0),
        Vector3D::new(7.15, 6.15, 5.25),
        Vector3D::new(8.55, 5.85, 4.85),
        Vector3D::new(9.35, 6.95, 5.35),
    ];
    let mut molecule = Molecule::new(Particle::with_position("C", positions[0]));
    for (i, position) in positions.iter().enumerate().skip(1) {
        molecule.add_particle_bonded_to(i - 1, Particle::with_position("C", *position));
    }
    let mut system = System::with_cell(UnitCell::cubic(30.0));
    system.add_molecule(molecule);
    system
}

fn assert_finite_strain(system: &System) {
    let actual = system.virial();
    let delta = 1e-6;
    for a in 0..3 {
        for b in 0..3 {
            let energy = |strain: f64| {
                let mut moved = system.clone();
                for position in moved.particles_mut().position.iter_mut() {
                    position[a] += strain * position[b];
                }
                moved.potential_energy()
            };
            let numerical = -(energy(delta) - energy(-delta)) / (2.0 * delta);
            assert!(
                (actual[a][b] - numerical).abs() < 2e-7 * numerical.abs().max(1.0),
                "virial[{a}][{b}]: {} vs {numerical}",
                actual[a][b]
            );
        }
    }
}

#[test]
fn angle_virial_matches_finite_strain() {
    let mut system = chain();
    system.set_indexed_angle_potential(0, 1, 2, Box::new(Harmonic { x0: 1.1, k: 2.0 }));
    assert_finite_strain(&system);
}

#[test]
fn proper_and_improper_virial_match_finite_strain() {
    let mut system = chain();
    system.set_indexed_dihedral_potential(
        0,
        1,
        2,
        3,
        Box::new(Torsion {
            k: 2.0,
            n: 2,
            delta: 0.2,
        }),
    );
    system.add_improper_dihedral(
        1,
        2,
        3,
        4,
        Box::new(Torsion {
            k: 0.7,
            n: 1,
            delta: 0.8,
        }),
    );
    assert_finite_strain(&system);
}

#[test]
fn cmap_virial_matches_finite_strain() {
    let mut system = chain();
    let count = 24;
    let step = 2.0 * PI / count as f64;
    let mut energies = Vec::new();
    for j in 0..count {
        let psi = -PI + j as f64 * step;
        for i in 0..count {
            let phi = -PI + i as f64 * step;
            energies.push(phi.cos() * (0.5 + 0.25 * psi.cos()));
        }
    }
    let grid = CmapGrid::periodic(-PI, step, count, -PI, step, count, energies).unwrap();
    let grid = system.add_cmap_grid(grid);
    system.add_cmap_term(CmapTerm {
        phi: [0, 1, 2, 3],
        psi: [1, 2, 3, 4],
        grid,
    });
    assert_finite_strain(&system);
}

#[test]
fn bonded_virial_is_invariant_under_periodic_atom_images() {
    let mut system = chain();
    system.set_indexed_angle_potential(0, 1, 2, Box::new(Harmonic { x0: 1.1, k: 2.0 }));
    system.set_indexed_dihedral_potential(
        0,
        1,
        2,
        3,
        Box::new(Torsion {
            k: 2.0,
            n: 2,
            delta: 0.2,
        }),
    );
    system.add_improper_dihedral(
        1,
        2,
        3,
        4,
        Box::new(Torsion {
            k: 0.7,
            n: 1,
            delta: 0.8,
        }),
    );
    let before = system.virial();
    system.particles_mut().position[0][0] += 30.0;
    system.particles_mut().position[4][1] -= 30.0;
    let after = system.virial();
    for i in 0..3 {
        for j in 0..3 {
            assert!((before[i][j] - after[i][j]).abs() < 1e-11);
        }
    }
}

#[test]
fn angle_and_torsion_stress_match_gromacs() {
    // Independently generated with GROMACS 2024.5 double precision using
    // the angular.{top,gro,mdp} files in the study's dispersion record.
    let mut system = chain();
    system.set_indexed_angle_potential(
        0,
        1,
        2,
        Box::new(Harmonic {
            x0: 1.1,
            k: units::from(100.0, "kJ/mol").unwrap(),
        }),
    );
    system.set_indexed_dihedral_potential(
        0,
        1,
        2,
        3,
        Box::new(Torsion {
            k: units::from(7.0, "kJ/mol").unwrap(),
            n: 2,
            delta: 0.2,
        }),
    );
    let energy = units::to(system.potential_energy(), "kJ/mol").unwrap();
    assert!((energy - 44.111_247_971_493).abs() < 1e-8);
    let expected = [
        [-36.322_714_316_976, -27.242_732_565_538, -5.692_010_823_661],
        [-27.242_732_565_538, 34.113_329_726_540, 7.667_056_841_955],
        [-5.692_010_823_661, 7.667_056_841_955, 2.209_386_373_298],
    ];
    let stress = system.stress();
    for i in 0..3 {
        for j in 0..3 {
            let actual = units::to(stress[i][j], "bar").unwrap();
            // Independent unit-conversion constants produce a few microbar of
            // difference even when the energy in kJ/mol agrees.
            assert!(
                (actual - expected[i][j]).abs() < 2e-5,
                "stress[{i}][{j}]: {actual} vs {}",
                expected[i][j]
            );
        }
    }
}
