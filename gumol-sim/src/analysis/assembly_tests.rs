// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use super::*;
use crate::analysis::geometry::radius_of_gyration;
use gumol_core::{Molecule, Particle, UnitCell};

fn components(xs: &[f64]) -> System {
    let mut system = System::with_cell(UnitCell::cubic(20.0));
    for &x in xs {
        let mut molecule = Molecule::new(Particle::with_position("C", [x, 1.0, 2.0].into()));
        molecule.add_particle_bonded_to(
            0,
            Particle::with_position("C", [(x + 0.4).rem_euclid(20.0), 1.2, 2.0].into()),
        );
        system.add_molecule(molecule);
    }
    system
}

fn link(first_atom: usize, second_atom: usize, max_distance: f64) -> AssemblyLink {
    AssemblyLink {
        first_atom,
        second_atom,
        max_distance,
    }
}

// Independent direct Cartesian enumeration for input positions in [0, 20).
fn brute_nearest(first: Vector3D, second: Vector3D) -> Vector3D {
    let mut best = None;
    for i in -1..=1 {
        for j in -1..=1 {
            for k in -1..=1 {
                let v = second - first
                    + Vector3D::new(f64::from(i) * 20.0, f64::from(j) * 20.0, f64::from(k) * 20.0);
                if best.as_ref().is_none_or(|old: &Vector3D| v.norm2() < old.norm2()) {
                    best = Some(v);
                }
            }
        }
    }
    best.unwrap()
}

fn assert_close(a: Vector3D, b: Vector3D) {
    assert!((a - b).norm() < 1e-9, "{a:?} != {b:?}");
}

#[test]
fn images_two_molecules_without_touching_spectator_or_source() {
    let system = components(&[19.6, 0.3, 10.0]);
    let original = system.particles().position.to_vec();
    let policy = AnchoredAssembly::new(&system, 1, &[2, 0], &[link(0, 2, 2.0)], 1.0).unwrap();
    let actual = policy.coordinates(&system).unwrap();
    assert_close(actual[0], [19.6, 1.0, 2.0].into());
    assert_close(actual[1], [20.0, 1.2, 2.0].into());
    assert_close(actual[2], [20.3, 1.0, 2.0].into());
    assert_close(actual[3], [20.7, 1.2, 2.0].into());
    assert_close(actual[2] - actual[0], brute_nearest(original[0], original[2]));
    assert_eq!(&actual[4..], &original[4..]);
    assert_eq!(system.particles().position, original);
}

#[test]
fn images_three_dimensional_boundary_crossings_against_cartesian_enumeration() {
    let mut system = components(&[19.5, 0.2, 0.7]);
    for (component, (y, z)) in [(19.6, 19.5), (0.3, 0.4), (19.9, 0.8)].into_iter().enumerate() {
        system.particles_mut().position[2 * component][1] = y;
        system.particles_mut().position[2 * component][2] = z;
        system.particles_mut().position[2 * component + 1][1] = (y + 0.2_f64).rem_euclid(20.0);
        system.particles_mut().position[2 * component + 1][2] = z;
    }
    let original = system.particles().position.to_vec();
    let links = [link(0, 2, 2.0), link(2, 4, 2.0), link(0, 4, 2.0)];
    let policy = AnchoredAssembly::new(&system, 0, &[0, 2, 4], &links, 1.0).unwrap();
    let result = policy.coordinates(&system).unwrap();
    assert_close(result[2], [20.2, 20.3, 20.4].into());
    assert_close(result[4], [20.7, 19.9, 20.8].into());
    for edge in &links {
        assert_close(
            result[edge.second_atom] - result[edge.first_atom],
            brute_nearest(original[edge.first_atom], original[edge.second_atom]),
        );
    }
    assert_eq!(system.particles().position, original);
}

#[test]
fn images_four_component_cycle_with_lattice_invariance_and_rg() {
    let system = components(&[19.2, 0.1, 1.2, 18.5, 10.0]);
    let links = [
        link(0, 2, 4.0),
        link(2, 4, 4.0),
        link(0, 6, 4.0),
        link(4, 6, 4.0),
    ];
    let policy = AnchoredAssembly::new(&system, 0, &[6, 0, 4, 2], &links, 1.0).unwrap();
    let original = system.particles().position.to_vec();
    let actual = policy.coordinates(&system).unwrap();
    for (atom, x) in [(0, 19.2), (2, 20.1), (4, 21.2), (6, 18.5)] {
        assert_close(actual[atom], [x, 1.0, 2.0].into());
    }
    for edge in &links {
        assert_close(
            actual[edge.second_atom] - actual[edge.first_atom],
            brute_nearest(original[edge.first_atom], original[edge.second_atom]),
        );
    }
    let mut baseline = system.clone();
    for (index, &position) in actual.iter().enumerate() {
        baseline.particles_mut().position[index] = position;
    }
    let indices: Vec<_> = (0..8).collect();
    let rg = radius_of_gyration(&baseline, &indices).unwrap();
    let mut translated = system.clone();
    for (component, shift) in [
        (0, [20.0, 0.0, 0.0]),
        (1, [-20.0, 20.0, 0.0]),
        (2, [0.0, -20.0, 20.0]),
        (3, [20.0, 0.0, -20.0]),
    ] {
        for atom in component * 2..component * 2 + 2 {
            translated.particles_mut().position[atom] += Vector3D::from(shift);
        }
    }
    let shifted = policy.coordinates(&translated).unwrap();
    for atom in 0..8 {
        assert_close(shifted[atom], actual[atom] + Vector3D::new(20.0, 0.0, 0.0));
        translated.particles_mut().position[atom] = shifted[atom];
    }
    assert!((radius_of_gyration(&translated, &indices).unwrap() - rg).abs() < 1e-8);
    assert_eq!(&shifted[8..], &original[8..]);
    let reversed: Vec<_> = links
        .iter()
        .rev()
        .map(|edge| link(edge.second_atom, edge.first_atom, edge.max_distance))
        .collect();
    let reordered = AnchoredAssembly::new(&system, 0, &[0, 2, 4, 6], &reversed, 1.0)
        .unwrap()
        .coordinates(&system)
        .unwrap();
    for atom in 0..8 {
        assert_close(actual[atom], reordered[atom]);
    }
    let other_root = AnchoredAssembly::new(&system, 2, &[0, 2, 4, 6], &links, 1.0)
        .unwrap()
        .coordinates(&system)
        .unwrap();
    for atom in 0..8 {
        assert_close(other_root[atom], actual[atom] - Vector3D::new(20.0, 0.0, 0.0));
    }
    assert_eq!(system.particles().position, original);
}

#[test]
fn rejects_bad_members_links_and_bounds() {
    let system = components(&[0.0, 1.0, 2.0, 3.0]);
    let good = [link(0, 2, 3.0), link(2, 4, 3.0)];
    assert!(AnchoredAssembly::new(&system, 0, &[0], &[], 1.0).is_err());
    assert!(AnchoredAssembly::new(&system, 99, &[0, 2], &good, 1.0).is_err());
    assert!(AnchoredAssembly::new(&system, 6, &[0, 2, 4], &good, 1.0).is_err());
    assert!(AnchoredAssembly::new(&system, 0, &[0, 1, 2], &good, 1.0).is_err());
    assert!(AnchoredAssembly::new(&system, 0, &[0, 2, 4], &good[..1], 1.0).is_err());
    assert!(AnchoredAssembly::new(&system, 0, &[0, 2], &[link(0, 6, 3.0)], 1.0).is_err());
    assert!(AnchoredAssembly::new(&system, 0, &[0, 2], &[link(0, 99, 3.0)], 1.0).is_err());
    assert!(AnchoredAssembly::new(&system, 0, &[0, 2], &[link(0, 1, 3.0)], 1.0).is_err());
    assert!(
        AnchoredAssembly::new(&system, 0, &[0, 2], &[link(0, 2, 3.0), link(2, 0, 2.0)], 1.0)
            .is_err()
    );
    for value in [0.0, -1.0, f64::NAN, f64::INFINITY, 10.0] {
        assert!(AnchoredAssembly::new(&system, 0, &[0, 2], &[link(0, 2, value)], 1.0).is_err());
    }
}

#[test]
fn rejects_ambiguous_broken_or_changed_frames() {
    let tie = components(&[0.0, 10.0]);
    let policy = AnchoredAssembly::new(&tie, 0, &[0, 2], &[link(0, 2, 9.0)], 1.0).unwrap();
    assert!(policy.coordinates(&tie).unwrap_err().to_string().contains("ambiguous"));
    let mut too_far = components(&[0.0, 9.0]);
    assert!(policy.coordinates(&too_far).unwrap_err().to_string().contains("maximum"));
    let overlap = components(&[0.0, 0.0]);
    assert!(policy.coordinates(&overlap).unwrap_err().to_string().contains("degenerate"));
    too_far.particles_mut().position[2][0] = f64::NAN;
    assert!(policy.coordinates(&too_far).is_err());
    too_far.particles_mut().position[2][0] = 1.0e9;
    assert!(policy.coordinates(&too_far).is_err());
    let mut changed = components(&[0.0, 1.0]);
    changed.cell = UnitCell::cubic(21.0);
    assert!(policy.coordinates(&changed).is_err());
    changed.cell = UnitCell::triclinic(20.0, 20.0, 20.0, 80.0, 90.0, 90.0);
    assert!(policy.coordinates(&changed).is_err());
    changed.cell = UnitCell::cubic(20.0);
    let _ = changed.add_bond(0, 2);
    assert!(policy.coordinates(&changed).is_err());
}

#[test]
fn rejects_inconsistent_winding_cycle() {
    let system = components(&[0.0, 8.0, 16.0]);
    let links = [link(0, 2, 9.0), link(2, 4, 9.0), link(0, 4, 9.0)];
    let policy = AnchoredAssembly::new(&system, 0, &[0, 2, 4], &links, 1.0).unwrap();
    assert!(policy.coordinates(&system).unwrap_err().to_string().contains("cycle"));
}

#[test]
fn rejects_conflicting_atom_pairs_between_the_same_components() {
    let system = components(&[0.0, 9.9]);
    let links = [link(0, 2, 9.99), link(0, 3, 9.99)];
    let policy = AnchoredAssembly::new(&system, 0, &[0, 2], &links, 1.0).unwrap();
    assert!(policy.coordinates(&system).unwrap_err().to_string().contains("cycle"));
}
