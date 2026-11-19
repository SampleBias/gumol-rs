// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use gumol_core::{AtomLabel, Matrix3, Molecule, Particle, System, UnitCell, Vector3D};

use super::element::{atomic_number, from_name, vdw_radius};
use super::geometry::{block_means, fluctuation, pair_distance, radius_of_gyration};
use super::hbond::{self, MAX_DISTANCE, MIN_ANGLE_DEGREES};
use super::kabsch::align;
use super::sasa::{self, PROBE_RADIUS};
use super::*;

fn positions_of(points: &[Vector3D]) -> Vec<Vector3D> {
    points.to_vec()
}

#[test]
fn rigid_motion_has_zero_fitted_rmsd_and_a_large_unfitted_distance() {
    let reference = vec![
        Vector3D::new(0.0, 0.0, 0.0),
        Vector3D::new(1.0, 0.0, 0.0),
        Vector3D::new(0.2, 1.1, 0.0),
        Vector3D::new(0.1, 0.2, 0.9),
    ];
    let rotation = Matrix3::rotation(&Vector3D::new(0.2, 0.7, 0.1), 1.2);
    let shift = Vector3D::new(3.0, -4.0, 5.0);
    let mobile: Vec<Vector3D> = reference.iter().map(|point| rotation * *point + shift).collect();
    let fitted = align(&mobile, &reference).expect("fit");
    assert!(fitted.rmsd < 1.0e-8, "fitted {}", fitted.rmsd);
    let mut unfitted = 0.0;
    for (moved, original) in mobile.iter().zip(&reference) {
        unfitted += (*moved - *original).norm2();
    }
    unfitted = (unfitted / reference.len() as f64).sqrt();
    assert!(unfitted > 1.0, "unfitted {unfitted}");
}

#[test]
fn collinear_fit_preserves_distances_under_rotation() {
    for i in 1..=40 {
        let t = f64::from(i);
        let axis = Vector3D::new((t * 1.2).sin(), (t * 0.7).cos(), (t * 0.9).sin());
        let reference = vec![-axis, Vector3D::zero(), axis];
        let rotation = Matrix3::rotation(&Vector3D::new(0.2, 0.7, 0.1), t * 0.23);
        let mobile: Vec<_> = reference.iter().map(|point| rotation * *point).collect();
        let fitted = align(&mobile, &reference).unwrap();
        assert!(fitted.rmsd < 1e-8, "case {i}: fitted {}", fitted.rmsd);
    }
}

#[test]
fn fluctuation_about_the_mean_ignores_a_shared_rigid_motion() {
    let reference = vec![
        Vector3D::new(0.0, 0.0, 0.0),
        Vector3D::new(1.0, 0.0, 0.0),
        Vector3D::new(0.0, 1.0, 0.0),
        Vector3D::new(0.0, 0.0, 1.0),
    ];
    let rotation = Matrix3::rotation(&Vector3D::new(1.0, 0.0, 0.0), 0.4);
    let moved: Vec<Vector3D> = reference
        .iter()
        .map(|point| rotation * *point + Vector3D::new(2.0, 0.0, 0.0))
        .collect();
    let first = align(&reference, &reference).unwrap().coordinates;
    let second = align(&moved, &reference).unwrap().coordinates;
    let values = fluctuation(&[first, second]).unwrap();
    assert!(values.iter().all(|value| *value < 1.0e-8), "{values:?}");
}

#[test]
fn radius_of_gyration_of_two_equal_masses_is_half_their_separation() {
    let mut system = System::new();
    let mut left = Particle::with_position("C", Vector3D::new(0.0, 0.0, 0.0));
    left.mass = 12.0;
    let mut right = Particle::with_position("C", Vector3D::new(4.0, 0.0, 0.0));
    right.mass = 12.0;
    system.add_molecule(Molecule::new(left));
    system.add_molecule(Molecule::new(right));
    let value = radius_of_gyration(&system, &[0, 1]).unwrap();
    assert!((value - 2.0).abs() < 1.0e-12, "{value}");
}

#[test]
fn named_distance_uses_the_minimum_image() {
    let mut system = System::with_cell(UnitCell::cubic(10.0));
    system.add_molecule(Molecule::new(Particle::with_position("C", Vector3D::new(0.2, 0.0, 0.0))));
    system.add_molecule(Molecule::new(Particle::with_position("C", Vector3D::new(9.8, 0.0, 0.0))));
    let distance = pair_distance_of(&system);
    assert!((distance - 0.4).abs() < 1.0e-12, "{distance}");
}

#[test]
fn analysis_rejects_nonfinite_coordinates_and_overflowed_scalars() {
    let mut system = System::new();
    system.add_molecule(Molecule::new(Particle::with_position("C", [0.0, 0.0, 0.0].into())));
    system.add_molecule(Molecule::new(Particle::with_position("C", [1.0, 0.0, 0.0].into())));
    let resolved = ResolvedAnalysis {
        selections: BTreeMap::new(),
        scalars: vec![ResolvedScalar::Distance {
            name: "pair".into(),
            first: 0,
            second: 1,
        }],
        fluctuations: Vec::new(),
    };
    let reference = reference_frame(&system);
    let fluctuation = ResolvedFluctuation {
        name: "f".into(),
        selection: "all".into(),
        indices: vec![0, 1],
    };
    system.particles_mut().position[1][0] = f64::NAN;
    assert!(scalars(&system, &resolved, &reference).is_err());
    assert!(fluctuation_frame(&system, &fluctuation, &reference).is_err());

    system.particles_mut().position[1][0] = 1.0e200;
    assert!(scalars(&system, &resolved, &reference).is_err());
}

fn pair_distance_of(system: &System) -> f64 {
    pair_distance(&system.cell, system.particles().position[0], system.particles().position[1])
}

#[test]
fn hydrogen_bond_accepts_the_boundary_and_rejects_a_carbon_donor() {
    let mut system = System::with_cell(UnitCell::cubic(20.0));
    let mut donor = Particle::with_position("O", Vector3D::new(0.0, 0.0, 0.0));
    donor.mass = 16.0;
    let mut hydrogen = Particle::with_position("H", Vector3D::new(1.0, 0.0, 0.0));
    hydrogen.mass = 1.008;
    let mut molecule = Molecule::new(donor);
    molecule.add_particle_bonded_to(0, hydrogen);
    system.add_molecule(molecule);
    let acceptor = Particle::with_position("O", Vector3D::new(MAX_DISTANCE, 0.0, 0.0));
    system.add_molecule(Molecule::new(acceptor));
    assert_eq!(hbond::count(&system, &[0, 1, 2]).unwrap(), 1);

    system.particles_mut().position[2] = Vector3D::new(MAX_DISTANCE + 0.01, 0.0, 0.0);
    assert_eq!(hbond::count(&system, &[0, 1, 2]).unwrap(), 0);

    system.particles_mut().position[2] = Vector3D::new(1.0, 2.0, 0.0);
    assert_eq!(hbond::count(&system, &[0, 1, 2]).unwrap(), 0);

    system.particles_mut().name[0] = "C".into();
    system.particles_mut().position[2] = Vector3D::new(1.0 + 2.0, 0.0, 0.0);
    assert_eq!(hbond::count(&system, &[0, 1, 2]).unwrap(), 0);
    assert!((MIN_ANGLE_DEGREES - 120.0).abs() < 1.0e-12);
}

#[test]
fn hydrogen_bond_at_exactly_120_degrees_counts() {
    let mut system = System::with_cell(UnitCell::cubic(30.0));
    let mut donor = Particle::with_position("N", Vector3D::new(-1.0, 0.0, 0.0));
    donor.mass = 14.0;
    let mut hydrogen = Particle::with_position("H", Vector3D::zero());
    hydrogen.mass = 1.008;
    let mut molecule = Molecule::new(donor);
    molecule.add_particle_bonded_to(0, hydrogen);
    system.add_molecule(molecule);
    system.add_molecule(Molecule::new(Particle::with_position(
        "O",
        Vector3D::new(1.0, 3.0_f64.sqrt(), 0.0),
    )));
    assert_eq!(hbond::count(&system, &[0, 1, 2]).unwrap(), 1);
    hbond::validate_triplet(&system, 0, 1, 2).unwrap();
    assert!(hbond::triplet_present(&system, 0, 1, 2).unwrap());
}

#[test]
fn explicit_hbond_triplet_checks_topology_and_periodic_geometry() {
    let mut system = System::with_cell(UnitCell::cubic(20.0));
    let mut molecule = Molecule::new(Particle::with_position("O", [19.0, 0.0, 0.0].into()));
    molecule.add_particle_bonded_to(0, Particle::with_position("H", [0.0, 0.0, 0.0].into()));
    system.add_molecule(molecule);
    system.add_molecule(Molecule::new(Particle::with_position("O", [2.5, 0.0, 0.0].into())));
    assert!(hbond::validate_triplet(&system, 0, 1, 2).is_ok());
    assert!(hbond::triplet_present(&system, 0, 1, 2).unwrap());
    system.particles_mut().position[2] = [2.51, 0.0, 0.0].into();
    assert!(!hbond::triplet_present(&system, 0, 1, 2).unwrap());
    system.particles_mut().position[2] = [0.0, 2.0, 0.0].into();
    assert!(!hbond::triplet_present(&system, 0, 1, 2).unwrap());
    system.particles_mut().position[2] = [0.0, 0.0, 0.0].into();
    assert!(hbond::triplet_present(&system, 0, 1, 2).is_err());
    system.particles_mut().position[2] = [f64::NAN, 0.0, 0.0].into();
    assert!(hbond::triplet_present(&system, 0, 1, 2).is_err());
    assert!(hbond::validate_triplet(&system, 0, 1, 3).is_err());
    assert!(hbond::validate_triplet(&system, 0, 1, 0).is_err());
    assert!(hbond::validate_triplet(&system, 2, 1, 0).is_err());
    system.particles_mut().name[2] = "C".into();
    assert!(hbond::validate_triplet(&system, 0, 1, 2).is_err());
}

#[test]
fn explicit_hbond_triplet_rejects_nearby_covalent_acceptor() {
    let mut molecule = Molecule::new(Particle::new("O"));
    molecule.add_particle_bonded_to(0, Particle::new("H"));
    molecule.add_particle_bonded_to(0, Particle::new("C"));
    molecule.add_particle_bonded_to(2, Particle::new("O"));
    let mut system = System::new();
    system.add_molecule(molecule);
    assert!(hbond::validate_triplet(&system, 0, 1, 3).is_err());
}

#[test]
fn isolated_carbon_sasa_is_the_expanded_sphere() {
    let mut system = System::new();
    system.add_molecule(Molecule::new(Particle::with_position("C", Vector3D::zero())));
    let radius = vdw_radius(atomic_number(&system, 0)) + PROBE_RADIUS;
    let exact = 4.0 * std::f64::consts::PI * radius * radius;
    let value = sasa::area(&system, &[0], PROBE_RADIUS, 64).unwrap();
    assert!((value - exact).abs() < 1.0e-10, "{value} vs {exact}");
    assert!((vdw_radius(6) - 1.70).abs() < 1.0e-12);
}

#[test]
fn alpha_carbon_name_is_carbon_and_calcium_symbol_is_not() {
    assert_eq!(from_name("CA"), 6);
    assert_eq!(from_name("Ca"), 20);
    assert_eq!(from_name("CT"), 6);
    assert_eq!(from_name("OH"), 8);
}

#[test]
fn overlapping_spheres_match_the_spherical_cap_formula() {
    let mut system = System::new();
    let distance = 4.0;
    system.add_molecule(Molecule::new(Particle::with_position("C", Vector3D::zero())));
    system.add_molecule(Molecule::new(Particle::with_position(
        "C",
        Vector3D::new(distance, 0.0, 0.0),
    )));
    let radius = 1.70 + PROBE_RADIUS;
    let plane = (distance * distance + radius * radius - radius * radius) / (2.0 * distance);
    let cap = radius - plane;
    let exposed =
        4.0 * std::f64::consts::PI * radius * radius - 2.0 * std::f64::consts::PI * radius * cap;
    let exact = 2.0 * exposed;
    let value = sasa::area(&system, &[0, 1], PROBE_RADIUS, 4096).unwrap();
    let relative = (value - exact).abs() / exact;
    assert!(relative < 0.01, "{value} vs {exact} relative {relative}");
}

#[test]
fn block_means_keep_a_short_final_block() {
    let times = [0.0, 5.0e5, 1.0e6, 1.5e6];
    let rows = vec![vec![1.0], vec![3.0], vec![5.0], vec![7.0]];
    let blocks = block_means(&times, &rows, 1.0e6).unwrap();
    assert_eq!(blocks.len(), 2);
    assert!((blocks[0].means[0] - 2.0).abs() < 1.0e-12);
    assert_eq!(blocks[0].samples, 2);
    assert!((blocks[1].means[0] - 6.0).abs() < 1.0e-12);
    assert!((blocks[1].start_fs - 1.0e6).abs() < 1.0e-6);
}

#[test]
fn calpha_selection_uses_the_chemical_label_not_the_force_field_type() {
    let mut system = System::new();
    system.add_molecule(Molecule::new(Particle::with_position("CX", Vector3D::zero())));
    system.add_molecule(Molecule::new(Particle::with_position("N", Vector3D::new(1.0, 0.0, 0.0))));
    let mut carbon = AtomLabel::unknown();
    carbon.atom = "CA".into();
    carbon.residue = "ALA".into();
    carbon.residue_number = 4;
    carbon.atomic_number = 6;
    let mut nitrogen = AtomLabel::unknown();
    nitrogen.atom = "N".into();
    nitrogen.residue = "ALA".into();
    nitrogen.residue_number = 4;
    nitrogen.atomic_number = 7;
    system.set_atom_labels(vec![carbon, nitrogen]);
    let query = SelectionQuery {
        name: "calpha".into(),
        all: false,
        indices: Vec::new(),
        atoms: vec!["CA".into()],
        particle_names: Vec::new(),
        residues: vec!["ALA".into()],
        residue_numbers: vec![4],
        elements: vec!["C".into()],
    };
    assert_eq!(query.resolve(&system).unwrap(), vec![0]);
}

#[test]
fn first_frame_rmsd_is_zero_and_a_local_move_is_not() {
    let mut system = System::new();
    for point in [
        Vector3D::new(0.0, 0.0, 0.0),
        Vector3D::new(1.0, 0.0, 0.0),
        Vector3D::new(0.0, 1.0, 0.0),
        Vector3D::new(0.0, 0.0, 1.0),
    ] {
        let mut particle = Particle::with_position("C", point);
        particle.mass = 12.0;
        system.add_molecule(Molecule::new(particle));
    }
    let plan = AnalysisPlan {
        timestep_fs: 2.0,
        block_fs: 1.0e6,
        selections: vec![SelectionQuery {
            name: "all".into(),
            all: true,
            indices: Vec::new(),
            atoms: Vec::new(),
            particle_names: Vec::new(),
            residues: Vec::new(),
            residue_numbers: Vec::new(),
            elements: Vec::new(),
        }],
        observables: vec![
            Observable {
                name: "rmsd".into(),
                kind: ObservableKind::Rmsd {
                    selection: "all".into(),
                },
            },
            Observable {
                name: "rg".into(),
                kind: ObservableKind::Rg {
                    selection: "all".into(),
                },
            },
        ],
    };
    let resolved = resolve(&plan, &system).unwrap();
    let reference = reference_frame(&system);
    let initial = scalars(&system, &resolved, &reference).unwrap();
    assert!(initial[0] < 1.0e-8, "rmsd {}", initial[0]);
    system.particles_mut().position[3] += Vector3D::new(0.0, 0.0, 0.5);
    let moved = scalars(&system, &resolved, &reference).unwrap();
    assert!(moved[0] > 0.05, "moved rmsd {}", moved[0]);
    let _ = positions_of(&reference);
}
