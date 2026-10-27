// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::f64::consts::PI;

use gumol_core::{
    BondedMetalSite, Molecule, Particle, ReducedCuZnLigands, System, Vector3D, CU_ND1_R0,
    CU_NE2_ND1_DEGREES, CU_NE2_NE2_DEGREES, CU_NE2_R0, ZN_ND1_ND1_DEGREES, ZN_ND1_R0, ZN_OD1_R0,
};

use crate::md::MolecularDynamics;
use crate::Propagator;

fn ligands() -> ReducedCuZnLigands {
    ReducedCuZnLigands {
        copper: 0,
        zinc: 1,
        copper_nd1: 2,
        copper_ne2: [3, 4],
        zinc_nd1: [5, 6, 7],
        zinc_od1: 8,
    }
}

fn copper_ligand_positions(nd1_distance: f64) -> [Vector3D; 3] {
    let polar = CU_NE2_ND1_DEGREES * PI / 180.0;
    let mutual = CU_NE2_NE2_DEGREES * PI / 180.0;
    let cos_phi = (mutual.cos() - polar.cos().powi(2)) / polar.sin().powi(2);
    let phi = cos_phi.acos();
    let ne_a = Vector3D::new(CU_NE2_R0 * polar.sin(), 0.0, CU_NE2_R0 * polar.cos());
    let ne_b = Vector3D::new(
        CU_NE2_R0 * polar.sin() * phi.cos(),
        CU_NE2_R0 * polar.sin() * phi.sin(),
        CU_NE2_R0 * polar.cos(),
    );
    [Vector3D::new(0.0, 0.0, nd1_distance), ne_a, ne_b]
}

fn zinc_ligand_positions() -> [Vector3D; 4] {
    let mutual = ZN_ND1_ND1_DEGREES * PI / 180.0;
    let cos2 = (mutual.cos() + 0.5) / 1.5;
    let theta = cos2.sqrt().acos();
    let mut positions = [Vector3D::zero(); 4];
    for (arm, position) in positions.iter_mut().take(3).enumerate() {
        let azimuth = (arm as f64) * 2.0 * PI / 3.0;
        *position = Vector3D::new(20.0, 0.0, 0.0)
            + Vector3D::new(
                ZN_ND1_R0 * theta.sin() * azimuth.cos(),
                ZN_ND1_R0 * theta.sin() * azimuth.sin(),
                ZN_ND1_R0 * theta.cos(),
            );
    }
    positions[3] = Vector3D::new(20.0, 0.0, -ZN_OD1_R0);
    positions
}

fn site_system(nd1_distance: f64) -> System {
    let mut site = BondedMetalSite::reduced_cu_zn_sod(ligands()).expect("site");
    site.set_bond_equilibrium(2, nd1_distance).expect("equilibrium");
    let copper = copper_ligand_positions(nd1_distance);
    let zinc = zinc_ligand_positions();
    let mut molecule = Molecule::new(Particle::with_position("Cu", Vector3D::zero()));
    let particles = [
        ("Zn", Vector3D::new(20.0, 0.0, 0.0)),
        ("N", copper[0]),
        ("N", copper[1]),
        ("N", copper[2]),
        ("N", zinc[0]),
        ("N", zinc[1]),
        ("N", zinc[2]),
        ("O", zinc[3]),
    ];
    for (name, position) in particles {
        molecule.push_unbonded(Particle::with_position(name, position));
    }
    let mut system = System::new();
    system.add_molecule(molecule);
    site.install(&mut system).expect("install");
    system
}

fn peak_bond_drift(system: &mut System, pairs: &[(usize, usize, f64)]) -> f64 {
    let mut dynamics = MolecularDynamics::new(2.0);
    dynamics.setup(system);
    let mut worst = 0.0_f64;
    for _ in 0..200 {
        dynamics.propagate(system);
        for &(first, second, equilibrium) in pairs {
            worst = worst.max((system.distance(first, second) - equilibrium).abs());
        }
    }
    worst
}

#[test]
fn published_copper_geometry_holds_for_four_hundred_femtoseconds() {
    let mut system = site_system(CU_ND1_R0);
    let angle_ne = system.angle(3, 0, 2);
    let angle_mutual = system.angle(3, 0, 4);
    assert!((angle_ne - CU_NE2_ND1_DEGREES * PI / 180.0).abs() < 1e-10);
    assert!((angle_mutual - CU_NE2_NE2_DEGREES * PI / 180.0).abs() < 1e-10);

    let drift =
        peak_bond_drift(&mut system, &[(0, 2, CU_ND1_R0), (0, 3, CU_NE2_R0), (0, 4, CU_NE2_R0)]);
    assert!(drift < 1e-6, "copper–ligand distance moved by {drift} Å");
}

#[test]
fn crystal_copper_nitrogen_distance_is_the_equilibrium_that_is_held() {
    // 2JLP chain A, copper alternate A, His96 ND1, rounded to 0.001 Å.
    let crystal = 2.165;
    let mut system = site_system(crystal);
    let drift = peak_bond_drift(&mut system, &[(0, 2, crystal)]);
    assert!(drift < 1e-6, "crystal Cu–ND1 moved by {drift} Å");
}

#[test]
fn zinc_ligand_bonds_stay_near_their_equilibria() {
    let mut system = site_system(CU_ND1_R0);
    let drift = peak_bond_drift(
        &mut system,
        &[
            (1, 5, ZN_ND1_R0),
            (1, 6, ZN_ND1_R0),
            (1, 7, ZN_ND1_R0),
            (1, 8, ZN_OD1_R0),
        ],
    );
    // The ND1–Zn–OD1 angle cannot be realized together with the three
    // ND1–Zn–ND1 angles, so this vacuum cluster oscillates. The peak
    // excursion over 400 fs is 0.052 Å. The paper's protein trajectories
    // stay inside 0.1 Å.
    assert!(drift < 0.06, "zinc–ligand distance moved by {drift} Å");
}
