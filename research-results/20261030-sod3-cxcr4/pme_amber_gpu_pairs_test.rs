// Gumol — BSD-3-Clause
//! Device-required Amber PME special-pair interface check in a research tree.
#![cfg(all(feature = "gpu", feature = "pme"))]

use std::{fs, path::PathBuf};

use gumol::gpu::GpuAccelerator;
use gumol::{Matrix3, Vector3D};
use gumol_input::{read_amber, AmberCoulomb, AmberOptions};

fn close(actual: f64, expected: f64) {
    let limit = 1e-8 + 1e-8 * expected.abs();
    assert!(actual.is_finite() && (actual - expected).abs() <= limit,
            "device={actual}, CPU={expected}, limit={limit}");
}

#[test]
fn imported_special_pairs_and_background_match_on_device() {
    let mut gpu = GpuAccelerator::new().expect("CUDA device required");
    let mut profile = gpu.profile().clone();
    profile.min_atoms_for_gpu = 2;
    gpu.set_profile(profile);
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/phase2_pme_amber_gpu");
    let coordinates = fs::read_to_string(root.join("frame0.inpcrd")).unwrap();
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-5,
        pme_spacing: 0.5,
        ..AmberOptions::default()
    };
    let mut reference_forces = Vec::new();
    for name in ["scee12", "scee20", "wrong_scee", "missing_exclusion", "charged"] {
        let topology = fs::read_to_string(root.join(format!("{name}.prmtop"))).unwrap();
        let system = read_amber(&topology, &coordinates, &options).expect("Amber fixture");
        let solver = system.coulomb_potential().unwrap();
        let energy = solver.energy(&system);
        let mut forces = vec![Vector3D::zero(); system.size()];
        solver.forces(&system, &mut forces);
        let virial: Matrix3 = solver.atomic_virial(&system);
        let device = gpu.evaluate_coulomb(&system).expect("CUDA kernel launch").expect("CUDA device path required");
        close(device.energy, energy);
        for (actual, expected) in device.forces.iter().zip(forces.iter()) {
            for axis in 0..3 {
                close(actual[axis], expected[axis]);
            }
        }
        for i in 0..3 {
            for j in 0..3 {
                close(device.virial[i][j], virial[i][j]);
            }
        }
        if name == "scee12" {
            reference_forces = forces;
        } else if name == "wrong_scee" || name == "missing_exclusion" {
            let mut difference: f64 = 0.0;
            for (actual, expected) in forces.iter().zip(reference_forces.iter()) {
                for axis in 0..3 {
                    difference = difference.max((actual[axis] - expected[axis]).abs());
                }
            }
            assert!(difference > 1e-5, "control {name} was not detected: {difference}");
        }
    }
}
