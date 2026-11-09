// Gumol — BSD-3-Clause
//! Device-required charged-cell interface check for an isolated candidate.
#![cfg(feature = "gpu")]

use gumol::gpu::GpuAccelerator;
use gumol::{CoulombicPotential, Ewald, Matrix3, Molecule, Particle, SharedEwald, System, UnitCell, Vector3D};

fn close(actual: f64, expected: f64) {
    let tolerance = 1e-8 + 1e-8 * expected.abs();
    assert!(actual.is_finite() && (actual - expected).abs() <= tolerance,
            "device={actual}, CPU={expected}, tolerance={tolerance}");
}

#[test]
fn charged_background_combines_correctly_on_device() {
    let mut gpu = GpuAccelerator::new().expect("CUDA device required");
    let mut profile = gpu.profile().clone();
    profile.min_atoms_for_gpu = 2;
    gpu.set_profile(profile);

    for charges in [[1.0, -1.0], [1.0, -0.5], [-1.0, 0.5]] {
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        for (charge, position) in charges.into_iter().zip([
            Vector3D::new(3.0, 4.0, 5.0),
            Vector3D::new(8.0, 6.0, 6.0),
        ]) {
            let mut particle = Particle::new("ion");
            particle.charge = charge;
            particle.position = position;
            system.add_molecule(Molecule::new(particle));
        }
        system.set_coulomb_potential(Box::new(SharedEwald::new(Ewald::new(10.0, 20, 0.4))));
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
    }
}
