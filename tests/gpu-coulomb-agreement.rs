// Gumol — BSD-3-Clause
//! GPU Wolf and Ewald/PME real space against the CPU solvers.
//!
//! Absolute tolerance is `1e-8`, relative tolerance is `1e-8` times the CPU
//! magnitude. A missing CUDA device skips the test and prints
//! `SKIPPED CUDA execution`. That skip is not a pass of the device path.
//! `GUMOL_REQUIRE_GPU=1` turns the skip into a failure. The PME case is
//! compiled only with `--features gpu,pme`.
#![cfg(feature = "gpu")]

use gumol::compute::Forces;
use gumol::gpu::{GpuAccelerator, GpuForceProvider};
use gumol::{
    CoulombicPotential, Ewald, ForceProvider, Matrix3, Molecule, PairRestriction, Particle,
    SharedEwald, System, UnitCell, Vector3D, Wolf,
};

const ABS_TOL: f64 = 1e-8;
const REL_TOL: f64 = 1e-8;

fn accelerator() -> Option<GpuAccelerator> {
    match GpuAccelerator::new() {
        Ok(mut gpu) => {
            let mut profile = gpu.profile().clone();
            profile.min_atoms_for_gpu = 2;
            gpu.set_profile(profile);
            Some(gpu)
        }
        Err(error) => {
            assert_ne!(
                std::env::var("GUMOL_REQUIRE_GPU").as_deref(),
                Ok("1"),
                "CUDA required: {error}"
            );
            eprintln!("SKIPPED CUDA execution: {error}");
            None
        }
    }
}

fn lattice(side: usize, spacing: f64, length: f64) -> System {
    let mut system = System::with_cell(UnitCell::cubic(length));
    let n = side * side * side;
    for i in 0..n {
        let mut particle = Particle::new(if i % 2 == 0 { "Na" } else { "Cl" });
        particle.charge = if i % 2 == 0 { 1.0 } else { -1.0 };
        particle.position = Vector3D::new(
            (i % side) as f64 * spacing,
            ((i / side) % side) as f64 * spacing,
            (i / (side * side)) as f64 * spacing,
        );
        system.add_molecule(Molecule::new(particle));
    }
    system
}

fn chain() -> System {
    let mut system = System::with_cell(UnitCell::cubic(40.0));
    let specs = [
        (0.5, Vector3D::new(1.0, 1.0, 1.0)),
        (-0.2, Vector3D::new(2.4, 1.3, 1.1)),
        (0.4, Vector3D::new(3.1, 2.6, 1.4)),
        (-0.7, Vector3D::new(4.4, 2.2, 2.5)),
    ];
    let mut first = Particle::new("C");
    first.charge = specs[0].0;
    first.position = specs[0].1;
    let mut molecule = Molecule::new(first);
    for (index, spec) in specs[1..].iter().enumerate() {
        let mut particle = Particle::new("C");
        particle.charge = spec.0;
        particle.position = spec.1;
        molecule.add_particle_bonded_to(index, particle);
    }
    system.add_molecule(molecule);
    system
}

fn close(label: &str, actual: f64, expected: f64) {
    let tolerance = ABS_TOL + REL_TOL * expected.abs();
    assert!(
        actual.is_finite() && (actual - expected).abs() <= tolerance,
        "{label}: GPU={actual} CPU={expected} tolerance={tolerance}"
    );
}

fn close_forces(actual: &[Vector3D], expected: &[Vector3D]) {
    assert_eq!(actual.len(), expected.len());
    for (i, (got, want)) in actual.iter().zip(expected).enumerate() {
        for axis in 0..3 {
            close(&format!("force {i} axis {axis}"), got[axis], want[axis]);
        }
    }
}

fn close_virial(actual: &Matrix3, expected: &Matrix3) {
    for i in 0..3 {
        for j in 0..3 {
            close(&format!("virial {i}{j}"), actual[i][j], expected[i][j]);
        }
    }
}

fn assert_solver_matches(gpu: GpuAccelerator, system: &System) {
    let coulomb = system.coulomb_potential().expect("coulomb solver installed");
    let cpu_energy = coulomb.energy(system);
    let mut cpu_forces = vec![Vector3D::zero(); system.size()];
    coulomb.forces(system, &mut cpu_forces);
    let cpu_virial = coulomb.atomic_virial(system);

    let device = gpu.evaluate_coulomb(system).expect("kernel launch").expect("device kernel");
    close("energy", device.energy, cpu_energy);
    close_forces(&device.forces, &cpu_forces);
    close_virial(&device.virial, &cpu_virial);

    let mut provider = GpuForceProvider::new(gpu);
    let mut profile = provider.accelerator().profile().clone();
    profile.min_atoms_for_gpu = 2;
    provider.accelerator_mut().set_profile(profile);
    let got = provider.forces(system);
    let mut want = Vec::new();
    Forces.compute_into(system, &mut want);
    close_forces(&got, &want);
    let (calls, _, errors) = provider.stats().coulomb_snapshot();
    assert!(calls > 0, "Coulomb kernel did not run");
    assert_eq!(errors, 0);
}

#[test]
fn wolf_orthorhombic_matches_cpu() {
    let Some(gpu) = accelerator() else { return };
    let mut system = lattice(3, 3.0, 20.0);
    system.set_coulomb_potential(Box::new(Wolf::new(8.0)));
    assert_solver_matches(gpu, &system);
}

#[test]
fn wolf_infinite_cell_matches_cpu() {
    let Some(gpu) = accelerator() else { return };
    let mut system = System::with_cell(UnitCell::infinite());
    for (charge, position) in [
        (1.0, Vector3D::new(0.0, 0.0, 0.0)),
        (-1.0, Vector3D::new(2.0, 0.4, -0.3)),
        (0.5, Vector3D::new(-1.2, 3.0, 0.8)),
    ] {
        let mut particle = Particle::new("ion");
        particle.charge = charge;
        particle.position = position;
        system.add_molecule(Molecule::new(particle));
    }
    system.set_coulomb_potential(Box::new(Wolf::new(12.0)));
    assert_solver_matches(gpu, &system);
}

#[test]
fn wolf_triclinic_stays_on_cpu() {
    let Some(gpu) = accelerator() else { return };
    let mut system = System::with_cell(UnitCell::triclinic(18.0, 16.0, 14.0, 75.0, 80.0, 85.0));
    for (charge, position) in [
        (1.0, Vector3D::new(1.0, 1.5, 2.0)),
        (-1.0, Vector3D::new(4.0, 2.5, 3.0)),
        (0.5, Vector3D::new(7.0, 5.0, 4.0)),
        (-0.5, Vector3D::new(10.0, 6.0, 5.0)),
    ] {
        let mut particle = Particle::new("ion");
        particle.charge = charge;
        particle.position = position;
        system.add_molecule(Molecule::new(particle));
    }
    system.set_coulomb_potential(Box::new(Wolf::new(6.0)));

    assert!(gpu.evaluate_coulomb(&system).expect("dispatch").is_none());
    let mut provider = GpuForceProvider::new(gpu);
    let mut profile = provider.accelerator().profile().clone();
    profile.min_atoms_for_gpu = 2;
    provider.accelerator_mut().set_profile(profile);
    let got = provider.forces(&system);
    let mut want = Vec::new();
    Forces.compute_into(&system, &mut want);
    close_forces(&got, &want);
    let (calls, fallbacks, _) = provider.stats().coulomb_snapshot();
    assert_eq!(calls, 0);
    assert!(fallbacks > 0);
}

#[test]
fn wolf_bond_exclusion_and_scaled_one_four_match_cpu() {
    let Some(gpu) = accelerator() else { return };
    let mut system = chain();
    let mut wolf = Wolf::new(12.0);
    wolf.set_restriction(PairRestriction::Scale14(0.5));
    system.set_coulomb_potential(Box::new(wolf));
    assert_solver_matches(gpu, &system);
}

#[test]
fn ewald_real_plus_reciprocal_matches_cpu() {
    let Some(gpu) = accelerator() else { return };
    let mut system = lattice(2, 4.0, 16.0);
    system.set_coulomb_potential(Box::new(SharedEwald::new(Ewald::new(8.0, 4, None))));
    assert_solver_matches(gpu, &system);
}

#[test]
fn ewald_scaled_fragment_matches_cpu() {
    let Some(gpu) = accelerator() else { return };
    let mut system = chain();
    let mut ewald = Ewald::new(12.0, 4, None);
    ewald.set_restriction(PairRestriction::Scale14(0.5));
    system.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));
    assert_solver_matches(gpu, &system);
}

fn stretched_chain() -> System {
    let mut system = chain();
    system.particles_mut().position[2] = Vector3D::new(13.5, 2.6, 1.4);
    system.particles_mut().position[3] = Vector3D::new(16.4, 2.2, 2.5);
    system
}

#[test]
fn ewald_outside_cutoff_exceptions_match_cpu_on_device() {
    let Some(gpu) = accelerator() else { return };
    let mut system = stretched_chain();
    let mut ewald = Ewald::new(10.0, 8, None);
    ewald.set_restriction(PairRestriction::Scale14(0.5));
    system.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));
    assert_solver_matches(gpu, &system);
}

#[cfg(feature = "pme")]
#[test]
fn pme_outside_cutoff_exceptions_match_cpu_on_device() {
    let Some(gpu) = accelerator() else { return };
    let mut system = stretched_chain();
    let mut pme = gumol::Pme::new(10.0, 1.0, 4, None);
    pme.set_restriction(PairRestriction::Scale14(0.5));
    system.set_coulomb_potential(Box::new(gumol::SharedPme::new(pme)));
    assert_solver_matches(gpu, &system);
}

#[cfg(feature = "pme")]
#[test]
fn pme_real_plus_mesh_matches_cpu() {
    let Some(gpu) = accelerator() else { return };
    let mut system = lattice(2, 4.0, 16.0);
    system
        .set_coulomb_potential(Box::new(gumol::SharedPme::new(gumol::Pme::new(8.0, 1.0, 4, None))));
    assert_solver_matches(gpu, &system);
}

#[cfg(feature = "pme")]
#[test]
fn pme_order_six_scaled_fragment_matches_cpu_on_device() {
    let Some(gpu) = accelerator() else { return };
    let mut system = chain();
    let mut pme = gumol::Pme::new(10.0, 0.5, 6, Some(0.4));
    pme.set_restriction(PairRestriction::Scale14(0.5));
    system.set_coulomb_potential(Box::new(gumol::SharedPme::new(pme)));
    assert_solver_matches(gpu, &system);
}
