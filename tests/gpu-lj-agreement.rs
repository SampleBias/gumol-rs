// Gumol — BSD-3-Clause
//! Real CUDA regression tests. GUMOL_REQUIRE_GPU=1 makes missing CUDA a failure.
//! Once initialized, kernel errors always fail; they are never treated as skips.
#![cfg(feature = "gpu")]

use gumol::gpu::{GpuAccelerator, GpuForceProvider};
use gumol::{
    ForceProvider, LennardJones, Molecule, PairInteraction, PairRestriction, Particle,
    PotentialSpline, System, UnitCell, Vector3D, ZBL,
};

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

fn system(mixed: bool, side: usize) -> System {
    let mut system = System::with_cell(UnitCell::cubic(side as f64 * 4.0 + 2.0));
    for i in 0..side * side * side {
        let name = if mixed && i % 2 == 1 { "Ne" } else { "Ar" };
        system.add_molecule(Molecule::new(Particle::with_position(
            name,
            Vector3D::new(
                (i % side) as f64 * 4.0 + 0.013 * (i % 7) as f64,
                (i / side % side) as f64 * 4.0,
                (i / side / side) as f64 * 4.0,
            ),
        )));
    }
    for (names, epsilon) in [
        (("Ar", "Ar"), 1.0),
        (("Ar", "Ne"), 0.7),
        (("Ne", "Ne"), 0.3),
    ] {
        system.set_pair_potential(
            names,
            PairInteraction::new(
                Box::new(LennardJones {
                    sigma: 3.0,
                    epsilon,
                }),
                5.0,
            ),
        );
    }
    system
}

fn compare(actual: &[Vector3D], expected: &[Vector3D]) {
    assert_eq!(actual.len(), expected.len());
    for (i, (a, b)) in actual.iter().zip(expected).enumerate() {
        for axis in 0..3 {
            let tolerance = 1e-9 + 1e-9 * b[axis].abs();
            assert!(
                a[axis].is_finite() && (a[axis] - b[axis]).abs() <= tolerance,
                "atom {i}, axis {axis}: GPU={}, CPU={}",
                a[axis],
                b[axis]
            );
        }
    }
}

fn reference(system: &System) -> Vec<Vector3D> {
    let mut direct = system.clone();
    direct.clear_neighbor_list();
    gumol::compute::Compute::compute(&gumol::compute::Forces, &direct)
}

#[test]
fn naive_tiled_and_csr_match_direct_cpu() {
    let Some(gpu) = accelerator() else {
        return;
    };
    for mixed in [false, true] {
        for side in [3, 4, 8] {
            let mut system = system(mixed, side);
            let expected = reference(&system);
            compare(&gpu.compute_pair_forces(&system).unwrap().expect("CUDA execution"), &expected);
            system.enable_neighbor_list();
            compare(&gpu.compute_pair_forces(&system).unwrap().expect("CUDA execution"), &expected);
            let generation = system.neighbor_list().unwrap().generation();
            system.particles_mut().position[0][0] += 0.1;
            system.update_neighbor_list();
            assert_eq!(generation, system.neighbor_list().unwrap().generation());
            compare(
                &gpu.compute_pair_forces(&system).unwrap().expect("CUDA execution"),
                &reference(&system),
            );
        }
    }
}

#[test]
fn equal_sized_systems_and_parameter_changes_invalidate_device_tables() {
    let Some(gpu) = accelerator() else {
        return;
    };
    let mut system = system(true, 4);
    system.enable_neighbor_list();
    compare(&gpu.compute_pair_forces(&system).unwrap().unwrap(), &reference(&system));
    system.set_pair_potential(("Ar", "Ne"), PairInteraction::new(Box::new(ZBL::new(18, 10)), 5.0));
    compare(&gpu.compute_pair_forces(&system).unwrap().unwrap(), &reference(&system));
    system.particles_mut().kind.swap(0, 1);
    compare(&gpu.compute_pair_forces(&system).unwrap().unwrap(), &reference(&system));
    let mut other = system.clone();
    other.particles_mut().position[1][0] += 2.0;
    other.enable_neighbor_list();
    compare(&gpu.compute_pair_forces(&other).unwrap().unwrap(), &reference(&other));
}

#[test]
fn exclusions_and_capping_match_complete_cpu_forces() {
    let Some(gpu) = accelerator() else {
        return;
    };
    let provider = GpuForceProvider::new(gpu).with_strict_mode(true);
    for restriction in [
        PairRestriction::None,
        PairRestriction::Exclude12,
        PairRestriction::Exclude13,
        PairRestriction::Exclude14,
        PairRestriction::Scale14(0.5),
        PairRestriction::InterMolecular,
    ] {
        let mut system = system(false, 4);
        for i in 0..6 {
            let _ = system.add_bond(i, i + 1);
        }
        let mut pair = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.0,
                epsilon: 1.0,
            }),
            5.0,
        );
        pair.set_restriction(restriction);
        system.set_pair_potential(("Ar", "Ar"), pair);
        system.enable_neighbor_list();
        compare(&provider.forces(&system), &reference(&system));
        system.set_force_capping(Some(0.01));
        compare(&provider.forces(&system), &reference(&system));
    }
    assert_eq!(provider.stats().snapshot(), (12, 0, 0));
}

#[test]
fn spline_branches_boundaries_and_periodic_images_match_cpu() {
    let Some(gpu) = accelerator() else {
        return;
    };
    for distance in [
        0.5, 0.999999, 1.0, 1.000001, 1.75, 2.499999, 2.5, 2.500001, 4.999999, 5.0, 5.01,
    ] {
        let mut pair = System::with_cell(UnitCell::cubic(12.0));
        pair.add_molecule(Molecule::new(Particle::with_position("Ar", [24.0, 0.0, 0.0].into())));
        pair.add_molecule(Molecule::new(Particle::with_position(
            "Ne",
            [-12.0 + distance, 0.0, 0.0].into(),
        )));
        pair.set_pair_potential(
            ("Ar", "Ne"),
            PairInteraction::new(
                Box::new(PotentialSpline::new(
                    Box::new(ZBL::new(18, 10)),
                    Box::new(LennardJones {
                        sigma: 3.0,
                        epsilon: 0.7,
                    }),
                    1.0,
                    2.5,
                )),
                5.0,
            ),
        );
        let expected = reference(&pair);
        compare(&gpu.compute_pair_forces(&pair).unwrap().unwrap(), &expected);
        pair.enable_neighbor_list();
        compare(&gpu.compute_pair_forces(&pair).unwrap().unwrap(), &expected);
    }
}

#[test]
fn unsupported_system_reports_fallback_and_strict_mode_fails() {
    let Some(gpu) = accelerator() else {
        return;
    };
    let mut system = system(false, 4);
    system.cell = UnitCell::triclinic(30.0, 30.0, 30.0, 80.0, 90.0, 90.0);
    let provider = GpuForceProvider::new(gpu);
    compare(&provider.forces(&system), &reference(&system));
    assert_eq!(provider.stats().snapshot(), (0, 1, 0));
    let strict = provider.with_strict_mode(true);
    let failed = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| strict.forces(&system)));
    assert!(failed.is_err());
}

#[test]
fn infinite_cells_do_not_apply_periodic_wrapping() {
    let Some(gpu) = accelerator() else {
        return;
    };
    for mixed in [false, true] {
        let mut system = system(mixed, 3);
        system.cell = UnitCell::infinite();
        compare(&gpu.compute_pair_forces(&system).unwrap().unwrap(), &reference(&system));
        system.enable_neighbor_list();
        compare(&gpu.compute_pair_forces(&system).unwrap().unwrap(), &reference(&system));
    }
}

#[test]
fn force_shifted_pair_potentials_match_cpu() {
    let Some(gpu) = accelerator() else {
        return;
    };
    let mut system = system(true, 4);
    for (names, epsilon) in [
        (("Ar", "Ar"), 1.0),
        (("Ar", "Ne"), 0.7),
        (("Ne", "Ne"), 0.3),
    ] {
        system.set_pair_potential(
            names,
            PairInteraction::force_shifted(
                Box::new(LennardJones {
                    sigma: 3.0,
                    epsilon,
                }),
                5.0,
            ),
        );
    }
    compare(&gpu.compute_pair_forces(&system).unwrap().unwrap(), &reference(&system));
    system.enable_neighbor_list();
    compare(&gpu.compute_pair_forces(&system).unwrap().unwrap(), &reference(&system));
}
