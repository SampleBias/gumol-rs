// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Strict CUDA parity tests for Stage 3 GPU features:
//! - Triclinic cell pair forces (generalized GPU tiled & CSR vs CPU)
//! - Triclinic cell Coulomb forces (Ewald/PME real-space vs CPU)
//! - Force-only GPU Coulomb + FP64 GPU SPME reciprocal forces (orthorhombic & triclinic vs CPU)
//!
//! When `GUMOL_REQUIRE_GPU=1` is set in the environment, missing CUDA devices or
//! missing `libcufft` cause a hard test failure instead of a skip.

use gumol_core::energy::{LennardJones, PairInteraction, PairRestriction};
use gumol_core::{ForceProvider, Particle, System, UnitCell, Vector3D};
use gumol_gpu::{GpuAccelerator, GpuForceProvider, GpuProfile};

fn eval_gpu_forces(provider: &GpuForceProvider, system: &System) -> Vec<Vector3D> {
    let mut forces = vec![Vector3D::zero(); system.size()];
    provider
        .try_forces_into(system, &mut forces)
        .expect("GPU force evaluation should succeed");
    forces
}

fn require_gpu_env() -> bool {
    std::env::var("GUMOL_REQUIRE_GPU")
        .map(|v| v == "1" || v.eq_ignore_ascii_case("true"))
        .unwrap_or(false)
}

fn try_accelerator() -> Option<GpuAccelerator> {
    let mut profile = GpuProfile::rtx_4090();
    profile.min_atoms_for_gpu = 1;
    match GpuAccelerator::with_profile(profile) {
        Ok(acc) => Some(acc),
        Err(err) => {
            if require_gpu_env() {
                panic!("GUMOL_REQUIRE_GPU=1 set, but GPU initialization failed: {err}");
            }
            eprintln!("SKIPPED (no CUDA device available): {err}");
            None
        }
    }
}

fn triclinic_charged_system() -> System {
    // Non-orthogonal triclinic cell with angles alpha=82 deg, beta=85 deg, gamma=78 deg.
    let cell = UnitCell::triclinic(18.0, 19.0, 20.0, 82.0, 85.0, 78.0);
    let mut system = System::with_cell(cell);
    let mut seed: u64 = 0x51a7_3c91_d204_88ef;
    let mut next_u = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed as f64) / (u64::MAX as f64)
    };

    // Place 64 particles on a perturbed 4x4x4 fractional lattice to avoid overlaps.
    let mut idx = 0usize;
    for ix in 0..4 {
        for iy in 0..4 {
            for iz in 0..4 {
                let fx = (ix as f64 + 0.15 + 0.25 * next_u()) / 4.0;
                let fy = (iy as f64 + 0.15 + 0.25 * next_u()) / 4.0;
                let fz = (iz as f64 + 0.15 + 0.25 * next_u()) / 4.0;
                let frac = Vector3D::new(fx, fy, fz);
                let pos = system.cell.matrix() * frac;
                let mut p = if idx % 2 == 0 {
                    Particle::with_position("Ar", pos)
                } else {
                    Particle::with_position("Ne", pos)
                };
                p.charge = if idx % 2 == 0 { 0.45 } else { -0.45 };
                system.add_molecule(gumol_core::Molecule::new(p));
                idx += 1;
            }
        }
    }

    let lj_aa = Box::new(LennardJones {
        sigma: 3.4,
        epsilon: 0.996,
    });
    let lj_bb = Box::new(LennardJones {
        sigma: 2.8,
        epsilon: 0.35,
    });
    let lj_ab = Box::new(LennardJones {
        sigma: 3.1,
        epsilon: 0.59,
    });
    let mut p_aa = PairInteraction::new(lj_aa, 7.5);
    p_aa.set_restriction(PairRestriction::None);
    let mut p_bb = PairInteraction::new(lj_bb, 7.5);
    p_bb.set_restriction(PairRestriction::None);
    let mut p_ab = PairInteraction::new(lj_ab, 7.5);
    p_ab.set_restriction(PairRestriction::None);
    system.set_pair_potential(("Ar", "Ar"), p_aa);
    system.set_pair_potential(("Ne", "Ne"), p_bb);
    system.set_pair_potential(("Ar", "Ne"), p_ab);
    system
}

fn max_force_diff(a: &[Vector3D], b: &[Vector3D]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b.iter())
        .flat_map(|(u, v)| [0, 1, 2].map(|d| (u[d] - v[d]).abs()))
        .fold(0.0, f64::max)
}

#[test]
fn triclinic_gpu_pair_forces_match_cpu_tiled_and_csr() {
    let Some(acc) = try_accelerator() else {
        return;
    };
    let mut system = triclinic_charged_system();
    let cpu_forces = system.forces();

    // Tiled N^2 path on triclinic cell.
    let provider = GpuForceProvider::new(acc).with_strict_mode(true);
    let gpu_tiled = eval_gpu_forces(&provider, &system);
    let (gpu_calls, fallbacks, errors) = provider.stats().snapshot();
    assert_eq!(gpu_calls, 1);
    assert_eq!(fallbacks, 0);
    assert_eq!(errors, 0);
    let diff_tiled = max_force_diff(&cpu_forces, &gpu_tiled);
    assert!(
        diff_tiled < 1e-10,
        "triclinic tiled GPU vs CPU max force diff = {diff_tiled:.3e}"
    );

    // CSR neighbor-list path on triclinic cell.
    system.enable_neighbor_list();
    let gpu_csr = eval_gpu_forces(&provider, &system);
    let (gpu_calls2, fallbacks2, errors2) = provider.stats().snapshot();
    assert_eq!(gpu_calls2, 2);
    assert_eq!(fallbacks2, 0);
    assert_eq!(errors2, 0);
    let diff_csr = max_force_diff(&cpu_forces, &gpu_csr);
    assert!(
        diff_csr < 1e-10,
        "triclinic CSR GPU vs CPU max force diff = {diff_csr:.3e}"
    );
}

#[test]
fn triclinic_gpu_wolf_coulomb_matches_cpu() {
    let Some(acc) = try_accelerator() else {
        return;
    };
    let mut system = triclinic_charged_system();
    system.set_coulomb_potential(Box::new(gumol_core::energy::Wolf::new(7.5)));
    system.enable_neighbor_list();

    let cpu_forces = system.forces();
    let provider = GpuForceProvider::new(acc).with_strict_mode(true);
    let gpu_forces = eval_gpu_forces(&provider, &system);
    let (coul_calls, coul_fb, coul_err) = provider.stats().coulomb_snapshot();
    assert_eq!(coul_calls, 1);
    assert_eq!(coul_fb, 0);
    assert_eq!(coul_err, 0);

    let diff = max_force_diff(&cpu_forces, &gpu_forces);
    assert!(
        diff < 1e-10,
        "triclinic Wolf GPU vs CPU max force diff = {diff:.3e}"
    );
}

#[cfg(feature = "pme")]
#[test]
fn fp64_gpu_pme_matches_cpu_orthorhombic_and_triclinic() {
    let Some(acc) = try_accelerator() else {
        return;
    };
    let provider = GpuForceProvider::new(acc).with_strict_mode(true);

    for (label, cell) in [
        ("orthorhombic", UnitCell::ortho(18.0, 19.0, 20.0)),
        ("triclinic", UnitCell::triclinic(18.0, 19.0, 20.0, 82.0, 85.0, 78.0)),
    ] {
        let mut system = triclinic_charged_system();
        // Rebuild coordinates in the target cell preserving fractional lattice.
        let old_inv = system.cell.matrix().inverse();
        let fracs: Vec<Vector3D> = system
            .particles()
            .position
            .iter()
            .map(|&r| old_inv * r)
            .collect();
        let cell_mat = cell.matrix();
        system.cell = cell;
        for (dst, frac) in system.particles_mut().position.iter_mut().zip(fracs) {
            *dst = cell_mat * frac;
        }
        let pme = gumol_core::energy::Pme::new(7.5, 0.5, 6, None);
        system.set_coulomb_potential(Box::new(gumol_core::energy::SharedPme::new(pme)));
        system.enable_neighbor_list();

        let cpu_forces = system.forces();
        let pme_before = provider.stats().pme_calls();
        let gpu_forces = eval_gpu_forces(&provider, &system);
        let pme_after = provider.stats().pme_calls();

        if require_gpu_env() {
            assert!(
                pme_after > pme_before,
                "{label}: GUMOL_REQUIRE_GPU=1 set, expected FP64 GPU PME (libcufft) to run"
            );
        }
        let diff = max_force_diff(&cpu_forces, &gpu_forces);
        assert!(
            diff < 1e-9,
            "{label} FP64 GPU PME vs CPU R2C PME max force diff = {diff:.3e}"
        );
    }
}
