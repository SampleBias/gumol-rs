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
use gumol_gpu::{GpuAccelerator, GpuForceProvider};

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
    match GpuAccelerator::new() {
        Ok(mut acc) => {
            let mut profile = acc.profile().clone();
            profile.min_atoms_for_gpu = 1;
            acc.set_profile(profile);
            Some(acc)
        }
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
    assert!(diff_csr < 1e-10, "triclinic CSR GPU vs CPU max force diff = {diff_csr:.3e}");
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
    assert!(diff < 1e-10, "triclinic Wolf GPU vs CPU max force diff = {diff:.3e}");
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
        let fracs: Vec<Vector3D> =
            system.particles().position.iter().map(|&r| old_inv * r).collect();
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
        assert!(diff < 1e-9, "{label} FP64 GPU PME vs CPU R2C PME max force diff = {diff:.3e}");
    }
}

#[test]
fn gpu_verlet_cell_list_matches_cpu_and_rebuilds_deterministically() {
    let Some(mut acc_gpu_nl) = try_accelerator() else {
        return;
    };
    let Some(mut acc_host_nl) = try_accelerator() else {
        return;
    };
    acc_gpu_nl.set_gpu_neighbor_list(true);
    acc_gpu_nl.set_coulomb_neighbor_list(true);
    acc_host_nl.set_gpu_neighbor_list(false);
    acc_host_nl.set_coulomb_neighbor_list(true);

    let provider_gpu =
        std::sync::Arc::new(GpuForceProvider::new(acc_gpu_nl).with_strict_mode(true));
    let provider_host = GpuForceProvider::new(acc_host_nl).with_strict_mode(true);

    for (label, cell) in [
        ("orthorhombic", UnitCell::ortho(24.0, 26.0, 28.0)),
        ("triclinic", UnitCell::triclinic(18.0, 19.0, 20.0, 82.0, 85.0, 78.0)),
        // 16.0 > 2 * 7.5 satisfies Wolf's minimum-image requirement while
        // producing thin periodic grids (nx=1, ny=1, nz=2 < 3) at r_eff=9.5 Å.
        ("thin", UnitCell::ortho(16.0, 18.0, 26.0)),
    ] {
        let mut system = triclinic_charged_system();
        let old_inv = system.cell.matrix().inverse();
        let fracs: Vec<Vector3D> =
            system.particles().position.iter().map(|&r| old_inv * r).collect();
        let cell_mat = cell.matrix();
        system.cell = cell;
        for (dst, frac) in system.particles_mut().position.iter_mut().zip(fracs) {
            *dst = cell_mat * frac;
        }
        system.set_coulomb_potential(Box::new(gumol_core::energy::Wolf::new(7.5)));

        // CPU reference without neighbor list deferral.
        let cpu_forces = system.forces();

        // Host-uploaded CSR path (GUMOL_GPU_NEIGHBORS=0 equivalent).
        let mut host_sys = system.clone();
        host_sys.enable_neighbor_list();
        let host_gpu_forces = eval_gpu_forces(&provider_host, &host_sys);

        // GPU-built Verlet cell-list path with deferred host rebuilds.
        let mut dev_sys = system.clone();
        let fp: std::sync::Arc<dyn ForceProvider> = provider_gpu.clone();
        dev_sys.set_force_provider(fp);
        dev_sys.enable_neighbor_list();
        assert!(
            dev_sys.neighbor_list().unwrap().is_host_stale(),
            "{label}: host NL should stay deferred when GPU owns Verlet list"
        );
        let rebuilds_before = provider_gpu.accelerator().gpu_neighbor_rebuilds();
        let dev_forces = eval_gpu_forces(&provider_gpu, &dev_sys);
        let rebuilds_after_first = provider_gpu.accelerator().gpu_neighbor_rebuilds();
        assert_eq!(
            rebuilds_after_first,
            rebuilds_before + 1,
            "{label}: pair + Coulomb must share one GPU Verlet rebuild"
        );

        let diff_cpu = max_force_diff(&cpu_forces, &dev_forces);
        assert!(diff_cpu < 1e-10, "{label}: GPU Verlet vs CPU diff = {diff_cpu:.3e}");
        // Sorted GPU CSR must match sorted host-uploaded CSR bit-for-bit.
        for (i, (a, b)) in dev_forces.iter().zip(&host_gpu_forces).enumerate() {
            for d in 0..3 {
                assert_eq!(
                    a[d].to_bits(),
                    b[d].to_bits(),
                    "{label}: atom {i} axis {d} bit mismatch between GPU-built and host-built CSR"
                );
            }
        }

        // Small sub-half-skin motion must reuse the cached GPU Verlet list AND match a fresh rebuild bit-for-bit.
        dev_sys.particles_mut().position[0][0] += 0.2;
        dev_sys.step = 1;
        dev_sys.update_neighbor_list();
        assert!(dev_sys.neighbor_list().unwrap().is_host_stale());
        let cached_moved = eval_gpu_forces(&provider_gpu, &dev_sys);
        assert_eq!(
            provider_gpu.accelerator().gpu_neighbor_rebuilds(),
            rebuilds_after_first,
            "{label}: sub-half-skin motion should not rebuild GPU Verlet list"
        );

        let Some(mut fresh_acc) = try_accelerator() else {
            return;
        };
        fresh_acc.set_gpu_neighbor_list(true);
        fresh_acc.set_coulomb_neighbor_list(true);
        let fresh_provider = GpuForceProvider::new(fresh_acc).with_strict_mode(true);
        let fresh_moved = eval_gpu_forces(&fresh_provider, &dev_sys);
        for (i, (a, b)) in cached_moved.iter().zip(&fresh_moved).enumerate() {
            for d in 0..3 {
                assert_eq!(
                    a[d].to_bits(),
                    b[d].to_bits(),
                    "{label}: atom {i} axis {d} cached vs fresh GPU Verlet rebuild bit mismatch"
                );
            }
        }

        // Exceeding half-skin must trigger a GPU Verlet rebuild and still match CPU.
        dev_sys.particles_mut().position[0][0] += 1.5;
        dev_sys.step = 2;
        dev_sys.update_neighbor_list();
        let rebuilt_moved = eval_gpu_forces(&provider_gpu, &dev_sys);
        assert_eq!(
            provider_gpu.accelerator().gpu_neighbor_rebuilds(),
            rebuilds_after_first + 1,
            "{label}: >half-skin displacement must trigger GPU Verlet rebuild"
        );
        let mut cpu_check = dev_sys.clone();
        cpu_check.clear_force_provider();
        cpu_check.clear_neighbor_list();
        let diff_moved = max_force_diff(&cpu_check.forces(), &rebuilt_moved);
        assert!(
            diff_moved < 1e-10,
            "{label}: post-rebuild GPU Verlet vs CPU diff = {diff_moved:.3e}"
        );
    }
}
