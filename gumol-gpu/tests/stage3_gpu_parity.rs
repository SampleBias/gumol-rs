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
    let mut max_diff = 0.0_f64;
    for (i, (u, v)) in a.iter().zip(b.iter()).enumerate() {
        for d in 0..3 {
            assert!(
                u[d].is_finite() && v[d].is_finite(),
                "non-finite force component at atom {i} axis {d}: a={} b={}",
                u[d],
                v[d]
            );
            let diff = (u[d] - v[d]).abs();
            assert!(diff.is_finite(), "non-finite force diff at atom {i} axis {d}");
            if diff > max_diff {
                max_diff = diff;
            }
        }
    }
    max_diff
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

#[test]
fn gpu_constraints_settle_shake_rattle_and_monitor_match_cpu() {
    use gumol_core::sys::{BondConstraintDesc, ConstraintTopologyDesc, WaterConstraintDesc};

    let Some(mut acc) = try_accelerator() else {
        return;
    };
    acc.set_gpu_constraints(true);
    let provider = GpuForceProvider::new(acc).with_strict_mode(true);

    // Build a mixed topology exceeding both A100's 1000-atom threshold and one 256-thread
    // CUDA block so multi-block shared-memory reduction & partial tail blocks are exercised:
    // 300 rigid TIP3P waters (900 atoms) + 300 disjoint CH/CH2/CH3 clusters (900 atoms) = 1800 atoms.
    const R_OH: f64 = 0.9572;
    const ANGLE_RAD: f64 = 104.52 * std::f64::consts::PI / 180.0;
    let r_hh = R_OH * (2.0 * (1.0 - ANGLE_RAD.cos())).sqrt();
    let inv_mo = 1.0 / 15.9994;
    let inv_mh = 1.0 / 1.008;
    let inv_mc = 1.0 / 12.011;

    let mut base_pos = Vec::new();
    let mut base_vel = Vec::new();
    let mut waters = Vec::new();
    let mut bonds = Vec::new();
    let mut cluster_offsets = vec![0_u32];

    for w in 0..300_u32 {
        let origin = Vector3D::new(
            1.5 + 2.2 * (w % 10) as f64,
            1.5 + 2.2 * ((w / 10) % 10) as f64,
            2.0 + 3.0 * (w / 100) as f64,
        );
        let o = base_pos.len() as u32;
        base_pos.push(origin);
        base_pos.push(origin + Vector3D::new(R_OH, 0.0, 0.0));
        base_pos.push(origin + Vector3D::new(R_OH * ANGLE_RAD.cos(), R_OH * ANGLE_RAD.sin(), 0.0));
        base_vel.push(Vector3D::new(0.012, -0.008, 0.005));
        base_vel.push(Vector3D::new(-0.031, 0.024, -0.011));
        base_vel.push(Vector3D::new(0.019, -0.017, 0.029));
        waters.push(WaterConstraintDesc {
            oxygen: o,
            hydrogen_a: o + 1,
            hydrogen_b: o + 2,
            oxygen_hydrogen: R_OH,
            hydrogen_hydrogen: r_hh,
            inv_mass_oxygen: inv_mo,
            inv_mass_hydrogen: inv_mh,
        });
    }

    for c in 0..300_u32 {
        let origin = Vector3D::new(
            1.5 + 2.2 * (c % 10) as f64,
            1.5 + 2.2 * ((c / 10) % 10) as f64,
            13.0 + 3.5 * (c / 100) as f64,
        );
        let heavy = base_pos.len() as u32;
        base_pos.push(origin);
        base_vel.push(Vector3D::new(0.009, -0.007, 0.004));
        let n_h = (c % 3) + 1; // cycles CH, CH2, CH3
        let dirs = [
            Vector3D::new(1.09, 0.0, 0.0),
            Vector3D::new(-0.363, 1.028, 0.0),
            Vector3D::new(-0.363, -0.514, 0.890),
        ];
        for h_k in 0..n_h {
            let h_idx = base_pos.len() as u32;
            let d = dirs[h_k as usize];
            let target = d.norm();
            base_pos.push(origin + d);
            base_vel.push(Vector3D::new(-0.02 * (h_k as f64 + 1.0), 0.015, -0.018));
            bonds.push(BondConstraintDesc {
                i: heavy,
                j: h_idx,
                distance: target,
                inv_mass_i: inv_mc,
                inv_mass_j: inv_mh,
            });
        }
        cluster_offsets.push(bonds.len() as u32);
    }

    let topology = ConstraintTopologyDesc {
        topology_revision: 777,
        natoms: base_pos.len(),
        waters,
        bonds,
        cluster_offsets,
    };

    for (label, prev_cell, cell) in [
        (
            "orthorhombic",
            UnitCell::ortho(24.0, 25.0, 26.0),
            UnitCell::ortho(24.0, 25.0, 26.0),
        ),
        (
            "scaled_npt",
            UnitCell::ortho(24.0, 25.0, 26.0),
            UnitCell::ortho(24.12, 25.125, 26.13),
        ),
        (
            "triclinic",
            UnitCell::triclinic(24.0, 25.0, 26.0, 82.0, 85.0, 78.0),
            UnitCell::triclinic(24.0, 25.0, 26.0, 82.0, 85.0, 78.0),
        ),
    ] {
        let mut unconstrained = base_pos.clone();
        for (idx, p) in unconstrained.iter_mut().enumerate() {
            p[0] += 0.018 * (((idx % 5) as f64) - 2.0) * 0.5;
            p[1] -= 0.014 * (((idx % 3) as f64) - 1.0);
            p[2] += 0.011 * (((idx % 4) as f64) - 1.5) * 0.5;
        }
        // Shift one water's H across a periodic boundary to verify PBC wrapping.
        let shift = prev_cell.matrix() * Vector3D::new(1.0, 0.0, 0.0);
        unconstrained[1] += shift;

        let mut pos_run1 = unconstrained.clone();
        let mut pos_run2 = unconstrained.clone();
        let err1 = provider
            .constrain_positions(
                &topology,
                &cell,
                &prev_cell,
                &base_pos,
                &mut pos_run1,
                1e-10,
                1e-4,
            )
            .expect("GPU constrain_positions ok")
            .expect("GPU constrain_positions ran on device");
        let err2 = provider
            .constrain_positions(
                &topology,
                &cell,
                &prev_cell,
                &base_pos,
                &mut pos_run2,
                1e-10,
                1e-4,
            )
            .expect("GPU constrain_positions repeat ok")
            .expect("GPU constrain_positions repeat ran on device");

        assert!(err1 < 1e-9, "{label}: GPU SETTLE+SHAKE relative error {err1:.3e}");
        assert_eq!(err1.to_bits(), err2.to_bits(), "{label}: max_err must be bit-deterministic");
        for (i, (a, b)) in pos_run1.iter().zip(&pos_run2).enumerate() {
            for d in 0..3 {
                assert_eq!(
                    a[d].to_bits(),
                    b[d].to_bits(),
                    "{label}: pos atom {i} axis {d} determinism"
                );
            }
        }

        // Independently verify every water and bond distance on CPU.
        let mut cpu_max_err = 0.0_f64;
        for w in &topology.waters {
            for (i, j, tgt) in [
                (w.oxygen as usize, w.hydrogen_a as usize, w.oxygen_hydrogen),
                (w.oxygen as usize, w.hydrogen_b as usize, w.oxygen_hydrogen),
                (w.hydrogen_a as usize, w.hydrogen_b as usize, w.hydrogen_hydrogen),
            ] {
                let mut d = pos_run1[i] - pos_run1[j];
                cell.vector_image(&mut d);
                let rel = (d.norm() - tgt).abs() / tgt;
                assert!(rel < 1e-9, "{label}: water {i}-{j} rel err {rel:.3e}");
                cpu_max_err = cpu_max_err.max(rel);
            }
        }
        for b in &topology.bonds {
            let mut d = pos_run1[b.i as usize] - pos_run1[b.j as usize];
            cell.vector_image(&mut d);
            let rel = (d.norm() - b.distance).abs() / b.distance;
            assert!(rel < 1e-9, "{label}: bond {}-{} rel err {rel:.3e}", b.i, b.j);
            cpu_max_err = cpu_max_err.max(rel);
        }

        // GPU monitor must agree with CPU audit and return None when a bond violates tolerance.
        let gpu_mon = provider
            .monitor_constraints(&topology, &cell, &pos_run1, 1e-4)
            .expect("GPU monitor ok")
            .expect("GPU monitor ran on device");
        assert!(
            (gpu_mon - cpu_max_err).abs() < 1e-12,
            "{label}: GPU monitor {gpu_mon:.3e} vs CPU {cpu_max_err:.3e}"
        );
        let mut broken = pos_run1.clone();
        broken[1][0] += 0.25;
        assert!(
            provider
                .monitor_constraints(&topology, &cell, &broken, 1e-4)
                .expect("GPU monitor fallback ok")
                .is_none(),
            "{label}: broken bond must trigger CPU diagnostic fallback"
        );

        // GPU RATTLE velocity projection: determinism + radial velocity < 1e-11.
        let mut vel_run1 = base_vel.clone();
        let mut vel_run2 = base_vel.clone();
        provider
            .constrain_velocities(&topology, &cell, &pos_run1, &mut vel_run1, 1e-12)
            .expect("GPU RATTLE ok")
            .expect("GPU RATTLE ran on device");
        provider
            .constrain_velocities(&topology, &cell, &pos_run1, &mut vel_run2, 1e-12)
            .expect("GPU RATTLE repeat ok")
            .expect("GPU RATTLE repeat ran on device");
        for (i, (a, b)) in vel_run1.iter().zip(&vel_run2).enumerate() {
            for d in 0..3 {
                assert_eq!(
                    a[d].to_bits(),
                    b[d].to_bits(),
                    "{label}: vel atom {i} axis {d} determinism"
                );
            }
        }
        for w in &topology.waters {
            for (i, j) in [
                (w.oxygen as usize, w.hydrogen_a as usize),
                (w.oxygen as usize, w.hydrogen_b as usize),
                (w.hydrogen_a as usize, w.hydrogen_b as usize),
            ] {
                let mut d = pos_run1[i] - pos_run1[j];
                cell.vector_image(&mut d);
                let rv = ((vel_run1[i] - vel_run1[j]) * d).abs() / d.norm();
                assert!(rv < 1e-11, "{label}: water {i}-{j} radial vel {rv:.3e}");
            }
        }
        for b in &topology.bonds {
            let mut d = pos_run1[b.i as usize] - pos_run1[b.j as usize];
            cell.vector_image(&mut d);
            let rv = ((vel_run1[b.i as usize] - vel_run1[b.j as usize]) * d).abs() / d.norm();
            assert!(rv < 1e-11, "{label}: bond {}-{} radial vel {rv:.3e}", b.i, b.j);
        }
    }

    let (pos_c, vel_c, mon_c) = provider.stats().constraint_snapshot();
    assert_eq!(pos_c, 6);
    assert_eq!(vel_c, 6);
    assert_eq!(mon_c, 3);
}

#[test]
fn gpu_bonded_and_exclusions_match_cpu_orthorhombic_triclinic_and_deterministic() {
    use gumol_core::energy::{
        CosineHarmonic, Ewald, Harmonic, Morse, SharedEwald, Torsion, TorsionSum, Wolf,
    };
    use gumol_core::{CoulombicPotential, Molecule};

    fn build_bonded_system(cell: UnitCell) -> System {
        let mut system = System::with_cell(cell);
        let offsets = [
            Vector3D::new(0.0, 0.0, 0.0),
            Vector3D::new(1.52, 0.08, -0.05),
            Vector3D::new(2.35, 1.24, 0.15),
            Vector3D::new(3.78, 1.10, -0.45),
            Vector3D::new(4.52, 2.25, 0.32),
            Vector3D::new(1.48, -0.82, 1.05), // branched for improper dihedral
        ];
        let names = ["C", "N", "C", "O", "C", "H"];
        let charges = [-0.25, 0.30, -0.15, -0.40, 0.25, 0.25];

        // 16 branched 6-atom chains (96 atoms), spanning periodic boundaries
        for c in 0..16 {
            let base = Vector3D::new(
                (c % 4) as f64 * 5.8 + 0.4,
                ((c / 4) % 4) as f64 * 5.8 + 0.4,
                (c as f64) * 1.15 + 0.5,
            );
            let mut p0 = Particle::with_position(names[0], base + offsets[0]);
            p0.charge = charges[0];
            let mut mol = Molecule::new(p0);
            for k in 1..6 {
                let mut pk = Particle::with_position(names[k], base + offsets[k]);
                pk.charge = charges[k];
                let parent = if k == 5 { 1 } else { k - 1 };
                mol.add_particle_bonded_to(parent, pk);
            }
            system.add_molecule(mol);
        }

        // Mixed LJ pairs with 1-4 scaling + explicit per-pair scale override
        // (realistic internal-unit epsilons ~1e-3 so 1-2 cancellation stays well below 1e-11)
        for &(a, b, sig, eps) in &[
            ("C", "C", 3.4, 0.0045),
            ("C", "N", 3.3, 0.0050),
            ("C", "O", 3.1, 0.0055),
            ("C", "H", 2.9, 0.0018),
            ("N", "N", 3.2, 0.0060),
            ("N", "O", 3.0, 0.0065),
            ("N", "H", 2.8, 0.0020),
            ("O", "O", 2.9, 0.0070),
            ("O", "H", 2.7, 0.0022),
            ("H", "H", 2.5, 0.0008),
        ] {
            let mut pair = PairInteraction::new(
                Box::new(LennardJones {
                    sigma: sig,
                    epsilon: eps,
                }),
                8.0,
            );
            pair.set_restriction(PairRestriction::Scale14(0.5));
            system.set_pair_potential((a, b), pair);
        }
        system.set_lennard_jones_scale(0, 3, 0.25);

        // Bonds: Harmonic + Morse
        system.set_bond_potential(("C", "N"), Box::new(Harmonic { k: 310.0, x0: 1.46 }));
        system.set_bond_potential(("C", "O"), Box::new(Harmonic { k: 420.0, x0: 1.42 }));
        system.set_bond_potential(
            ("N", "H"),
            Box::new(Morse {
                a: 1.8,
                depth: 85.0,
                x0: 1.01,
            }),
        );

        // Angles: Harmonic + CosineHarmonic + Morse
        system.set_angle_potential(("C", "N", "C"), Box::new(Harmonic { k: 65.0, x0: 2.02 }));
        system.set_angle_potential(("N", "C", "O"), Box::new(CosineHarmonic::new(55.0, 1.94)));
        system.set_angle_potential(("C", "O", "C"), Box::new(Harmonic { k: 72.0, x0: 1.98 }));
        system.set_angle_potential(
            ("C", "N", "H"),
            Box::new(Morse {
                a: 1.2,
                depth: 18.0,
                x0: 1.91,
            }),
        );

        // Proper dihedrals: Torsion + multi-term TorsionSum + Harmonic
        system.set_dihedral_potential(
            ("C", "N", "C", "O"),
            Box::new(TorsionSum::new(vec![
                Torsion {
                    n: 1,
                    k: 1.2,
                    delta: 0.0,
                },
                Torsion {
                    n: 2,
                    k: 2.5,
                    delta: std::f64::consts::PI,
                },
                Torsion {
                    n: 3,
                    k: 0.65,
                    delta: 0.3,
                },
            ])),
        );
        system.set_dihedral_potential(
            ("N", "C", "O", "C"),
            Box::new(Torsion {
                n: 2,
                k: 1.8,
                delta: 0.5,
            }),
        );
        system
            .set_dihedral_potential(("H", "N", "C", "O"), Box::new(Harmonic { k: 12.0, x0: 1.1 }));

        // Improper dihedrals on every chain
        for c in 0..16 {
            let b = c * 6;
            system.add_improper_dihedral(
                b,
                b + 2,
                b + 1,
                b + 5,
                Box::new(Torsion {
                    n: 2,
                    k: 4.5,
                    delta: std::f64::consts::PI,
                }),
            );
        }

        let mut wolf = Wolf::new(8.0);
        wolf.set_restriction(PairRestriction::Scale14(1.0 / 1.2));
        system.set_coulomb_potential(Box::new(wolf));
        system.enable_neighbor_list();
        system
    }

    for (label, cell) in [
        ("orthorhombic", UnitCell::ortho(24.0, 24.0, 22.0)),
        ("triclinic", UnitCell::triclinic(24.0, 24.0, 22.0, 82.0, 85.0, 78.0)),
    ] {
        let mut system = build_bonded_system(cell);
        let cpu_forces = system.forces();

        let Some(mut acc) = try_accelerator() else {
            return;
        };
        acc.set_gpu_bonded(true);
        acc.set_gpu_exclusions(true);
        acc.set_gpu_neighbor_list(true);
        acc.set_coulomb_neighbor_list(true);
        let provider = GpuForceProvider::new(acc).with_strict_mode(true);

        let gpu_f1 = eval_gpu_forces(&provider, &system);
        let gpu_f2 = eval_gpu_forces(&provider, &system);

        let diff = max_force_diff(&cpu_forces, &gpu_f1);
        assert!(diff < 1e-10, "{label}: GPU bonded+exclusions vs CPU max diff = {diff:.3e}");
        for (i, (a, b)) in gpu_f1.iter().zip(&gpu_f2).enumerate() {
            for d in 0..3 {
                assert_eq!(
                    a[d].to_bits(),
                    b[d].to_bits(),
                    "{label}: atom {i} axis {d} GPU bonded+exclusions bit determinism"
                );
            }
        }
        let (b_calls, lj_calls, coul_calls) = provider.stats().bonded_snapshot();
        assert_eq!(b_calls, 2);
        assert_eq!(lj_calls, 2);
        assert_eq!(coul_calls, 2);

        // Mutating bonded potential & LJ scale must invalidate device caches immediately.
        system.set_bond_potential(("C", "N"), Box::new(Harmonic { k: 515.0, x0: 1.38 }));
        system.add_improper_dihedral(
            0,
            2,
            1,
            5,
            Box::new(Torsion {
                n: 3,
                k: 2.1,
                delta: 0.4,
            }),
        );
        system.set_lennard_jones_scale(0, 3, 0.75);
        let cpu_mut = system.forces();
        let gpu_mut = eval_gpu_forces(&provider, &system);
        let diff_mut = max_force_diff(&cpu_mut, &gpu_mut);
        assert!(
            diff_mut < 1e-10,
            "{label}: post-mutation GPU bonded+exclusions vs CPU diff = {diff_mut:.3e}"
        );

        // Also verify Ewald/PME (mode == 1) Coulomb exclusions on device with bit determinism.
        let mut ewald = SharedEwald::new(Ewald::new(8.0, 5, Some(0.32)));
        ewald.set_restriction(PairRestriction::Scale14(1.0 / 1.2));
        system.set_coulomb_potential(Box::new(ewald));
        let cpu_ewald = system.forces();
        let Some(mut acc_e) = try_accelerator() else {
            return;
        };
        acc_e.set_gpu_bonded(true);
        acc_e.set_gpu_exclusions(true);
        acc_e.set_gpu_pme(false);
        acc_e.set_gpu_neighbor_list(true);
        acc_e.set_coulomb_neighbor_list(true);
        let provider_e = GpuForceProvider::new(acc_e).with_strict_mode(true);
        let gpu_e1 = eval_gpu_forces(&provider_e, &system);
        let gpu_e2 = eval_gpu_forces(&provider_e, &system);
        let diff_e = max_force_diff(&cpu_ewald, &gpu_e1);
        assert!(diff_e < 1e-9, "{label}: Ewald GPU bonded+exclusions vs CPU diff = {diff_e:.3e}");
        for (i, (a, b)) in gpu_e1.iter().zip(&gpu_e2).enumerate() {
            for d in 0..3 {
                assert_eq!(
                    a[d].to_bits(),
                    b[d].to_bits(),
                    "{label}: Ewald atom {i} axis {d} determinism"
                );
            }
        }
    }
}

/// Verify O4 single-pass fused LJ (`LennardJonesAB` + `LennardJones`) + real-space
/// Coulomb (Wolf & Ewald) on orthorhombic and triclinic cells, plus 10-step
/// GPU-resident constrained NVT trajectory parity and byte-exact fresh-provider
/// segmented restart (`0->10` vs `0->5 + 5->10`).
#[test]
fn gpu_fused_nonbonded_and_resident_nvt_match_cpu_and_restart_byte_exact() {
    use gumol_core::sys::{BondConstraintDesc, ConstraintTopologyDesc, WaterConstraintDesc};
    use gumol_core::{
        CoulombicPotential, Ewald, Harmonic, LennardJones, LennardJonesAB, Molecule,
        PairInteraction, PairRestriction, Particle, SharedEwald, Torsion, Wolf,
    };
    use std::sync::Arc;

    fn build_amber_ab_water_alkane_system(cell: UnitCell) -> (System, ConstraintTopologyDesc) {
        let mut system = System::with_cell(cell);
        let oh = 0.9572_f64;
        let half_ang = (104.52_f64 / 2.0).to_radians();
        let hh = 2.0 * oh * half_ang.sin();
        let hx = oh * half_ang.sin();
        let hz = oh * half_ang.cos();

        let mut waters = Vec::new();
        let mut bonds_desc = Vec::new();
        let mut cluster_offsets = vec![0_u32];
        let mut idx = 0_u32;

        // 4x4x4 = 64 rigid waters (192 atoms) + 16 4-atom chains (64 atoms) = 256 atoms.
        for ix in 0..4 {
            for iy in 0..4 {
                for iz in 0..4 {
                    let base = Vector3D::new(
                        1.8 + 4.8 * ix as f64 + 0.1 * ((iy + iz) as f64),
                        1.8 + 4.8 * iy as f64 + 0.08 * (ix as f64),
                        1.8 + 4.8 * iz as f64 - 0.07 * (iy as f64),
                    );
                    let mut o = Particle::new("OW");
                    o.position = base;
                    o.velocity = Vector3D::new(
                        0.002 * ((ix as f64) - 1.5),
                        -0.0015 * ((iy as f64) - 1.5),
                        0.001 * ((iz as f64) - 1.5),
                    );
                    o.mass = 15.9994;
                    o.charge = -0.834;
                    let mut h1 = Particle::new("HW");
                    h1.position = base + Vector3D::new(hx, 0.0, hz);
                    h1.velocity = o.velocity + Vector3D::new(0.0005, -0.0003, 0.0002);
                    h1.mass = 1.008;
                    h1.charge = 0.417;
                    let mut h2 = Particle::new("HW");
                    h2.position = base + Vector3D::new(-hx, 0.0, hz);
                    h2.velocity = o.velocity + Vector3D::new(-0.0004, 0.0004, -0.0002);
                    h2.mass = 1.008;
                    h2.charge = 0.417;
                    let mut mol = Molecule::new(o);
                    mol.add_particle_bonded_to(0, h1);
                    mol.add_particle_bonded_to(0, h2);
                    system.add_molecule(mol);
                    waters.push(WaterConstraintDesc {
                        oxygen: idx,
                        hydrogen_a: idx + 1,
                        hydrogen_b: idx + 2,
                        oxygen_hydrogen: oh,
                        hydrogen_hydrogen: hh,
                        inv_mass_oxygen: 1.0 / 15.9994,
                        inv_mass_hydrogen: 1.0 / 1.008,
                    });
                    idx += 3;
                }
            }
        }

        // 16 small C-C-N-H chains with SHAKE N-H bond + AmberAB + LennardJones pairs.
        let ch = 1.09_f64;
        for c in 0..16 {
            let gx = c % 4;
            let gy = (c / 4) % 4;
            let origin = Vector3D::new(
                4.2 + 4.8 * gx as f64,
                4.2 + 4.8 * gy as f64,
                21.5 + 0.25 * (gx as f64),
            );
            let mut p0 = Particle::new("CT");
            p0.position = origin;
            p0.velocity = Vector3D::new(0.001, -0.001, 0.0008);
            p0.mass = 12.011;
            p0.charge = -0.15;
            let mut p1 = Particle::new("CT");
            p1.position = origin + Vector3D::new(1.52, 0.05, 0.02);
            p1.velocity = Vector3D::new(-0.001, 0.0012, -0.0005);
            p1.mass = 12.011;
            p1.charge = 0.05;
            let mut p2 = Particle::new("NT");
            p2.position = origin + Vector3D::new(2.32, 1.24, 0.14);
            p2.velocity = Vector3D::new(0.0006, -0.0007, 0.0011);
            p2.mass = 14.007;
            p2.charge = -0.25;
            let mut p3 = Particle::new("HT");
            p3.position = p2.position + Vector3D::new(0.0, ch, 0.0);
            p3.velocity = Vector3D::new(-0.0008, 0.0002, 0.0006);
            p3.mass = 1.008;
            p3.charge = 0.35;

            let mut mol = Molecule::new(p0);
            mol.add_particle_bonded_to(0, p1);
            mol.add_particle_bonded_to(1, p2);
            mol.add_particle_bonded_to(2, p3);
            system.add_molecule(mol);

            bonds_desc.push(BondConstraintDesc {
                i: idx + 2,
                j: idx + 3,
                distance: ch,
                inv_mass_i: 1.0 / 14.007,
                inv_mass_j: 1.0 / 1.008,
            });
            cluster_offsets.push(bonds_desc.len() as u32);
            idx += 4;
        }

        // Mix AmberAB (`POT_LJ_AB`, including zero-LJ water HW!) and LennardJones (`POT_LJ`).
        let ab = |sig: f64, eps: f64| {
            let s6 = sig.powi(6);
            LennardJonesAB {
                a: 4.0 * eps * s6 * s6,
                b: 4.0 * eps * s6,
            }
        };
        let mut pair_ow_ow = PairInteraction::new(Box::new(ab(3.1506, 0.000636)), 9.0);
        pair_ow_ow.set_restriction(PairRestriction::Scale14(0.5));
        system.set_pair_potential(("OW", "OW"), pair_ow_ow);

        for other in ["OW", "HW", "CT", "NT", "HT"] {
            let mut zero_ab =
                PairInteraction::new(Box::new(LennardJonesAB { a: 0.0, b: 0.0 }), 9.0);
            zero_ab.set_restriction(PairRestriction::Scale14(0.5));
            system.set_pair_potential(("HW", other), zero_ab);
        }
        for &(a, b, sig, eps, use_ab) in &[
            ("OW", "CT", 3.27, 0.00050, true),
            ("OW", "NT", 3.20, 0.00060, true),
            ("OW", "HT", 2.60, 0.00015, true),
            ("CT", "CT", 3.40, 0.00046, true),
            ("CT", "NT", 3.30, 0.00052, false),
            ("CT", "HT", 2.90, 0.00018, false),
            ("NT", "NT", 3.25, 0.00065, false),
            ("NT", "HT", 2.75, 0.00020, false),
            ("HT", "HT", 2.40, 0.00008, true),
        ] {
            let mut p = if use_ab {
                PairInteraction::new(Box::new(ab(sig, eps)), 9.0)
            } else {
                PairInteraction::new(
                    Box::new(LennardJones {
                        sigma: sig,
                        epsilon: eps,
                    }),
                    9.0,
                )
            };
            p.set_restriction(PairRestriction::Scale14(0.5));
            system.set_pair_potential((a, b), p);
        }

        system.set_bond_potential(("OW", "HW"), Box::new(Harmonic { k: 0.3, x0: oh }));
        system.set_bond_potential(("CT", "CT"), Box::new(Harmonic { k: 0.25, x0: 1.52 }));
        system.set_bond_potential(("CT", "NT"), Box::new(Harmonic { k: 0.28, x0: 1.46 }));
        system.set_bond_potential(("NT", "HT"), Box::new(Harmonic { k: 0.35, x0: ch }));
        system.set_angle_potential(
            ("HW", "OW", "HW"),
            Box::new(Harmonic {
                k: 0.08,
                x0: 1.8242,
            }),
        );
        system.set_angle_potential(("CT", "CT", "NT"), Box::new(Harmonic { k: 0.06, x0: 1.91 }));
        system.set_angle_potential(("CT", "NT", "HT"), Box::new(Harmonic { k: 0.05, x0: 1.90 }));
        system.set_dihedral_potential(
            ("CT", "CT", "NT", "HT"),
            Box::new(Torsion {
                n: 3,
                k: 0.004,
                delta: 0.0,
            }),
        );

        let mut wolf = Wolf::new(9.0);
        wolf.set_restriction(PairRestriction::Scale14(1.0 / 1.2));
        system.set_coulomb_potential(Box::new(wolf));
        system.enable_neighbor_list();
        system.update_neighbor_list();

        let topo = ConstraintTopologyDesc {
            topology_revision: system.topology_revision(),
            natoms: system.size(),
            waters,
            bonds: bonds_desc,
            cluster_offsets,
        };
        (system, topo)
    }

    // 1. Fused nonbonded parity (AmberAB + LJ + Wolf & Ewald) on ortho & triclinic cells.
    for (label, cell) in [
        ("orthorhombic", UnitCell::ortho(24.0, 24.0, 26.0)),
        ("triclinic", UnitCell::triclinic(24.0, 24.0, 26.0, 84.0, 86.0, 80.0)),
    ] {
        let (mut system, _) = build_amber_ab_water_alkane_system(cell);
        let cpu_wolf = system.forces();

        let Some(mut acc_fused) = try_accelerator() else {
            return;
        };
        acc_fused.set_gpu_fused_nonbonded(true);
        acc_fused.set_gpu_bonded(true);
        acc_fused.set_gpu_exclusions(true);
        acc_fused.set_gpu_neighbor_list(true);
        acc_fused.set_coulomb_neighbor_list(true);
        let prov_fused = GpuForceProvider::new(acc_fused).with_strict_mode(true);

        let Some(mut acc_unfused) = try_accelerator() else {
            return;
        };
        acc_unfused.set_gpu_fused_nonbonded(false);
        acc_unfused.set_gpu_bonded(true);
        acc_unfused.set_gpu_exclusions(true);
        acc_unfused.set_gpu_neighbor_list(true);
        acc_unfused.set_coulomb_neighbor_list(true);
        let prov_unfused = GpuForceProvider::new(acc_unfused).with_strict_mode(true);

        let f1 = eval_gpu_forces(&prov_fused, &system);
        let f2 = eval_gpu_forces(&prov_fused, &system);
        let u1 = eval_gpu_forces(&prov_unfused, &system);
        assert_eq!(prov_fused.stats().o4_snapshot().0, 2, "{label}: fused calls");
        assert_eq!(prov_unfused.stats().o4_snapshot().0, 0, "{label}: unfused calls");
        let diff_cpu = max_force_diff(&cpu_wolf, &f1);
        let diff_ab = max_force_diff(&u1, &f1);
        assert!(diff_cpu < 1e-10, "{label}: fused Wolf vs CPU diff = {diff_cpu:.3e}");
        assert!(diff_ab < 1e-12, "{label}: fused vs unfused Wolf diff = {diff_ab:.3e}");
        for (i, (a, b)) in f1.iter().zip(&f2).enumerate() {
            for d in 0..3 {
                assert_eq!(a[d].to_bits(), b[d].to_bits(), "{label}: fused Wolf atom {i} axis {d}");
            }
        }

        // Ewald mode=1 fused check
        let mut ewald = SharedEwald::new(Ewald::new(9.0, 5, Some(0.30)));
        ewald.set_restriction(PairRestriction::Scale14(1.0 / 1.2));
        system.set_coulomb_potential(Box::new(ewald));
        let cpu_ewald = system.forces();
        let Some(mut acc_ef) = try_accelerator() else {
            return;
        };
        acc_ef.set_gpu_fused_nonbonded(true);
        acc_ef.set_gpu_pme(false);
        acc_ef.set_gpu_bonded(true);
        acc_ef.set_gpu_exclusions(true);
        acc_ef.set_gpu_neighbor_list(true);
        acc_ef.set_coulomb_neighbor_list(true);
        let prov_ef = GpuForceProvider::new(acc_ef).with_strict_mode(true);
        let ef1 = eval_gpu_forces(&prov_ef, &system);
        let ef2 = eval_gpu_forces(&prov_ef, &system);
        assert_eq!(prov_ef.stats().o4_snapshot().0, 2, "{label}: Ewald fused calls");
        let diff_ec = max_force_diff(&cpu_ewald, &ef1);
        assert!(diff_ec < 1e-9, "{label}: fused Ewald vs CPU diff = {diff_ec:.3e}");
        // Classical host Ewald::k_space_forces reduces k-vectors via Rayon
        // ThreadLocalVec (2-ULP order drift across 12 threads), so assert tight
        // repeat agreement (< 1e-13) and direct fused-vs-unfused parity (< 1e-12).
        let diff_repeat = max_force_diff(&ef1, &ef2);
        assert!(diff_repeat < 1e-13, "{label}: fused Ewald repeat diff = {diff_repeat:.3e}");
        let Some(mut acc_eu) = try_accelerator() else {
            return;
        };
        acc_eu.set_gpu_fused_nonbonded(false);
        acc_eu.set_gpu_pme(false);
        acc_eu.set_gpu_bonded(true);
        acc_eu.set_gpu_exclusions(true);
        acc_eu.set_gpu_neighbor_list(true);
        acc_eu.set_coulomb_neighbor_list(true);
        let prov_eu = GpuForceProvider::new(acc_eu).with_strict_mode(true);
        let eu1 = eval_gpu_forces(&prov_eu, &system);
        let diff_eab = max_force_diff(&eu1, &ef1);
        assert!(diff_eab < 1e-12, "{label}: fused vs unfused Ewald diff = {diff_eab:.3e}");
    }

    // 2. 10-step GPU-resident constrained NVT parity & byte-exact segmented restart (0->10 vs 0->5+5->10).
    let cell = UnitCell::ortho(24.0, 24.0, 26.0);
    let (base_sys, topo) = build_amber_ab_water_alkane_system(cell);
    let dt = 2.0_f64;
    let init_forces = base_sys.forces();
    let init_accel: Vec<Vector3D> = base_sys
        .particles()
        .mass
        .iter()
        .zip(&init_forces)
        .map(|(&m, &f)| if m > 0.0 { f / m } else { Vector3D::zero() })
        .collect();

    let make_provider = || -> Option<Arc<GpuForceProvider>> {
        let mut acc = try_accelerator()?;
        acc.set_gpu_fused_nonbonded(true);
        acc.set_gpu_integrator(true);
        acc.set_gpu_constraints(true);
        acc.set_gpu_bonded(true);
        acc.set_gpu_exclusions(true);
        acc.set_gpu_neighbor_list(true);
        acc.set_coulomb_neighbor_list(true);
        Some(Arc::new(GpuForceProvider::new(acc).with_strict_mode(true)))
    };

    // Uninterrupted 0->10 (deferred host sync on steps 1..4 and 6..9)
    let mut sys_direct = base_sys.clone();
    let mut accel_direct = init_accel.clone();
    let Some(prov_direct) = make_provider() else {
        return;
    };
    sys_direct.set_force_provider(prov_direct.clone());
    let mut ke_direct = Vec::new();
    for step in 1..=10 {
        let sync_pv = step == 5 || step == 10;
        let sync_acc = step == 10;
        let mut scale_fn = |ke: f64| -> f64 { 1.0 + 1e-4 * (0.01 - ke).clamp(-1.0, 1.0) };
        let out = prov_direct
            .gpu_resident_nvt_step(
                &mut sys_direct,
                101,
                &mut accel_direct,
                dt,
                Some((&topo, 1e-10, 1e-4, 1e-12)),
                &mut scale_fn,
                sync_pv,
                sync_acc,
            )
            .expect("direct resident step ok")
            .expect("direct resident step ran on device");
        assert!(out.max_constraint_rel_err < 1e-9);
        ke_direct.push(out.kinetic_energy);
    }
    assert_eq!(prov_direct.stats().o4_snapshot(), (10, 10));

    // Segmented fresh-provider restart: 0->5, then fresh provider + restored arrays 5->10
    let mut sys_split = base_sys.clone();
    let mut accel_split = init_accel.clone();
    let Some(prov_seg1) = make_provider() else {
        return;
    };
    sys_split.set_force_provider(prov_seg1.clone());
    let mut ke_split = Vec::new();
    for step in 1..=5 {
        let sync_pv = step == 5;
        let sync_acc = step == 5;
        let mut scale_fn = |ke: f64| -> f64 { 1.0 + 1e-4 * (0.01 - ke).clamp(-1.0, 1.0) };
        let out = prov_seg1
            .gpu_resident_nvt_step(
                &mut sys_split,
                201,
                &mut accel_split,
                dt,
                Some((&topo, 1e-10, 1e-4, 1e-12)),
                &mut scale_fn,
                sync_pv,
                sync_acc,
            )
            .expect("seg1 resident step ok")
            .expect("seg1 resident step ran on device");
        ke_split.push(out.kinetic_energy);
    }
    let Some(prov_seg2) = make_provider() else {
        return;
    };
    sys_split.set_force_provider(prov_seg2.clone());
    for step in 6..=10 {
        let sync_pv = step == 10;
        let sync_acc = step == 10;
        let mut scale_fn = |ke: f64| -> f64 { 1.0 + 1e-4 * (0.01 - ke).clamp(-1.0, 1.0) };
        let out = prov_seg2
            .gpu_resident_nvt_step(
                &mut sys_split,
                202,
                &mut accel_split,
                dt,
                Some((&topo, 1e-10, 1e-4, 1e-12)),
                &mut scale_fn,
                sync_pv,
                sync_acc,
            )
            .expect("seg2 resident step ok")
            .expect("seg2 resident step ran on device");
        ke_split.push(out.kinetic_energy);
    }

    // Assert BIT-FOR-BIT equality across 0->10 vs 0->5 + 5->10!
    for (s, (&a, &b)) in ke_direct.iter().zip(&ke_split).enumerate() {
        assert_eq!(a.to_bits(), b.to_bits(), "step {} KE restart mismatch", s + 1);
    }
    for (i, (p1, p2)) in sys_direct
        .particles()
        .position
        .iter()
        .zip(sys_split.particles().position)
        .enumerate()
    {
        for d in 0..3 {
            assert_eq!(p1[d].to_bits(), p2[d].to_bits(), "pos atom {i} axis {d} restart");
        }
    }
    for (i, (v1, v2)) in sys_direct
        .particles()
        .velocity
        .iter()
        .zip(sys_split.particles().velocity)
        .enumerate()
    {
        for d in 0..3 {
            assert_eq!(v1[d].to_bits(), v2[d].to_bits(), "vel atom {i} axis {d} restart");
        }
    }
    for (i, (a1, a2)) in accel_direct.iter().zip(&accel_split).enumerate() {
        for d in 0..3 {
            assert_eq!(a1[d].to_bits(), a2[d].to_bits(), "accel atom {i} axis {d} restart");
        }
    }

    // 3. Compare 10-step GPU-resident against non-resident host-coordinated GPU steps (<1e-11 Å).
    let mut sys_ref = base_sys.clone();
    let mut accel_ref = init_accel;
    let Some(prov_ref) = make_provider() else {
        return;
    };
    let mut forces_ref = Vec::new();
    for _step in 1..=10 {
        let prev_pos = sys_ref.particles().position.to_vec();
        let (pos, vel) = sys_ref.positions_and_velocities_mut();
        for ((p, v), a) in pos.iter_mut().zip(vel.iter_mut()).zip(&accel_ref) {
            *v += 0.5 * dt * *a;
            *p += *v * dt;
        }
        let unc = sys_ref.particles().position.to_vec();
        prov_ref
            .constrain_positions(
                &topo,
                &cell,
                &cell,
                &prev_pos,
                sys_ref.positions_mut(),
                1e-10,
                1e-4,
            )
            .unwrap()
            .unwrap();
        let (pos, vel) = sys_ref.positions_and_velocities_mut();
        for ((p, u), v) in pos.iter().zip(&unc).zip(vel.iter_mut()) {
            *v += (*p - *u) / dt;
        }
        sys_ref.update_neighbor_list();
        prov_ref.try_forces_into(&sys_ref, &mut forces_ref).unwrap();
        for ((&m, a), f) in
            sys_ref.particles().mass.iter().zip(accel_ref.iter_mut()).zip(&forces_ref)
        {
            *a = if m > 0.0 { *f / m } else { Vector3D::zero() };
        }
        for (v, a) in sys_ref.velocities_mut().iter_mut().zip(&accel_ref) {
            *v += 0.5 * dt * *a;
        }
        let pos_snap = sys_ref.particles().position.to_vec();
        prov_ref
            .constrain_velocities(&topo, &cell, &pos_snap, sys_ref.velocities_mut(), 1e-12)
            .unwrap()
            .unwrap();
        let ke = sys_ref.kinetic_energy();
        let alpha = 1.0 + 1e-4 * (0.01 - ke).clamp(-1.0, 1.0);
        for v in sys_ref.velocities_mut() {
            *v *= alpha;
        }
    }
    let max_pos_err = max_force_diff(sys_direct.particles().position, sys_ref.particles().position);
    let max_vel_err = max_force_diff(sys_direct.particles().velocity, sys_ref.particles().velocity);
    assert!(
        max_pos_err < 1e-11,
        "10-step GPU-resident vs host-coordinated max pos diff = {max_pos_err:.3e}"
    );
    assert!(
        max_vel_err < 1e-11,
        "10-step GPU-resident vs host-coordinated max vel diff = {max_vel_err:.3e}"
    );

    // 4. Regression test for GPU-resident Verlet rebuilds when host positions stay unsynced:
    //    boost thermal velocities so atoms move > 1.5 A across 40 deferred-sync steps,
    //    requiring multiple device-side Verlet rebuilds while sync_pv == false!
    let mut sys_drift_res = base_sys.clone();
    for v in sys_drift_res.velocities_mut() {
        *v *= 18.0;
    }
    let drift_init_forces = sys_drift_res.forces();
    let drift_init_accel: Vec<Vector3D> = sys_drift_res
        .particles()
        .mass
        .iter()
        .zip(&drift_init_forces)
        .map(|(&m, &f)| if m > 0.0 { f / m } else { Vector3D::zero() })
        .collect();
    let mut sys_drift_sync = sys_drift_res.clone();
    let mut acc_drift_res = drift_init_accel.clone();
    let mut acc_drift_sync = drift_init_accel;

    let Some(prov_drift_res) = make_provider() else {
        return;
    };
    let Some(prov_drift_sync) = make_provider() else {
        return;
    };
    sys_drift_res.set_force_provider(prov_drift_res.clone());
    sys_drift_sync.set_force_provider(prov_drift_sync.clone());

    for step in 1..=40 {
        let mut s1 = |_: f64| 1.0_f64;
        prov_drift_res
            .gpu_resident_nvt_step(
                &mut sys_drift_res,
                301,
                &mut acc_drift_res,
                dt,
                Some((&topo, 1e-10, 1e-4, 1e-12)),
                &mut s1,
                step == 40,
                step == 40,
            )
            .expect("deferred-sync resident step ok")
            .expect("deferred-sync resident step ran on device");

        let mut s2 = |_: f64| 1.0_f64;
        prov_drift_sync
            .gpu_resident_nvt_step(
                &mut sys_drift_sync,
                302,
                &mut acc_drift_sync,
                dt,
                Some((&topo, 1e-10, 1e-4, 1e-12)),
                &mut s2,
                true,
                step == 40,
            )
            .expect("every-step-synced resident step ok")
            .expect("every-step-synced resident step ran on device");
    }

    let rebuilds_res = prov_drift_res.accelerator().gpu_neighbor_rebuilds();
    let rebuilds_sync = prov_drift_sync.accelerator().gpu_neighbor_rebuilds();
    assert!(
        rebuilds_res >= 2,
        "GPU-resident Verlet must rebuild on device while host positions are unsynced (got {rebuilds_res})"
    );
    assert_eq!(
        rebuilds_res, rebuilds_sync,
        "deferred-sync rebuild count ({rebuilds_res}) must match every-step-synced ({rebuilds_sync})"
    );
    for (i, (p1, p2)) in sys_drift_res
        .particles()
        .position
        .iter()
        .zip(sys_drift_sync.particles().position)
        .enumerate()
    {
        for d in 0..3 {
            assert_eq!(
                p1[d].to_bits(),
                p2[d].to_bits(),
                "40-step deferred vs synced atom {i} axis {d} bit-exactness"
            );
        }
    }
}

#[test]
fn gpu_verlet_o5_on_device_binning_bitonic_and_dense_fallback_match_cpu() {
    let Some(acc) = try_accelerator() else {
        return;
    };
    let mut acc = acc;
    acc.set_gpu_neighbor_list(true);
    let provider = GpuForceProvider::new(acc).with_strict_mode(true);

    // 1. Orthorhombic, skewed triclinic (with negative & wrapped coords), infinite,
    //    and multi-chunk (>256 spatial bins: 56 A / 7.8 A = 7 -> 7x7x7 = 343 bins) cells.
    let cells = [
        ("orthorhombic", UnitCell::ortho(22.0, 24.0, 26.0), 8.0, 6_usize),
        (
            "triclinic_wrapped",
            UnitCell::triclinic(22.0, 24.0, 26.0, 78.0, 82.0, 85.0),
            8.0,
            6,
        ),
        ("infinite", UnitCell::infinite(), 12.0, 4),
        ("multi_chunk_343_bins", UnitCell::ortho(56.0, 56.0, 56.0), 6.0, 7),
    ];
    assert_eq!(
        gumol_core::sys::cell_bin_dimensions(&UnitCell::ortho(56.0, 56.0, 56.0), 7.8),
        [7, 7, 7],
        "multi-chunk fixture must span >256 spatial bins"
    );
    for (label, cell, cutoff, side) in cells {
        let mut sys = System::with_cell(cell);
        let mut seed: u64 = 0x05_c0de_1234_5678;
        let mut next_u = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed as f64) / (u64::MAX as f64)
        };
        let is_inf = cell.is_infinite();
        for ix in 0..side {
            for iy in 0..side {
                for iz in 0..side {
                    let pos = if is_inf {
                        Vector3D::new(
                            (ix as f64 - 1.5) * 4.1 + 0.3 * next_u(),
                            (iy as f64 - 1.5) * 4.1 + 0.3 * next_u(),
                            (iz as f64 - 1.5) * 4.1 + 0.3 * next_u(),
                        )
                    } else {
                        // Deliberately shift fractional coordinates into [-1, 2) to stress
                        // on-device `wrap_unit` periodic binning.
                        let frac = Vector3D::new(
                            (ix as f64 + 0.15 + 0.2 * next_u()) / (side as f64) - 0.5,
                            (iy as f64 + 0.15 + 0.2 * next_u()) / (side as f64) + 0.5,
                            (iz as f64 + 0.15 + 0.2 * next_u()) / (side as f64) - 1.0,
                        );
                        cell.matrix() * frac
                    };
                    let mut p = Particle::with_position("Ar", pos);
                    p.mass = 39.948;
                    sys.add_molecule(gumol_core::Molecule::new(p));
                    if label == "multi_chunk_343_bins" {
                        // Add an interacting partner 3.6 A away inside every cell (including
                        // bins 256..342 in the second prefix-sum chunk) so non-zero forces
                        // directly validate cross-chunk offsets and occupancy.
                        let mut p2 =
                            Particle::with_position("Ar", pos + Vector3D::new(3.6, 0.25, -0.15));
                        p2.mass = 39.948;
                        sys.add_molecule(gumol_core::Molecule::new(p2));
                    }
                }
            }
        }
        let mut pair = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.4,
                epsilon: 0.996,
            }),
            cutoff,
        );
        pair.set_restriction(PairRestriction::None);
        sys.set_pair_potential(("Ar", "Ar"), pair);
        sys.enable_neighbor_list();

        let cpu_forces = sys.forces();
        let max_cpu_force = cpu_forces.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);
        assert!(
            max_cpu_force > 1e-3,
            "O5 {label} fixture must have nonzero interacting forces (max={max_cpu_force:.3e})"
        );
        if label == "multi_chunk_343_bins" {
            // Confirm late-chunk bins (bin >= 256 out of 343) carry nonzero interacting forces.
            let mut late_chunk_atoms = 0usize;
            let mut late_chunk_max_force = 0.0_f64;
            let mut atom_cell = Vec::new();
            let mut cell_offsets = Vec::new();
            let mut cell_atoms = Vec::new();
            let _ = gumol_core::sys::build_cell_bins(
                &sys.cell,
                sys.particles().position,
                cutoff + (cutoff * 0.3).min(2.0),
                &mut atom_cell,
                &mut cell_offsets,
                &mut cell_atoms,
            )
            .expect("cell bins");
            for (idx, &bin) in atom_cell.iter().enumerate() {
                if bin >= 256 {
                    late_chunk_atoms += 1;
                    late_chunk_max_force = late_chunk_max_force.max(cpu_forces[idx].norm());
                }
            }
            assert!(late_chunk_atoms > 0 && late_chunk_max_force > 1e-3);
        }
        let gpu_forces_1 = eval_gpu_forces(&provider, &sys);
        let diff = max_force_diff(&cpu_forces, &gpu_forces_1);
        assert!(diff < 1e-10, "O5 {label} GPU Verlet vs CPU max diff = {diff:.3e}");

        // Force a fresh rebuild via a second provider and verify bit-for-bit identical forces.
        let mut acc2 = try_accelerator().expect("second accelerator");
        acc2.set_gpu_neighbor_list(true);
        let provider2 = GpuForceProvider::new(acc2).with_strict_mode(true);
        let gpu_forces_2 = eval_gpu_forces(&provider2, &sys);
        for (i, (a, b)) in gpu_forces_1.iter().zip(&gpu_forces_2).enumerate() {
            for d in 0..3 {
                assert_eq!(
                    a[d].to_bits(),
                    b[d].to_bits(),
                    "O5 {label} bit-determinism mismatch atom {i} axis {d}"
                );
            }
        }
    }

    // 2. Dense fallback test: 1,089 atoms (11x11x9) in an infinite cell with cutoff 100 A
    //    so EVERY atom has 1,088 > 1,024 neighbors, exercising the global Shellsort fallback.
    let mut dense = System::with_cell(UnitCell::infinite());
    for ix in 0..11 {
        for iy in 0..11 {
            for iz in 0..9 {
                let pos = Vector3D::new(ix as f64 * 3.8, iy as f64 * 3.8, iz as f64 * 3.8);
                let mut p = Particle::with_position("Ar", pos);
                p.mass = 39.948;
                dense.add_molecule(gumol_core::Molecule::new(p));
            }
        }
    }
    let mut pair = PairInteraction::new(
        Box::new(LennardJones {
            sigma: 3.4,
            epsilon: 0.996,
        }),
        100.0,
    );
    pair.set_restriction(PairRestriction::None);
    dense.set_pair_potential(("Ar", "Ar"), pair);
    dense.enable_neighbor_list();

    let cpu_dense = dense.forces();
    let gpu_dense = eval_gpu_forces(&provider, &dense);
    let dense_diff = max_force_diff(&cpu_dense, &gpu_dense);
    assert!(
        dense_diff < 1e-10,
        "O5 >1024-neighbor fallback GPU Verlet vs CPU max diff = {dense_diff:.3e}"
    );
    let mut acc_dense2 = try_accelerator().expect("second dense accelerator");
    acc_dense2.set_gpu_neighbor_list(true);
    let provider_dense2 = GpuForceProvider::new(acc_dense2).with_strict_mode(true);
    let gpu_dense_2 = eval_gpu_forces(&provider_dense2, &dense);
    for (i, (a, b)) in gpu_dense.iter().zip(&gpu_dense_2).enumerate() {
        for d in 0..3 {
            assert_eq!(
                a[d].to_bits(),
                b[d].to_bits(),
                "O5 dense fallback bit-determinism mismatch atom {i} axis {d}"
            );
        }
    }
}

fn max_virial_diff(a: &gumol_core::Matrix3, b: &gumol_core::Matrix3) -> f64 {
    let mut max_diff = 0.0_f64;
    for r in 0..3 {
        for c in 0..3 {
            assert!(
                a[r][c].is_finite() && b[r][c].is_finite(),
                "non-finite virial entry [{r}][{c}]: a={} b={}",
                a[r][c],
                b[r][c]
            );
            let diff = (a[r][c] - b[r][c]).abs();
            assert!(diff.is_finite());
            if diff > max_diff {
                max_diff = diff;
            }
        }
    }
    max_diff
}

#[test]
fn gpu_atomic_virial_o6_matches_cpu_bonded_exclusions_and_triclinic() {
    use gumol_core::energy::{Harmonic, Torsion, Wolf};
    use gumol_core::sys::compute::{AtomicVirial, Compute};
    use gumol_core::{CoulombicPotential, Molecule};

    let Some(acc) = try_accelerator() else {
        return;
    };
    let provider = GpuForceProvider::new(acc).with_strict_mode(true);

    let cells = [
        ("orthorhombic_wolf_csr", UnitCell::ortho(22.0, 24.0, 26.0), true),
        (
            "triclinic_wolf_csr",
            UnitCell::triclinic(22.0, 24.0, 26.0, 78.0, 82.0, 85.0),
            true,
        ),
        (
            "triclinic_wolf_tiled",
            UnitCell::triclinic(22.0, 24.0, 26.0, 78.0, 82.0, 85.0),
            false,
        ),
    ];

    for (label, cell, use_nl) in cells {
        let mut system = System::with_cell(cell);
        for mol_idx in 0..8 {
            let ox = 2.0 + (mol_idx % 2) as f64 * 9.0;
            let oy = 2.0 + ((mol_idx / 2) % 2) as f64 * 9.0;
            let oz = 2.0 + (mol_idx / 4) as f64 * 9.5;
            let mut p0 = Particle::with_position("C", Vector3D::new(ox, oy, oz));
            p0.charge = 0.25;
            p0.mass = 12.011;
            let mut p1 =
                Particle::with_position("N", Vector3D::new(ox + 1.45, oy + 0.12, oz + 0.05));
            p1.charge = -0.35;
            p1.mass = 14.007;
            let mut p2 =
                Particle::with_position("C", Vector3D::new(ox + 2.55, oy + 1.05, oz - 0.18));
            p2.charge = 0.45;
            p2.mass = 12.011;
            let mut p3 =
                Particle::with_position("O", Vector3D::new(ox + 3.65, oy + 0.85, oz + 0.92));
            p3.charge = -0.35;
            p3.mass = 15.999;

            let mut mol = Molecule::new(p0);
            mol.add_particle_bonded_to(0, p1);
            mol.add_particle_bonded_to(1, p2);
            mol.add_particle_bonded_to(2, p3);
            system.add_molecule(mol);
        }

        let mut lj_cc = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.4,
                epsilon: 0.45,
            }),
            8.0,
        );
        lj_cc.set_restriction(PairRestriction::Scale14(0.5));
        lj_cc.enable_tail_corrections();
        let mut lj_cn = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.25,
                epsilon: 0.55,
            }),
            8.0,
        );
        lj_cn.set_restriction(PairRestriction::Scale14(0.5));
        lj_cn.enable_tail_corrections();
        let mut lj_co = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.15,
                epsilon: 0.60,
            }),
            8.0,
        );
        lj_co.set_restriction(PairRestriction::Scale14(0.5));
        let mut lj_nn = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.1,
                epsilon: 0.70,
            }),
            8.0,
        );
        lj_nn.set_restriction(PairRestriction::Scale14(0.5));
        let mut lj_no = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.0,
                epsilon: 0.65,
            }),
            8.0,
        );
        lj_no.set_restriction(PairRestriction::Scale14(0.5));
        let mut lj_oo = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 2.95,
                epsilon: 0.80,
            }),
            8.0,
        );
        lj_oo.set_restriction(PairRestriction::Scale14(0.5));

        system.set_pair_potential(("C", "C"), lj_cc);
        system.set_pair_potential(("C", "N"), lj_cn);
        system.set_pair_potential(("C", "O"), lj_co);
        system.set_pair_potential(("N", "N"), lj_nn);
        system.set_pair_potential(("N", "O"), lj_no);
        system.set_pair_potential(("O", "O"), lj_oo);

        system.set_bond_potential(("C", "N"), Box::new(Harmonic { k: 250.0, x0: 1.45 }));
        system.set_bond_potential(("C", "O"), Box::new(Harmonic { k: 310.0, x0: 1.24 }));
        system.set_angle_potential(("C", "N", "C"), Box::new(Harmonic { k: 60.0, x0: 2.05 }));
        system.set_angle_potential(("N", "C", "O"), Box::new(Harmonic { k: 75.0, x0: 2.10 }));
        system.set_dihedral_potential(
            ("C", "N", "C", "O"),
            Box::new(Torsion {
                n: 2,
                k: 3.2,
                delta: 0.4,
            }),
        );
        let mut wolf = Wolf::new(8.0);
        wolf.set_restriction(PairRestriction::Scale14(0.8333333333333334));
        system.set_coulomb_potential(Box::new(wolf));
        if use_nl {
            system.enable_neighbor_list();
        }

        let cpu_forces = system.forces();
        let cpu_virial = AtomicVirial.compute(&system);

        let mut gpu_forces = Vec::new();
        let gpu_virial = provider
            .try_forces_and_virial_into(&system, &mut gpu_forces)
            .expect("GPU force+virial must succeed")
            .expect("GPU force+virial must execute on device");

        let f_diff = max_force_diff(&cpu_forces, &gpu_forces);
        let v_diff = max_virial_diff(&cpu_virial, &gpu_virial);
        assert!(f_diff < 1e-10, "O6 {label} force diff = {f_diff:.3e}");
        assert!(v_diff < 1e-10, "O6 {label} virial diff = {v_diff:.3e}");
    }
    assert!(provider.stats().virial_calls() >= 3);
}

#[cfg(feature = "pme")]
#[test]
fn gpu_spme_virial_o6_matches_cpu_ortho_and_triclinic() {
    use gumol_core::energy::{Harmonic, Pme, SharedPme};
    use gumol_core::sys::compute::{AtomicVirial, Compute};
    use gumol_core::{units, Molecule};

    let Some(acc) = try_accelerator() else {
        return;
    };
    let provider = GpuForceProvider::new(acc).with_strict_mode(true);

    let build_water_box = |cell: UnitCell| -> System {
        let mut system = System::with_cell(cell);
        let oh = 0.9572;
        let half_ang = (104.52_f64.to_radians()) * 0.5;
        let side = 3_usize;
        let spacing = 7.0;
        let mut idx = 0usize;
        for ix in 0..side {
            for iy in 0..side {
                for iz in 0..side {
                    let ox = Vector3D::new(
                        (ix as f64 + 0.5) * spacing,
                        (iy as f64 + 0.5) * spacing,
                        (iz as f64 + 0.5) * spacing,
                    );
                    let mut o = Particle::with_position("O", ox);
                    o.mass = 15.9994;
                    o.charge = -0.834;
                    let mut h1 = Particle::with_position(
                        "H",
                        ox + Vector3D::new(oh * half_ang.sin(), oh * half_ang.cos(), 0.0),
                    );
                    h1.mass = 1.008;
                    h1.charge = 0.417;
                    let mut h2 = Particle::with_position(
                        "H",
                        ox + Vector3D::new(-oh * half_ang.sin(), oh * half_ang.cos(), 0.0),
                    );
                    h2.mass = 1.008;
                    h2.charge = 0.417;
                    let sign = if idx % 2 == 0 { 1.0 } else { -1.0 };
                    let vel = Vector3D::new(0.002 * sign, -0.0015 * sign, 0.0012 * sign);
                    o.velocity = vel;
                    h1.velocity = vel;
                    h2.velocity = vel;
                    let mut mol = Molecule::new(o);
                    mol.add_particle_bonded_to(0, h1);
                    mol.add_particle_bonded_to(0, h2);
                    system.add_molecule(mol);
                    idx += 1;
                }
            }
        }
        let mut lj_oo = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.15061,
                epsilon: units::from(0.6364, "kJ/mol").unwrap(),
            }),
            8.0,
        );
        lj_oo.set_restriction(PairRestriction::Exclude12);
        lj_oo.enable_tail_corrections();
        system.set_pair_potential(("O", "O"), lj_oo);
        system.set_bond_potential(
            ("O", "H"),
            Box::new(Harmonic {
                k: units::from(379000.0, "kJ/mol/nm^2").unwrap(),
                x0: oh,
            }),
        );
        system.set_angle_potential(
            ("H", "O", "H"),
            Box::new(Harmonic {
                k: units::from(460.0, "kJ/mol").unwrap(),
                x0: 104.52_f64.to_radians(),
            }),
        );
        let pme = Pme::new(8.0, 0.5, 6, None);
        system.set_coulomb_potential(Box::new(SharedPme::new(pme)));
        system.enable_neighbor_list();
        system
    };

    for (label, cell) in [
        ("ortho_spme", UnitCell::ortho(21.0, 21.0, 21.0)),
        ("triclinic_spme", UnitCell::triclinic(21.0, 21.0, 21.0, 80.0, 84.0, 86.0)),
    ] {
        let sys = build_water_box(cell);
        let cpu_forces = sys.forces();
        let cpu_virial = AtomicVirial.compute(&sys);
        let mut gpu_forces = Vec::new();
        let gpu_virial = provider
            .try_forces_and_virial_into(&sys, &mut gpu_forces)
            .expect("GPU SPME force+virial must succeed")
            .expect("GPU SPME force+virial must run on device");
        let f_diff = max_force_diff(&cpu_forces, &gpu_forces);
        let v_diff = max_virial_diff(&cpu_virial, &gpu_virial);
        assert!(f_diff < 1e-10, "O6 {label} force diff = {f_diff:.3e}");
        assert!(v_diff < 1e-10, "O6 {label} virial diff = {v_diff:.3e}");
    }
    assert!(provider.stats().virial_calls() >= 2);
}

#[cfg(feature = "pme")]
#[test]
fn gpu_spme_o7_deterministic_fixed_point_bit_exact_and_cpu_parity() {
    use gumol_core::energy::{Harmonic, Pme, SharedPme};
    use gumol_core::sys::compute::{AtomicVirial, Compute};
    use gumol_core::{units, Molecule};

    let Some(acc_det_1) = try_accelerator() else {
        return;
    };
    assert!(
        acc_det_1.uses_gpu_pme_deterministic(),
        "O7 deterministic fixed-point GPU PME should be enabled by default"
    );
    let provider_1 = GpuForceProvider::new(acc_det_1).with_strict_mode(true);

    let mut acc_det_2 = try_accelerator().expect("second det accelerator");
    acc_det_2.set_gpu_pme_deterministic(true);
    let provider_2 = GpuForceProvider::new(acc_det_2).with_strict_mode(true);

    let mut acc_fp64 = try_accelerator().expect("fp64 atomic accelerator");
    acc_fp64.set_gpu_pme_deterministic(false);
    let provider_fp64 = GpuForceProvider::new(acc_fp64).with_strict_mode(true);

    for (label, cell) in [
        ("ortho_det_spme", UnitCell::ortho(21.0, 21.0, 21.0)),
        ("triclinic_det_spme", UnitCell::triclinic(21.0, 21.0, 21.0, 79.0, 83.0, 86.0)),
    ] {
        let mut system = System::with_cell(cell);
        let oh = 0.9572;
        let half_ang = (104.52_f64.to_radians()) * 0.5;
        for ix in 0..3 {
            for iy in 0..3 {
                for iz in 0..3 {
                    let ox = Vector3D::new(
                        (ix as f64 + 0.4) * 7.0,
                        (iy as f64 + 0.5) * 7.0,
                        (iz as f64 + 0.6) * 7.0,
                    );
                    let mut o = Particle::with_position("O", ox);
                    o.mass = 15.9994;
                    o.charge = -0.834;
                    let mut h1 = Particle::with_position(
                        "H",
                        ox + Vector3D::new(oh * half_ang.sin(), oh * half_ang.cos(), 0.0),
                    );
                    h1.mass = 1.008;
                    h1.charge = 0.417;
                    let mut h2 = Particle::with_position(
                        "H",
                        ox + Vector3D::new(-oh * half_ang.sin(), oh * half_ang.cos(), 0.0),
                    );
                    h2.mass = 1.008;
                    h2.charge = 0.417;
                    let mut mol = Molecule::new(o);
                    mol.add_particle_bonded_to(0, h1);
                    mol.add_particle_bonded_to(0, h2);
                    system.add_molecule(mol);
                }
            }
        }
        let mut lj_oo = PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.15061,
                epsilon: units::from(0.6364, "kJ/mol").unwrap(),
            }),
            8.0,
        );
        lj_oo.set_restriction(PairRestriction::Exclude12);
        system.set_pair_potential(("O", "O"), lj_oo);
        system.set_bond_potential(
            ("O", "H"),
            Box::new(Harmonic {
                k: units::from(379000.0, "kJ/mol/nm^2").unwrap(),
                x0: oh,
            }),
        );
        let pme = Pme::new(8.0, 0.5, 6, None);
        system.set_coulomb_potential(Box::new(SharedPme::new(pme)));
        system.enable_neighbor_list();

        let cpu_forces = system.forces();
        let cpu_virial = AtomicVirial.compute(&system);

        let mut f_ref = Vec::new();
        let v_ref = provider_1
            .try_forces_and_virial_into(&system, &mut f_ref)
            .expect("det pme eval 1")
            .expect("det pme virial 1");

        // Verify bit-for-bit identical forces and virials across 5 repeats and independent provider.
        for rep in 0..5 {
            let mut f_rep = Vec::new();
            let v_rep = provider_1
                .try_forces_and_virial_into(&system, &mut f_rep)
                .expect("det pme repeat")
                .expect("det pme virial repeat");
            for (i, (a, b)) in f_ref.iter().zip(&f_rep).enumerate() {
                for d in 0..3 {
                    assert_eq!(
                        a[d].to_bits(),
                        b[d].to_bits(),
                        "O7 {label} repeat {rep} force bit mismatch atom {i} axis {d}"
                    );
                }
            }
            for r in 0..3 {
                for c in 0..3 {
                    assert_eq!(
                        v_ref[r][c].to_bits(),
                        v_rep[r][c].to_bits(),
                        "O7 {label} repeat {rep} virial bit mismatch [{r}][{c}]"
                    );
                }
            }
        }

        let mut f_p2 = Vec::new();
        let v_p2 = provider_2
            .try_forces_and_virial_into(&system, &mut f_p2)
            .expect("det pme provider 2")
            .expect("det pme virial provider 2");
        for (i, (a, b)) in f_ref.iter().zip(&f_p2).enumerate() {
            for d in 0..3 {
                assert_eq!(
                    a[d].to_bits(),
                    b[d].to_bits(),
                    "O7 {label} provider-2 force bit mismatch atom {i} axis {d}"
                );
            }
        }
        for r in 0..3 {
            for c in 0..3 {
                assert_eq!(v_ref[r][c].to_bits(), v_p2[r][c].to_bits());
            }
        }

        // Verify < 1e-10 parity vs CPU R2C SPME and vs FP64 atomicAdd GPU SPME.
        let mut f_fp64 = Vec::new();
        let v_fp64 = provider_fp64
            .try_forces_and_virial_into(&system, &mut f_fp64)
            .expect("fp64 atomic pme eval")
            .expect("fp64 atomic pme virial");
        let diff_cpu_f = max_force_diff(&cpu_forces, &f_ref);
        let diff_cpu_v = max_virial_diff(&cpu_virial, &v_ref);
        let diff_fp64_f = max_force_diff(&f_fp64, &f_ref);
        let diff_fp64_v = max_virial_diff(&v_fp64, &v_ref);
        assert!(diff_cpu_f < 1e-10, "O7 {label} det vs CPU force diff = {diff_cpu_f:.3e}");
        assert!(diff_cpu_v < 1e-10, "O7 {label} det vs CPU virial diff = {diff_cpu_v:.3e}");
        assert!(
            diff_fp64_f < 1e-10,
            "O7 {label} det vs FP64 atomic force diff = {diff_fp64_f:.3e}"
        );
        assert!(
            diff_fp64_v < 1e-10,
            "O7 {label} det vs FP64 atomic virial diff = {diff_fp64_v:.3e}"
        );
    }
}
