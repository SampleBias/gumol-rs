// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Integration test for O6 GPU-virial-accelerated constrained C-rescale NPT.

#![cfg(all(feature = "gpu", feature = "pme"))]

use std::sync::Arc;

use gumol::energy::{Harmonic, LennardJones, PairInteraction, PairRestriction, Pme, SharedPme};
use gumol::gpu::{GpuAccelerator, GpuForceProvider};
use gumol::sim::md::{CRescaleBarostat, ConstraintPolicy, Integrator};
use gumol::{units, ForceProvider, Molecule, Particle, System, UnitCell, Vector3D};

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

fn build_water_box(cell: UnitCell) -> System {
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
}

#[test]
fn gpu_crescale_npt_o6_matches_cpu_virial_and_trajectory() {
    let Some(acc) = try_accelerator() else {
        return;
    };
    let provider = Arc::new(GpuForceProvider::new(acc).with_strict_mode(true));
    let mut cpu_sys = build_water_box(UnitCell::ortho(21.0, 21.0, 21.0));
    let mut gpu_sys = cpu_sys.clone();
    let provider_trait: Arc<dyn ForceProvider> = Arc::clone(&provider) as Arc<dyn ForceProvider>;
    gpu_sys.set_force_provider(provider_trait);

    let pressure = units::from(1.0, "bar").unwrap();
    let mut cpu_baro = CRescaleBarostat::semi_isotropic(1.0, pressure, 300.0, 500.0)
        .with_seed(42)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    let mut gpu_baro = CRescaleBarostat::semi_isotropic(1.0, pressure, 300.0, 500.0)
        .with_seed(42)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);

    let before_calls = provider.stats().virial_calls();
    cpu_baro.try_setup(&mut cpu_sys).expect("cpu baro setup");
    gpu_baro.try_setup(&mut gpu_sys).expect("gpu baro setup");
    for _ in 0..6 {
        cpu_baro.try_integrate(&mut cpu_sys).expect("cpu npt step");
        gpu_baro.try_integrate(&mut gpu_sys).expect("gpu npt step");
    }

    assert_eq!(
        provider.stats().virial_calls() - before_calls,
        6,
        "every C-rescale NPT step must use single-pass GPU force+virial"
    );
    let mut max_pos_diff = 0.0_f64;
    for (a, b) in cpu_sys.particles().position.iter().zip(gpu_sys.particles().position.iter()) {
        for d in 0..3 {
            assert!(a[d].is_finite() && b[d].is_finite());
            max_pos_diff = max_pos_diff.max((a[d] - b[d]).abs());
        }
    }
    assert!(
        max_pos_diff < 1e-8,
        "O6 6-step constrained semi-isotropic C-rescale NPT pos diff = {max_pos_diff:.3e}"
    );
    for axis in 0..3 {
        let len_diff = (cpu_sys.cell.lengths()[axis] - gpu_sys.cell.lengths()[axis]).abs();
        assert!(len_diff < 1e-9, "O6 NPT cell axis {axis} diff = {len_diff:.3e}");
    }
}

#[test]
fn gpu_o7_deterministic_pme_byte_exact_npt_restart() {
    use gumol::sim::recovery::OrthorhombicPhaseSpace;

    let Some(acc_1) = try_accelerator() else {
        return;
    };
    assert!(acc_1.uses_gpu_pme_deterministic());
    let provider_1 = Arc::new(GpuForceProvider::new(acc_1).with_strict_mode(true));
    let provider_2 = Arc::new(
        GpuForceProvider::new(try_accelerator().expect("second det acc")).with_strict_mode(true),
    );

    let pressure = units::from(1.0, "bar").unwrap();

    // Uninterrupted 8-step GPU SPME constrained C-rescale NPT.
    let mut full_sys = build_water_box(UnitCell::ortho(21.0, 21.0, 21.0));
    full_sys.set_simulation_time_fs(Some(0.0));
    full_sys.set_force_provider(Arc::clone(&provider_1) as Arc<dyn ForceProvider>);
    let mut full_baro = CRescaleBarostat::semi_isotropic(1.0, pressure, 300.0, 500.0)
        .with_seed(99)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    full_baro.try_setup(&mut full_sys).expect("full setup");
    for step in 1..=8u64 {
        full_sys.step = step;
        full_sys.set_simulation_time_fs(Some(step as f64));
        full_baro.try_integrate(&mut full_sys).expect("full step");
    }

    // Split 4 + 4 steps with fresh GPU provider & restored C-rescale state (GPU PME STILL ENABLED!).
    let mut split_sys = build_water_box(UnitCell::ortho(21.0, 21.0, 21.0));
    split_sys.set_simulation_time_fs(Some(0.0));
    split_sys.set_force_provider(Arc::clone(&provider_1) as Arc<dyn ForceProvider>);
    let mut seg1 = CRescaleBarostat::semi_isotropic(1.0, pressure, 300.0, 500.0)
        .with_seed(99)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    seg1.try_setup(&mut split_sys).expect("seg1 setup");
    for step in 1..=4u64 {
        split_sys.step = step;
        split_sys.set_simulation_time_fs(Some(step as f64));
        seg1.try_integrate(&mut split_sys).expect("seg1 step");
    }
    let input_sha = "a".repeat(64);
    let bundle_sha = "b".repeat(64);
    let phase =
        OrthorhombicPhaseSpace::capture(&split_sys, &input_sha, &bundle_sha).expect("capture");
    let state = seg1.capture_state(&split_sys, &input_sha, &bundle_sha).expect("capture baro");

    let mut resumed = build_water_box(UnitCell::ortho(21.0, 21.0, 21.0));
    resumed.set_force_provider(Arc::clone(&provider_2) as Arc<dyn ForceProvider>);
    phase.restore(&mut resumed, &input_sha, &bundle_sha).expect("restore");
    let mut seg2 = CRescaleBarostat::semi_isotropic(1.0, pressure, 300.0, 500.0)
        .with_seed(0)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    seg2.restore_state(&state, &resumed, &input_sha, &bundle_sha)
        .expect("restore baro");
    for step in 5..=8u64 {
        resumed.step = step;
        resumed.set_simulation_time_fs(Some(step as f64));
        seg2.try_integrate(&mut resumed).expect("seg2 step");
    }

    assert!(provider_2.stats().pme_calls() >= 4, "resumed segment must run GPU PME");
    for axis in 0..3 {
        assert_eq!(
            full_sys.cell.lengths()[axis].to_bits(),
            resumed.cell.lengths()[axis].to_bits(),
            "O7 GPU PME NPT restart cell bit mismatch axis {axis}"
        );
    }
    for (i, (a, b)) in full_sys
        .particles()
        .position
        .iter()
        .zip(resumed.particles().position.iter())
        .enumerate()
    {
        for d in 0..3 {
            assert_eq!(
                a[d].to_bits(),
                b[d].to_bits(),
                "O7 GPU PME NPT restart position bit mismatch atom {i} axis {d}"
            );
        }
    }
}
