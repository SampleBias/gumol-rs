// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Automated thermodynamic ensemble & zero-panic hardening validation suite (O7):
//! - NVE symplectic energy conservation (Lennard-Jones fluid)
//! - NVT CSVR temperature control & directional equipartition
//! - NPT constrained C-rescale (isotropic & semi-isotropic) stability, constraint
//!   preservation, and exact phase-space + barostat-state restart
//! - Fallible SteepestDescent minimization line-search / NaN hardening

use gumol_core::energy::{Harmonic, LennardJones, PairInteraction, PairRestriction};
use gumol_core::{units, Molecule, Particle, System, UnitCell, Vector3D};
use gumol_sim::md::{
    CRescaleBarostat, CSVRThermostat, ConstraintMonitor, ConstraintPolicy, Integrator,
    MolecularDynamics, VelocityVerlet,
};
use gumol_sim::min::{Minimization, SteepestDescent, Tolerance};
use gumol_sim::recovery::OrthorhombicPhaseSpace;
use gumol_sim::{Propagator, Simulation};

fn argon_fluid(n_side: usize, box_len: f64, temp_k: f64) -> System {
    let mut system = System::with_cell(UnitCell::cubic(box_len));
    let spacing = box_len / n_side as f64;
    let mut seed: u64 = 0x07_1234_5678_9abc;
    let mut next_signed = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed as f64 / u64::MAX as f64) * 2.0 - 1.0
    };
    let v_scale = (gumol_core::consts::K_BOLTZMANN * temp_k / 39.948).sqrt();
    let mut sum_v = Vector3D::zero();
    for ix in 0..n_side {
        for iy in 0..n_side {
            for iz in 0..n_side {
                let pos = Vector3D::new(
                    (ix as f64 + 0.5) * spacing,
                    (iy as f64 + 0.5) * spacing,
                    (iz as f64 + 0.5) * spacing,
                );
                let mut p = Particle::with_position("Ar", pos);
                p.mass = 39.948;
                p.velocity = Vector3D::new(
                    v_scale * next_signed(),
                    v_scale * next_signed(),
                    v_scale * next_signed(),
                );
                sum_v += p.velocity;
                system.add_molecule(Molecule::new(p));
            }
        }
    }
    let n = system.size() as f64;
    let mean_v = sum_v / n;
    for v in system.velocities_mut() {
        *v -= mean_v;
    }
    let current_t = system.temperature();
    if current_t > 0.0 {
        let rescale = (temp_k / current_t).sqrt();
        for v in system.velocities_mut() {
            *v *= rescale;
        }
    }
    let mut pair = PairInteraction::shifted(
        Box::new(LennardJones {
            sigma: 3.405,
            epsilon: units::from(0.996, "kJ/mol").unwrap(),
        }),
        8.5,
    );
    pair.set_restriction(PairRestriction::None);
    system.set_pair_potential(("Ar", "Ar"), pair);
    system.enable_neighbor_list();
    system
}

fn water_box(n_side: usize, box_len: f64) -> System {
    let mut system = System::with_cell(UnitCell::cubic(box_len));
    let spacing = box_len / n_side as f64;
    let oh = 0.9572;
    let half_angle = (104.52_f64.to_radians()) * 0.5;
    let mut idx = 0usize;
    for ix in 0..n_side {
        for iy in 0..n_side {
            for iz in 0..n_side {
                let ox = Vector3D::new(
                    (ix as f64 + 0.5) * spacing,
                    (iy as f64 + 0.5) * spacing,
                    (iz as f64 + 0.5) * spacing,
                );
                let mut o = Particle::with_position("O", ox);
                o.mass = 15.9994;
                let mut h1 = Particle::with_position(
                    "H",
                    ox + Vector3D::new(oh * half_angle.sin(), oh * half_angle.cos(), 0.0),
                );
                h1.mass = 1.008;
                let mut h2 = Particle::with_position(
                    "H",
                    ox + Vector3D::new(-oh * half_angle.sin(), oh * half_angle.cos(), 0.0),
                );
                h2.mass = 1.008;
                let sign = if idx % 2 == 0 { 1.0 } else { -1.0 };
                let vel = Vector3D::new(0.0022 * sign, -0.0018 * sign, 0.0015 * sign);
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
    let mut pair = PairInteraction::new(
        Box::new(LennardJones {
            sigma: 3.15061,
            epsilon: units::from(0.6364, "kJ/mol").unwrap(),
        }),
        7.5,
    );
    pair.set_restriction(PairRestriction::Exclude12);
    pair.enable_tail_corrections();
    system.set_pair_potential(("O", "O"), pair);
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
    system.enable_neighbor_list();
    system
}

#[test]
fn nve_symplectic_energy_conservation_argon() {
    let mut system = argon_fluid(4, 20.0, 120.0);
    let mut md = MolecularDynamics::from_integrator(Box::new(VelocityVerlet::new(1.0)));
    md.try_setup(&mut system).expect("nve setup");

    // Let lattice melt briefly before sampling energy conservation.
    for _ in 0..50 {
        md.try_propagate(&mut system).expect("nve warmup");
    }

    let e0 = system.total_energy();
    assert!(e0.is_finite());
    let mut max_rel_drift = 0.0_f64;
    let mut energies = Vec::with_capacity(200);
    for _ in 0..200 {
        md.try_propagate(&mut system).expect("nve step");
        let e = system.total_energy();
        assert!(e.is_finite());
        energies.push(e);
        let rel = (e - e0).abs() / e0.abs().max(1.0);
        max_rel_drift = max_rel_drift.max(rel);
    }
    assert!(
        max_rel_drift < 5e-3,
        "NVE relative total-energy drift exceeded 5e-3: {max_rel_drift:.3e}"
    );
    let mean_e = energies.iter().sum::<f64>() / energies.len() as f64;
    let rms_e =
        (energies.iter().map(|e| (e - mean_e).powi(2)).sum::<f64>() / energies.len() as f64).sqrt();
    assert!(
        rms_e / e0.abs().max(1.0) < 2e-3,
        "NVE relative RMS energy fluctuation too large: {:.3e}",
        rms_e / e0.abs().max(1.0)
    );
}

#[test]
fn nvt_csvr_temperature_control_and_directional_equipartition() {
    let target_t = 120.0;
    let mut system = argon_fluid(4, 20.0, 80.0);
    let mut md = MolecularDynamics::from_integrator(Box::new(VelocityVerlet::new(2.0)));
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(target_t, 50.0, 0x07_cafe_42)));
    let mut sim = Simulation::new(Box::new(md));
    sim.try_run(&mut system, 150).expect("nvt equilibration");

    let mut t_sum = 0.0_f64;
    let mut ke_axes = [0.0_f64; 3];
    let n_samples = 250_usize;
    for _ in 0..n_samples {
        sim.try_run(&mut system, 1).expect("nvt production step");
        let t = system.temperature();
        assert!(t.is_finite() && t > 0.0);
        t_sum += t;
        let particles = system.particles();
        for (&m, v) in particles.mass.iter().zip(particles.velocity.iter()) {
            for axis in 0..3 {
                ke_axes[axis] += 0.5 * m * v[axis] * v[axis];
            }
        }
    }
    let mean_t = t_sum / n_samples as f64;
    assert!(
        (mean_t - target_t).abs() / target_t < 0.15,
        "NVT mean temperature {mean_t:.2} K drifted from target {target_t:.2} K"
    );
    let total_ke = ke_axes[0] + ke_axes[1] + ke_axes[2];
    for (axis, &ke_a) in ke_axes.iter().enumerate() {
        let frac = ke_a / total_ke;
        assert!(
            (frac - 1.0 / 3.0).abs() < 0.12,
            "NVT equipartition violated on axis {axis}: fraction={frac:.3}"
        );
    }
}

#[test]
fn npt_crescale_constrained_water_stability_and_exact_restart() {
    let mut sys = water_box(3, 18.0);
    let pressure = units::from(1.0, "bar").unwrap();
    let monitor = ConstraintMonitor::hydrogen_bonds(&sys).expect("water constraint monitor");

    let mut baro = CRescaleBarostat::semi_isotropic(1.0, pressure, 300.0, 200.0)
        .with_seed(777)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    baro.try_setup(&mut sys).expect("crescale setup");

    // Run 30 steps uninterrupted, checking constraint integrity & cell positivity at each step.
    let mut split_sys = sys.clone();
    sys.set_simulation_time_fs(Some(0.0));
    split_sys.set_simulation_time_fs(Some(0.0));
    let mut seg1 = CRescaleBarostat::semi_isotropic(1.0, pressure, 300.0, 200.0)
        .with_seed(777)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    seg1.try_setup(&mut split_sys).expect("seg1 setup");

    for step in 1..=30u64 {
        sys.step = step;
        sys.set_simulation_time_fs(Some(step as f64));
        baro.try_integrate(&mut sys).expect("uninterrupted npt step");
        let geom = monitor.inspect(&sys).expect("constraint monitor");
        assert!(
            geom.maximum_relative_error < 1e-9,
            "step {step} constraint violation {:.3e}",
            geom.maximum_relative_error
        );
        for axis in 0..3 {
            let l = sys.cell.lengths()[axis];
            assert!(l.is_finite() && l > 10.0 && l < 40.0, "step {step} cell length {l}");
        }
    }

    for step in 1..=15u64 {
        split_sys.step = step;
        split_sys.set_simulation_time_fs(Some(step as f64));
        seg1.try_integrate(&mut split_sys).expect("seg1 step");
    }
    let input_sha = "a".repeat(64);
    let bundle_sha = "b".repeat(64);
    let phase = OrthorhombicPhaseSpace::capture(&split_sys, &input_sha, &bundle_sha)
        .expect("capture phase");
    let state = seg1.capture_state(&split_sys, &input_sha, &bundle_sha).expect("capture state");

    let mut resumed_sys = water_box(3, 18.0);
    phase.restore(&mut resumed_sys, &input_sha, &bundle_sha).expect("restore phase");
    let mut seg2 = CRescaleBarostat::semi_isotropic(1.0, pressure, 300.0, 200.0)
        .with_seed(0)
        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    seg2.restore_state(&state, &resumed_sys, &input_sha, &bundle_sha)
        .expect("restore state");
    for step in 16..=30u64 {
        resumed_sys.step = step;
        resumed_sys.set_simulation_time_fs(Some(step as f64));
        seg2.try_integrate(&mut resumed_sys).expect("seg2 step");
    }

    for axis in 0..3 {
        assert_eq!(
            sys.cell.lengths()[axis].to_bits(),
            resumed_sys.cell.lengths()[axis].to_bits(),
            "NPT restart cell bit mismatch axis {axis}"
        );
    }
    for (i, (a, b)) in sys
        .particles()
        .position
        .iter()
        .zip(resumed_sys.particles().position.iter())
        .enumerate()
    {
        for d in 0..3 {
            assert_eq!(
                a[d].to_bits(),
                b[d].to_bits(),
                "NPT restart position bit mismatch atom {i} axis {d}"
            );
        }
    }
}

#[test]
fn steepest_descent_try_propagate_rejects_nan_without_hanging() {
    let mut system = System::with_cell(UnitCell::cubic(20.0));
    system.add_molecule(Molecule::new(Particle::with_position("Cl", [0.0, 0.0, 0.0].into())));
    system.add_molecule(Molecule::new(Particle::with_position("Cl", [f64::NAN, 0.0, 2.0].into())));
    let pair = PairInteraction::new(Box::new(Harmonic { x0: 2.3, k: 0.1 }), 10.0);
    system.set_pair_potential(("Cl", "Cl"), pair);

    let mut min = Minimization::new(
        Box::new(SteepestDescent::new()),
        Tolerance {
            energy: 1e-10,
            force2: 1e-10,
        },
    );
    let err = min
        .try_propagate(&mut system)
        .expect_err("NaN coordinates must fail cleanly instead of looping forever");
    assert!(
        err.to_string().contains("non-finite"),
        "expected non-finite minimization error, got: {err}"
    );
}
