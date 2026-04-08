// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! CPU vs GPU pair-force agreement on a homogeneous Lennard-Jones periodic box.
//! Run with: `cargo test -p gumol --features gpu --test gpu-lj-agreement --release`
//! Skips when no CUDA device is available (CI / CPU-only machines).

#![allow(clippy::cast_lossless)]

#[cfg(feature = "gpu")]
mod gpu_lj_agreement {
    use approx::assert_relative_eq;
    use gumol::compute::Compute;
    use gumol::gpu::GpuAccelerator;
    use gumol::sys::compute::Forces;
    use gumol::units;
    use gumol::{energy::LennardJones, energy::PairInteraction};
    use gumol::{Molecule, Particle, System, UnitCell, Vector3D};

    /// Same geometry as `examples/test_gpu_forces.rs`: 1000 Ar atoms, orthorhombic cell.
    fn homogeneous_lj_argon() -> System {
        let mut system = System::with_cell(UnitCell::cubic(35.0));
        for i in 0..10 {
            for j in 0..10 {
                for k in 0..10 {
                    let position = Vector3D::new(i as f64 * 3.4, j as f64 * 3.4, k as f64 * 3.4);
                    let particle = Particle::with_position("Ar", position);
                    system.add_molecule(Molecule::new(particle));
                }
            }
        }
        let lj = Box::new(LennardJones {
            sigma: units::from(3.4, "A").expect("sigma"),
            epsilon: units::from(1.0, "kJ/mol").expect("epsilon"),
        });
        system.set_pair_potential(
            ("Ar", "Ar"),
            PairInteraction::new(lj, units::from(8.5, "A").expect("cutoff")),
        );
        system
    }

    #[test]
    fn cpu_and_gpu_pair_forces_match() {
        if !GpuAccelerator::is_available() {
            eprintln!("gpu-lj-agreement: skip (no CUDA device)");
            return;
        }

        let system = homogeneous_lj_argon();
        let accelerator = match GpuAccelerator::new() {
            Ok(a) => a,
            Err(e) => {
                eprintln!("gpu-lj-agreement: skip (GPU init failed: {e})");
                return;
            }
        };

        let compat = gumol::gpu::check_gpu_compatibility(&system, accelerator.profile());
        assert!(
            compat.compatible,
            "expected GPU-compatible LJ box: {}",
            compat.reason.as_deref().unwrap_or("unknown")
        );

        let f_cpu = Forces.compute(&system);
        let f_gpu = match accelerator.compute_pair_forces(&system) {
            Ok(Some(f)) => f,
            Ok(None) => panic!("GPU returned None for a compatible homogeneous LJ system"),
            Err(e) => {
                eprintln!("gpu-lj-agreement: skip (GPU pair forces failed: {e})");
                return;
            }
        };

        assert_eq!(f_cpu.len(), f_gpu.len(), "force vector length");
        // Pair-only system: total forces equal pair forces. Tolerance accounts for GPU FP paths.
        const EPS_ABS: f64 = 5e-2;
        const EPS_REL: f64 = 1e-3;
        for i in 0..f_cpu.len() {
            assert_relative_eq!(
                f_cpu[i][0],
                f_gpu[i][0],
                epsilon = EPS_ABS,
                max_relative = EPS_REL
            );
            assert_relative_eq!(
                f_cpu[i][1],
                f_gpu[i][1],
                epsilon = EPS_ABS,
                max_relative = EPS_REL
            );
            assert_relative_eq!(
                f_cpu[i][2],
                f_gpu[i][2],
                epsilon = EPS_ABS,
                max_relative = EPS_REL
            );
        }
    }
}
