//! Convergence tests complement fixed reference energies (NIST fixtures).
use gumol::input::Input;
use gumol::sim::md::{Integrator, VelocityVerlet};

#[test]
fn flexible_water_energy_error_converges_with_timestep() {
    let path =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/md-water/nve-ewald.toml");
    let initial = Input::new(path).unwrap().read().unwrap().system;
    let e0 = initial.total_energy();
    let scale = initial.kinetic_energy();
    let mut errors = Vec::new();
    for dt in [0.1, 0.05, 0.025] {
        let mut system = initial.clone();
        let mut integrator = VelocityVerlet::new(dt);
        integrator.setup(&mut system);
        let mut max_error = 0.0_f64;
        // The same physical interval at each dt; measure the entire trajectory.
        for _ in 0..(10.0 / dt) as usize {
            system.step += 1;
            integrator.integrate(&mut system);
            let error = (system.total_energy() - e0).abs() / scale;
            assert!(error.is_finite());
            max_error = max_error.max(error);
        }
        errors.push(max_error);
    }
    eprintln!("water max energy error / initial KE at dt=0.1/0.05/0.025 fs: {errors:?}");
    // Second-order Verlet should reduce the envelope ~4x per halving.
    assert!(errors[1] < 0.4 * errors[0], "{errors:?}");
    assert!(errors[2] < 0.4 * errors[1], "{errors:?}");
    assert!(errors[2] < 1e-3, "{errors:?}");
}

#[cfg(feature = "pme")]
mod electrostatics {
    use gumol::{
        Ewald, GlobalPotential, Molecule, Particle, Pme, SharedEwald, SharedPme, System, UnitCell,
        Vector3D,
    };

    fn system() -> System {
        let mut s = System::with_cell(UnitCell::triclinic(23.4, 24.2, 25.1, 80.0, 95.0, 75.0));
        for (i, r) in [
            [2.1, 3.2, 4.7],
            [5.8, 8.1, 10.4],
            [7.3, 3.2, 12.9],
            [4.2, 6.7, 13.8],
        ]
        .iter()
        .enumerate()
        {
            let mut p = Particle::with_position("ion", Vector3D::from(*r));
            p.charge = if i % 2 == 0 { 1.0 } else { -1.0 };
            s.add_molecule(Molecule::new(p));
        }
        s
    }

    #[test]
    fn mesh_refinement_converges_to_ewald_forces() {
        let s = system();
        let reference = SharedEwald::new(Ewald::new(9.0, 18, None));
        let mut exact = vec![Vector3D::zero(); s.size()];
        reference.forces(&s, &mut exact);
        let mut errors = Vec::new();
        for spacing in [2.0, 1.0, 0.5] {
            let pme = SharedPme::new(Pme::new(9.0, spacing, 4, None));
            let mut forces = vec![Vector3D::zero(); s.size()];
            pme.forces(&s, &mut forces);
            let error = forces.iter().zip(&exact).map(|(a, b)| (a - b).norm2()).sum::<f64>()
                / exact.iter().map(|f| f.norm2()).sum::<f64>();
            errors.push(error.sqrt());
        }
        assert!(errors[1] < errors[0] && errors[2] < errors[1], "{errors:?}");
        assert!(errors[2] < 1e-3, "{errors:?}");
    }

    #[test]
    fn pme_force_and_virial_are_energy_derivatives() {
        let s = system();
        let pme = SharedPme::new(Pme::new(9.0, 0.5, 6, None));
        let mut forces = vec![Vector3D::zero(); s.size()];
        pme.forces(&s, &mut forces);
        let h = 1e-5;
        for atom in 0..s.size() {
            for axis in 0..3 {
                let mut plus = s.clone();
                let mut minus = s.clone();
                plus.particles_mut().position[atom][axis] += h;
                minus.particles_mut().position[atom][axis] -= h;
                let derivative = -(pme.energy(&plus) - pme.energy(&minus)) / (2.0 * h);
                assert!((derivative - forces[atom][axis]).abs() < 1e-7);
            }
        }
        let virial = pme.atomic_virial(&s);
        for row in 0..3 {
            for col in 0..3 {
                let mut plus = s.clone();
                let mut minus = s.clone();
                let mut strain = gumol::Matrix3::zero();
                strain[row][col] = h;
                let expand = gumol::Matrix3::one() + strain;
                let contract = gumol::Matrix3::one() - strain;
                plus.cell = s.cell.scale(expand);
                minus.cell = s.cell.scale(contract);
                for r in plus.particles_mut().position {
                    *r = expand * *r;
                }
                for r in minus.particles_mut().position {
                    *r = contract * *r;
                }
                let derivative = -(pme.energy(&plus) - pme.energy(&minus)) / (2.0 * h);
                assert!(
                    (derivative - virial[row][col]).abs() < 1e-6,
                    "virial[{row}][{col}]: {derivative} vs {}",
                    virial[row][col]
                );
            }
        }
    }
}
