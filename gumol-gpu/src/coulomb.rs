// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Real-space Coulomb on the device.
//!
//! Wolf and the Ewald/PME erfc sum use all pairs or a cutoff-covering neighbor list. Reciprocal
//! Ewald and the PME mesh stay on the CPU solvers. Exclusions and 1–4 scales
//! are applied on the host from the CPU pair formula, so the device sums every
//! pair at scale 1. Triclinic cells and unknown solvers return [`None`].

use cudarc::driver::CudaSlice;
use gumol_core::consts::FOUR_PI_EPSILON_0;
use gumol_core::{CellShape, Matrix3, RealSpaceKernel, System, Vector3D};

use crate::kernels;
use crate::{GpuAccelerator, GpuError};

/// Forces, energy, and atomic virial of one Coulomb evaluation.
///
/// The values include the host exclusion correction and, for Ewald and PME,
/// the CPU reciprocal contribution. They are comparable to the CPU solver.
#[derive(Clone, Debug)]
pub struct CoulombDeviceOutput {
    /// Coulomb force on each atom.
    pub forces: Vec<Vector3D>,
    /// Coulomb energy, including self energy and reciprocal space.
    pub energy: f64,
    /// Atomic virial of the same contribution.
    pub virial: Matrix3,
}

pub(crate) struct CoulombBuffers {
    n: usize,
    positions: CudaSlice<f64>,
    charges: CudaSlice<f64>,
    forces: CudaSlice<f64>,
    energy: CudaSlice<f64>,
    virial: CudaSlice<f64>,
}

/// `None` means this configuration stays on the CPU solver.
pub(crate) fn evaluate(
    accelerator: &GpuAccelerator,
    buffers: &mut Option<CoulombBuffers>,
    system: &System,
) -> Result<Option<CoulombDeviceOutput>, GpuError> {
    let device = &accelerator.device;
    if system.cell.shape() == CellShape::Triclinic {
        return Ok(None);
    }
    let Some(coulomb) = system.coulomb_potential() else {
        return Ok(None);
    };
    let Some(kernel) = coulomb.real_space_kernel() else {
        return Ok(None);
    };

    let n = system.size();
    if n == 0 {
        return Ok(Some(CoulombDeviceOutput {
            forces: Vec::new(),
            energy: 0.0,
            virial: Matrix3::zero(),
        }));
    }

    let device_timer = gumol_core::profiling::span("gpu_real_space_coulomb_path");
    let (alpha, cutoff, energy_shift, force_shift, mode) = match kernel {
        RealSpaceKernel::Wolf {
            alpha,
            cutoff,
            energy_shift,
            force_shift,
        } => (alpha, cutoff, energy_shift, force_shift, 0),
        RealSpaceKernel::Ewald { alpha, cutoff } => (alpha, cutoff, 0.0, 0.0, 1),
    };
    let lengths = system.cell.lengths();
    let params = [
        alpha,
        cutoff,
        energy_shift,
        force_shift,
        1.0 / FOUR_PI_EPSILON_0,
        std::f64::consts::FRAC_2_SQRT_PI,
        lengths[0],
        lengths[1],
        lengths[2],
    ];

    let positions: Vec<f64> = system
        .particles()
        .position
        .iter()
        .flat_map(|position| [position[0], position[1], position[2]])
        .collect();
    let charges: Vec<f64> = system.particles().charge.to_vec();

    let cached = match buffers {
        Some(cached) if cached.n == n => cached,
        _ => {
            *buffers = Some(CoulombBuffers {
                n,
                positions: device
                    .alloc_zeros::<f64>(3 * n)
                    .map_err(|error| GpuError::Driver(error.to_string()))?,
                charges: device
                    .alloc_zeros::<f64>(n)
                    .map_err(|error| GpuError::Driver(error.to_string()))?,
                forces: device
                    .alloc_zeros::<f64>(3 * n)
                    .map_err(|error| GpuError::Driver(error.to_string()))?,
                energy: device
                    .alloc_zeros::<f64>(n)
                    .map_err(|error| GpuError::Driver(error.to_string()))?,
                virial: device
                    .alloc_zeros::<f64>(9 * n)
                    .map_err(|error| GpuError::Driver(error.to_string()))?,
            });
            buffers.as_mut().expect("buffer just inserted")
        }
    };

    device
        .htod_sync_copy_into(&positions, &mut cached.positions)
        .map_err(|error| GpuError::Driver(error.to_string()))?;
    device
        .htod_sync_copy_into(&charges, &mut cached.charges)
        .map_err(|error| GpuError::Driver(error.to_string()))?;
    let params_dev = device
        .htod_sync_copy(&params)
        .map_err(|error| GpuError::Driver(error.to_string()))?;

    let force_flat = {
        let list = system
            .neighbor_list()
            .filter(|list| accelerator.coulomb_neighbors && list.covers(system, cutoff));
        let mut adjacency;
        let neighbors = if let Some(list) = list {
            adjacency = accelerator.neighbors.lock().expect("GPU neighbor mutex poisoned");
            Some(adjacency.for_list(device, list)?)
        } else {
            None
        };
        kernels::launch_coulomb(
            device,
            &accelerator.profile,
            &cached.positions,
            &cached.charges,
            &mut cached.forces,
            &mut cached.energy,
            &mut cached.virial,
            &params_dev,
            n,
            mode,
            neighbors,
        )?;

        device
            .dtoh_sync_copy(&cached.forces)
            .map_err(|error| GpuError::Driver(error.to_string()))?
    };
    let energy_flat = device
        .dtoh_sync_copy(&cached.energy)
        .map_err(|error| GpuError::Driver(error.to_string()))?;
    let virial_flat = device
        .dtoh_sync_copy(&cached.virial)
        .map_err(|error| GpuError::Driver(error.to_string()))?;

    drop(device_timer);
    let mut forces: Vec<Vector3D> = force_flat
        .chunks_exact(3)
        .map(|chunk| Vector3D::new(chunk[0], chunk[1], chunk[2]))
        .collect();
    let mut energy: f64 = energy_flat.iter().sum();
    let mut virial = Matrix3::zero();
    for atom in virial_flat.chunks_exact(9) {
        virial += Matrix3::new([
            [atom[0], atom[1], atom[2]],
            [atom[3], atom[4], atom[5]],
            [atom[6], atom[7], atom[8]],
        ]);
    }

    {
        let _timer = gumol_core::profiling::span("cpu_gpu_coulomb_scales");
        correct_scales(system, cutoff, mode == 1, &mut forces, &mut energy, &mut virial);
    }
    let mut reciprocal = vec![Vector3D::zero(); n];
    coulomb.add_reciprocal_forces(system, &mut reciprocal);
    for (force, extra) in forces.iter_mut().zip(reciprocal) {
        *force += extra;
    }
    energy += coulomb.reciprocal_energy(system);
    virial += coulomb.reciprocal_atomic_virial(system);

    Ok(Some(CoulombDeviceOutput {
        forces,
        energy,
        virial,
    }))
}

/// Replace scale-1 device pairs with the CPU solver's scale.
#[allow(clippy::float_cmp)]
fn correct_scales(
    system: &System,
    cutoff: f64,
    ewald_exceptions: bool,
    forces: &mut [Vector3D],
    energy: &mut f64,
    virial: &mut Matrix3,
) {
    let Some(coulomb) = system.coulomb_potential() else {
        return;
    };
    let charges = &system.particles().charge;
    let mut correct_pair = |i: usize, j: usize| {
        let qi = charges[i];
        let qj = charges[j];
        if qi == 0.0 || qj == 0.0 {
            return;
        }
        let scale = coulomb.coulomb_scale(system, i, j);
        if scale == 1.0 {
            return;
        }
        let rij = system.nearest_image(i, j);
        let distance = rij.norm();
        if (!ewald_exceptions && distance > cutoff) || distance < 1e-12 {
            return;
        }
        let (energy_delta, force_scalar) = coulomb.real_space_scale_delta(qi * qj, distance, scale);
        *energy += energy_delta;
        let force = force_scalar * rij;
        forces[i] += force;
        forces[j] -= force;
        *virial += force.tensorial(&rij);
    };
    if let Some(pairs) = coulomb.real_space_exception_pairs(system) {
        for (i, j) in pairs {
            correct_pair(i, j);
        }
    } else {
        for i in 0..system.size() {
            for j in (i + 1)..system.size() {
                correct_pair(i, j);
            }
        }
    }
}

/// Whether a real-space Coulomb kernel can run for this system.
pub fn coulomb_gpu_compatible(system: &System) -> bool {
    if system.cell.shape() == CellShape::Triclinic {
        return false;
    }
    system
        .coulomb_potential()
        .and_then(|coulomb| coulomb.real_space_kernel())
        .is_some()
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use super::*;
    use gumol_core::{Ewald, Molecule, Particle, SharedEwald, UnitCell};

    #[test]
    fn device_neighbors_follow_periodic_motion_and_rebuilds() {
        let mut gpu = match GpuAccelerator::new() {
            Ok(gpu) => gpu,
            Err(error) => {
                assert_ne!(
                    std::env::var("GUMOL_REQUIRE_GPU").as_deref(),
                    Ok("1"),
                    "CUDA required: {error}"
                );
                eprintln!("SKIPPED CUDA execution: {error}");
                return;
            }
        };
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        for (x, charge) in [(0.0, 1.0), (20.0, -1.0)] {
            let mut ion = Particle::new("ion");
            ion.position[0] = x;
            ion.charge = charge;
            system.add_molecule(Molecule::new(ion));
        }
        system.set_coulomb_potential(Box::new(gumol_core::Wolf::new(8.0)));
        system.enable_neighbor_list();
        let mut compare = |s: &System, expected_generation| {
            gpu.set_coulomb_neighbor_list(false);
            let dense = gpu.evaluate_coulomb(s).unwrap().unwrap();
            gpu.set_coulomb_neighbor_list(true);
            let sparse = gpu.evaluate_coulomb(s).unwrap().unwrap();
            assert_eq!(gpu.neighbors.lock().unwrap().generation, expected_generation);
            assert_eq!(sparse.forces, dense.forces);
            assert_eq!(sparse.energy, dense.energy);
            assert_eq!(sparse.virial, dense.virial);
            sparse.forces[0][0]
        };
        let generation = system.neighbor_list().unwrap().generation();
        assert_eq!(system.neighbor_list().unwrap().npairs(), 0);
        assert_eq!(compare(&system, generation), 0.0);
        // Move into range across the periodic face without first updating the list.
        system.particles_mut().position[1][0] = 37.0;
        assert_ne!(compare(&system, generation), 0.0);
        system.update_neighbor_list();
        let rebuilt = system.neighbor_list().unwrap().generation();
        assert_ne!(rebuilt, generation);
        assert_ne!(compare(&system, rebuilt), 0.0);
        system.particles_mut().position[1][0] = 37.5;
        assert_ne!(compare(&system, rebuilt), 0.0);
        // A different system with the same size must replace the cached adjacency.
        let mut other = system.clone();
        other.particles_mut().position[1][0] = 16.0;
        other.update_neighbor_list();
        assert_eq!(compare(&other, other.neighbor_list().unwrap().generation()), 0.0);
        assert_ne!(compare(&system, rebuilt), 0.0);
    }

    #[test]
    fn host_sparse_corrections_match_dense_energy_forces_and_virial() {
        use gumol_core::PairRestriction;
        let mut system = System::with_cell(UnitCell::cubic(50.0));
        for group in 0..2 {
            let mut molecule = Molecule::new(Particle::new("C"));
            for i in 0..4 {
                molecule.add_particle_bonded_to(i, Particle::new("C"));
            }
            system.add_molecule(molecule);
            for i in 0..5 {
                let atom = group * 5 + i;
                system.particles_mut().position[atom] =
                    Vector3D::new(2.0 * i as f64 + 16.0 * group as f64, i as f64 * 0.2, 1.0);
                system.particles_mut().charge[atom] = if atom == 9 {
                    0.0
                } else if atom % 2 == 0 {
                    0.6
                } else {
                    -0.4
                };
            }
        }
        let _ = system.add_bond(0, 4);
        for restriction in [
            PairRestriction::None,
            PairRestriction::InterMolecular,
            PairRestriction::IntraMolecular,
            PairRestriction::Exclude12,
            PairRestriction::Exclude13,
            PairRestriction::Exclude14,
            PairRestriction::Scale14(0.5),
        ] {
            let mut ewald = Ewald::new(10.0, 12, 0.3);
            ewald.set_restriction(restriction);
            ewald.set_coulomb_pair_scales(HashMap::from([
                ((0, 1), 0.9),
                ((8, 0), 0.4),
                ((5, 8), 0.7),
                ((5, 9), 0.2),
                ((1, 7), 1.0),
            ]));
            system.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));
            for outside in [false, true] {
                let (mut force, mut energy, mut virial) =
                    (vec![Vector3D::zero(); 10], 0.0, Matrix3::zero());
                correct_scales(&system, 10.0, outside, &mut force, &mut energy, &mut virial);
                let (mut expected_force, mut expected_energy, mut expected_virial) =
                    (vec![Vector3D::zero(); 10], 0.0, Matrix3::zero());
                let solver = system.coulomb_potential().unwrap();
                for i in 0..10 {
                    for j in (i + 1)..10 {
                        let qi = system.particles().charge[i];
                        let qj = system.particles().charge[j];
                        let scale = solver.coulomb_scale(&system, i, j);
                        if qi == 0.0 || qj == 0.0 || scale == 1.0 {
                            continue;
                        }
                        let rij = system.nearest_image(i, j);
                        let distance = rij.norm();
                        if (!outside && distance > 10.0) || distance < 1e-12 {
                            continue;
                        }
                        let (e, f) = solver.real_space_scale_delta(qi * qj, distance, scale);
                        expected_energy += e;
                        let f = f * rij;
                        expected_force[i] += f;
                        expected_force[j] -= f;
                        expected_virial += f.tensorial(&rij);
                    }
                }
                assert_eq!(force, expected_force, "{restriction:?}");
                assert_eq!(energy, expected_energy, "{restriction:?}");
                assert_eq!(virial, expected_virial, "{restriction:?}");
            }
        }
    }

    #[test]
    fn host_ewald_exception_is_corrected_beyond_device_cutoff() {
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        let mut a = Particle::new("A");
        a.position = Vector3D::new(15.0, 1.0, 1.0);
        a.charge = 0.6;
        let mut b = Particle::new("B");
        b.charge = -0.4;
        system.add_molecule(Molecule::new(a));
        system.add_molecule(Molecule::new(b));
        let mut ewald = Ewald::new(10.0, 12, 0.3);
        ewald.set_coulomb_pair_scales(HashMap::from([((0, 1), 0.4)]));
        system.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));
        let mut forces = vec![Vector3D::zero(); 2];
        let mut energy = 0.0;
        let mut virial = Matrix3::zero();
        correct_scales(&system, 10.0, true, &mut forces, &mut energy, &mut virial);
        assert!((energy - 0.0013278911286200602).abs() < 1e-12);
        let expected = [
            0.00008774610882064069,
            0.000005849740588042712,
            0.000005849740588042712,
        ];
        let vector = [15.0, 1.0, 1.0];
        for axis in 0..3 {
            assert!((forces[0][axis] - expected[axis]).abs() < 1e-12);
            assert!((forces[0][axis] + forces[1][axis]).abs() < 1e-12);
            for other in 0..3 {
                assert!((virial[axis][other] - expected[axis] * vector[other]).abs() < 1e-10);
            }
        }
        // The cutoff-limited mode must not apply an out-of-cutoff correction.
        let mut cutoff_forces = vec![Vector3D::zero(); 2];
        let mut cutoff_energy = 0.0;
        let mut cutoff_virial = Matrix3::zero();
        correct_scales(
            &system,
            10.0,
            false,
            &mut cutoff_forces,
            &mut cutoff_energy,
            &mut cutoff_virial,
        );
        assert_eq!(cutoff_energy, 0.0);
        assert_eq!(cutoff_forces, vec![Vector3D::zero(); 2]);
        assert_eq!(cutoff_virial, Matrix3::zero());
    }
}
