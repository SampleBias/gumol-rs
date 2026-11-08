// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Real-space Coulomb on the device.
//!
//! Wolf and the Ewald/PME erfc sum run as an all-pairs kernel. Reciprocal
//! Ewald and the PME mesh stay on the CPU solvers. Exclusions and 1–4 scales
//! are applied on the host from the CPU pair formula, so the device sums every
//! pair at scale 1. Triclinic cells and unknown solvers return [`None`].

use std::sync::Arc;

use cudarc::driver::CudaSlice;
use gumol_core::consts::FOUR_PI_EPSILON_0;
use gumol_core::{CellShape, Matrix3, RealSpaceKernel, System, Vector3D};

use crate::kernels;
use crate::profile::GpuProfile;
use crate::GpuError;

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
    device: &Arc<cudarc::driver::CudaDevice>,
    profile: &GpuProfile,
    buffers: &mut Option<CoulombBuffers>,
    system: &System,
) -> Result<Option<CoulombDeviceOutput>, GpuError> {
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
    let charges: Vec<f64> = system.particles().charge.iter().copied().collect();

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

    kernels::launch_coulomb_real_space(
        device,
        profile,
        &cached.positions,
        &cached.charges,
        &mut cached.forces,
        &mut cached.energy,
        &mut cached.virial,
        &params_dev,
        n,
        mode,
    )?;

    let force_flat = device
        .dtoh_sync_copy(&cached.forces)
        .map_err(|error| GpuError::Driver(error.to_string()))?;
    let energy_flat = device
        .dtoh_sync_copy(&cached.energy)
        .map_err(|error| GpuError::Driver(error.to_string()))?;
    let virial_flat = device
        .dtoh_sync_copy(&cached.virial)
        .map_err(|error| GpuError::Driver(error.to_string()))?;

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

    correct_scales(system, cutoff, mode == 1, &mut forces, &mut energy, &mut virial);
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
    let n = system.size();
    for i in 0..n {
        let qi = charges[i];
        if qi == 0.0 {
            continue;
        }
        for j in (i + 1)..n {
            let qj = charges[j];
            if qj == 0.0 {
                continue;
            }
            let scale = coulomb.coulomb_scale(system, i, j);
            if scale == 1.0 {
                continue;
            }
            let rij = system.nearest_image(i, j);
            let distance = rij.norm();
            if (!ewald_exceptions && distance > cutoff) || distance < 1e-12 {
                continue;
            }
            let (energy_delta, force_scalar) =
                coulomb.real_space_scale_delta(qi * qj, distance, scale);
            *energy += energy_delta;
            let force = force_scalar * rij;
            forces[i] += force;
            forces[j] -= force;
            *virial += force.tensorial(&rij);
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
