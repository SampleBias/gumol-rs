// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Global potential are potentials acting on the whole system at once
//!
//! They can be coulombic potentials, or external provided potential function
//! for example.
use crate::Configuration;
use crate::PairRestriction;
use crate::{Matrix3, Vector3D};

/// A potential acting on the whole [System][System] at once.
///
/// This kind of potential is passed all the data in a system and returns the
/// energy/forces/virial contribution for this potential. It has three main
/// usages:
///
/// - Potentials that does not fit the [pair/bond/angle/dihedral
///   framework][Potential] for potentials: the coulombic potential solver is
///   the more important example;
/// - External potentials like an external electric field or a hard wall;
/// - Potentials coming from external software: DFT computations, metadynamic
///   drivers, or other.
///
/// [System]: ../sys/struct.System.html
/// [Potential]: index.html#potentials
///
/// # Examples
///
/// ```
/// use gumol_core::energy::{GlobalPotential, GlobalCache};
/// use gumol_core::types::{Vector3D, Matrix3};
/// use gumol_core::sys::{System, Configuration, Particle, Molecule, UnitCell};
///
/// /// Shift the energy of all the particles by a given delta.
/// #[derive(Clone)]
/// struct ShiftAll {
///     delta: f64,
/// }
///
/// impl GlobalPotential for ShiftAll {
///     fn cutoff(&self) -> Option<f64> {
///         None
///     }
///
///     fn energy(&self, configuration: &Configuration) -> f64 {
///         // shift all particles by delta
///         self.delta * configuration.size() as f64
///     }
///
///     fn forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
///         // this potential does not changes the forces
///     }
///
///     fn atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
///         // the virial is null as all the forces are null
///         Matrix3::zero()
///     }
/// }
///
/// // Not implementing `GlobalCache` means that we will not be able to use
/// // `ShiftAll` in Monte Carlo simulations.
/// impl GlobalCache for ShiftAll {
///     fn move_molecule_cost(&self, _: &Configuration, _: usize, _: &[Vector3D]) -> f64 {
///         unimplemented!()
///     }
///
///     fn update(&self) {
///         unimplemented!()
///     }
/// }
///
/// // A simple test
/// let mut system = System::with_cell(UnitCell::cubic(10.0));
/// system.add_molecule(Molecule::new(Particle::new("Ar")));
/// system.add_molecule(Molecule::new(Particle::new("Ar")));
///
/// system.add_global_potential(Box::new(ShiftAll{delta: 1.0}));
///
/// assert_eq!(system.potential_energy(), 2.0);
/// assert_eq!(system.forces(), vec![Vector3D::zero(); 2]);
/// assert_eq!(system.virial(), Matrix3::zero());
/// ```
pub trait GlobalPotential: GlobalCache + BoxCloneGlobal + Send + Sync {
    /// Return the cut off radius.
    fn cutoff(&self) -> Option<f64>;

    /// Compute the energetic contribution of this potential
    fn energy(&self, configuration: &Configuration) -> f64;

    /// Compute the force contribution of this potential. This function should
    /// return a vector containing the force acting on each particle in the
    /// configuration.
    fn forces(&self, configuration: &Configuration, forces: &mut [Vector3D]);

    /// Compute the total virial contribution of this potential, using the
    /// atomic virial definition
    fn atomic_virial(&self, configuration: &Configuration) -> Matrix3;

    /// Compute the total virial contribution of this potential, using the
    /// molecular virial definition. This default to `atomic_virial`.
    fn molecular_virial(&self, configuration: &Configuration) -> Matrix3 {
        return self.atomic_virial(configuration);
    }
}

impl_box_clone!(GlobalPotential, BoxCloneGlobal, box_clone_gobal);

/// Energetic cache for global potentials.
///
/// This trait provide all the functions needed by [`EnergyCache`][EnergyCache]
/// to compute partial energy updates in Monte Carlo simulations. You can use
/// a `panic!`ing implementation for all methods if you never need to use a
/// given [`GlobalPotential`][GlobalPotential] in Monte Carlo simulations.
///
/// All methods take a non-mutable `&self` receiver, which means you may want
/// to wrap the implemntation in `RwLock` or `Mutex` to allow for inner
/// mutability while still implementing `Send + Sync`.
///
/// [EnergyCache]: ../sys/struct.EnergyCache.html
/// [GlobalPotential]: trait.GlobalPotential.html
///
/// # Examples
///
/// ```
/// use gumol_core::energy::{GlobalPotential, GlobalCache};
/// use gumol_core::types::{Vector3D, Matrix3};
/// use gumol_core::sys::Configuration;
///
/// /// Shift the energy of all the particles by a given delta.
/// #[derive(Clone)]
/// struct ShiftAll {
///     delta: f64,
/// }
///
/// impl GlobalPotential for ShiftAll {
///     fn cutoff(&self) -> Option<f64> {
///         None
///     }
///
///     fn energy(&self, configuration: &Configuration) -> f64 {
///         // shift all particles by delta
///         self.delta * configuration.size() as f64
///     }
///
///     fn forces(&self, _: &Configuration, _: &mut [Vector3D]) {
///         // this potential does not changes the forces
///     }
///
///     fn atomic_virial(&self, _: &Configuration) -> Matrix3 {
///         // the virial is null as all the forces are null
///         Matrix3::zero()
///     }
/// }
///
/// impl GlobalCache for ShiftAll {
///     fn move_molecule_cost(&self, _: &Configuration, _: usize, _: &[Vector3D]) -> f64 {
///         // The cost of moving particles is null, because all the particles
///         // get the same energy shift whatever there position are.
///         return 0.0
///     }
///
///     fn update(&self) {
///         // We are not storing anything in the ShiftAll struct, so this
///         // function is a no-op.
///     }
/// }
/// let cache = ShiftAll { delta: 1.0 };
/// cache.update();
/// ```
pub trait GlobalCache {
    /// Get the cost of moving a rigid molecule in the system.
    ///
    /// This function is passed the current `configuration`, the index of the
    /// molecule in the configuration; and the `new_positions` of the
    /// particles. The previous positions of the particles are still in the
    /// system.
    fn move_molecule_cost(
        &self,
        configuration: &Configuration,
        molecule_id: usize,
        new_positions: &[Vector3D],
    ) -> f64;

    /// Update the cache as needed after a call to `move_molecule_cost`.
    ///
    /// If the Monte Carlo move is accepted, this function will be called and
    /// should update any cached quantity so that further call to
    /// `GlobalPotential::energy` gives the right value.
    fn update(&self);
}

/// Electrostatic potential solver.
///
/// This trait is a marker trait for [global potentials][GlobalPotential] that
/// are actually coulombic potential solvers.
///
/// [GlobalPotential]: trait.GlobalPotential.html
pub trait CoulombicPotential: GlobalPotential + BoxCloneCoulombic {
    /// Set the pair restriction scheme to use to the given `restriction`. All
    /// future call to `GlobalPotential::energy`, `GlobalPotential::force` or
    /// `GlobalPotential::virial` should use this restriction.
    fn set_restriction(&mut self, restriction: PairRestriction);

    /// Real-space kernel parameters, when this solver has a device implementation.
    ///
    /// Reciprocal-space and mesh work stay on the CPU. The default is `None`,
    /// which keeps the whole solver on the host.
    fn real_space_kernel(&self) -> Option<RealSpaceKernel> {
        None
    }

    /// Scale applied to the pair `(i, j)` by the CPU solver.
    ///
    /// `0` drops a Wolf pair. Ewald and PME use the same scale as their
    /// real-space term, including the reciprocal-space cancellation at scale 0.
    fn coulomb_scale(&self, _configuration: &Configuration, _i: usize, _j: usize) -> f64 {
        1.0
    }

    /// Complete candidates for nonunit real-space pair scales, in increasing
    /// `(i, j)` order with `i < j`. Candidates may include scale-one pairs.
    /// `None` requires the caller to inspect all pairs; custom solvers retain
    /// that behavior unless they provide a complete candidate list.
    fn real_space_exception_pairs(
        &self,
        _configuration: &Configuration,
    ) -> Option<Vec<(usize, usize)>> {
        None
    }

    /// Energy and force-scalar difference between `scale` and a scale-1 real-space pair.
    ///
    /// The force on atom `i` is `force_scalar * rij` with `rij = ri - rj`.
    /// Host exclusion correction uses this so the device can sum every pair at
    /// scale 1 and the CPU formulas stay the source of the exclusion rule.
    fn real_space_scale_delta(&self, _qiqj: f64, _distance: f64, _scale: f64) -> (f64, f64) {
        (0.0, 0.0)
    }

    /// Add reciprocal-space forces. Wolf does nothing.
    fn add_reciprocal_forces(&self, _configuration: &Configuration, _forces: &mut [Vector3D]) {}

    /// Reciprocal energy plus the Ewald/PME self term.
    ///
    /// Wolf returns 0: the device kernel includes the Wolf self energy.
    fn reciprocal_energy(&self, _configuration: &Configuration) -> f64 {
        0.0
    }

    /// Reciprocal atomic virial. Wolf returns zero.
    fn reciprocal_atomic_virial(&self, _configuration: &Configuration) -> Matrix3 {
        Matrix3::zero()
    }

    /// Cheap O(1) header `(grid_dims, bspline_order, alpha)` when this solver is PME.
    fn pme_reciprocal_header(
        &self,
        _configuration: &Configuration,
    ) -> Option<([usize; 3], usize, f64)> {
        None
    }

    /// Prepared PME half-spectrum influence prefactors for GPU PME offloading.
    fn pme_reciprocal_params(&self, _configuration: &Configuration) -> Option<PmeReciprocalParams> {
        None
    }

    /// Prepared PME half-spectrum virial influence tuples packed as 6 doubles per
    /// spectrum point `[prefactor, kx, ky, kz, factor, mult]` for GPU SPME virial.
    fn pme_reciprocal_virial_influences(&self, _configuration: &Configuration) -> Option<Vec<f64>> {
        None
    }
}

/// Read-only snapshot of prepared PME reciprocal-mesh parameters for GPU offloading.
#[derive(Clone, Debug)]
pub struct PmeReciprocalParams {
    /// Reciprocal grid dimensions `[K0, K1, K2]` (`K2` even and `>= 4`).
    pub grid: [usize; 3],
    /// Cardinal B-spline interpolation order (e.g. `6`).
    pub order: usize,
    /// Ewald splitting parameter `alpha` (in Å⁻¹).
    pub alpha: f64,
    /// Half-spectrum influence prefactors `prefactor(i0, i1, i2)` of length `K0 * K1 * (K2/2 + 1)`.
    pub influences_prefactor: Vec<f64>,
}

/// Real-space electrostatic kernel a GPU can evaluate.
///
/// The shift constants for Wolf are the ones the CPU solver already uses.
/// Ewald and PME share the erfc real-space sum; their reciprocal work is separate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RealSpaceKernel {
    /// Shifted Wolf pair sum.
    Wolf {
        /// Damping parameter.
        alpha: f64,
        /// Real-space cutoff in Å.
        cutoff: f64,
        /// `erfc(alpha * cutoff) / cutoff`.
        energy_shift: f64,
        /// Shift subtracted from the force factor.
        force_shift: f64,
    },
    /// Ewald or PME real-space erfc sum at pair scale 1.
    Ewald {
        /// Splitting parameter.
        alpha: f64,
        /// Real-space cutoff in Å.
        cutoff: f64,
    },
}

impl_box_clone!(CoulombicPotential, BoxCloneCoulombic, box_clone_coulombic);

/// Apply force-only real-space Coulomb exclusion/scale corrections for a cached
/// list of `(i, j, qiqj, scale)` exception pairs without acquiring solver locks.
///
/// Uses Rayon parallelism with deterministic ordered accumulation for large pair
/// lists, preserving exact agreement with `CoulombicPotential::real_space_scale_delta`.
pub fn apply_coulomb_scale_deltas_forces_only(
    configuration: &Configuration,
    kernel: RealSpaceKernel,
    pairs: &[(usize, usize, f64, f64)],
    forces: &mut [Vector3D],
) {
    use crate::consts::FOUR_PI_EPSILON_0;
    use crate::math::{erf, erfc};
    use rayon::prelude::*;
    use std::f64::consts::FRAC_2_SQRT_PI;

    #[inline]
    fn ewald_force_pair(alpha: f64, cutoff: f64, scale: f64, qiqj: f64, r: f64) -> f64 {
        if r > cutoff && scale == 1.0 {
            return 0.0;
        }
        let coulomb = qiqj / FOUR_PI_EPSILON_0;
        let damping = alpha * FRAC_2_SQRT_PI * f64::exp(-alpha * alpha * r * r);
        if scale == 1.0 {
            coulomb / (r * r) * (damping + erfc(alpha * r) / r)
        } else if scale == 0.0 {
            coulomb / (r * r) * (damping - erf(alpha * r) / r)
        } else {
            coulomb / (r * r) * (damping + (scale - erf(alpha * r)) / r)
        }
    }

    #[inline]
    fn pair_delta(
        configuration: &Configuration,
        kernel: RealSpaceKernel,
        i: usize,
        j: usize,
        qiqj: f64,
        scale: f64,
    ) -> Option<(usize, usize, Vector3D)> {
        if qiqj == 0.0 || scale == 1.0 {
            return None;
        }
        let rij = configuration.nearest_image(i, j);
        let distance = rij.norm();
        if distance < 1e-12 {
            return None;
        }
        let force_scalar = match kernel {
            RealSpaceKernel::Ewald { alpha, cutoff } => {
                ewald_force_pair(alpha, cutoff, scale, qiqj, distance)
                    - ewald_force_pair(alpha, cutoff, 1.0, qiqj, distance)
            }
            RealSpaceKernel::Wolf {
                alpha,
                cutoff,
                force_shift,
                ..
            } => {
                if distance > cutoff {
                    return None;
                }
                let r2 = distance * distance;
                let ar = alpha * distance;
                let factor = erfc(ar) / r2 + alpha * FRAC_2_SQRT_PI * f64::exp(-ar * ar) / distance;
                let force_pair = qiqj * (factor - force_shift) / (distance * FOUR_PI_EPSILON_0);
                (scale - 1.0) * force_pair
            }
        };
        if force_scalar == 0.0 {
            None
        } else {
            Some((i, j, force_scalar * rij))
        }
    }

    if pairs.len() >= 1024 {
        let chunks: Vec<Vec<(usize, usize, Vector3D)>> = pairs
            .par_chunks(1024)
            .map(|chunk| {
                let mut out = Vec::with_capacity(chunk.len());
                for &(i, j, qiqj, scale) in chunk {
                    if let Some(delta) = pair_delta(configuration, kernel, i, j, qiqj, scale) {
                        out.push(delta);
                    }
                }
                out
            })
            .collect();
        for chunk in chunks {
            for (i, j, force) in chunk {
                forces[i] += force;
                forces[j] -= force;
            }
        }
    } else {
        for &(i, j, qiqj, scale) in pairs {
            if let Some((i, j, force)) = pair_delta(configuration, kernel, i, j, qiqj, scale) {
                forces[i] += force;
                forces[j] -= force;
            }
        }
    }
}

/// Apply pre-filtered intramolecular Coulomb exclusion / 1–4 scaling force and
/// atomic-virial deltas (exact match to `apply_coulomb_scale_deltas_forces_only`).
pub fn apply_coulomb_scale_deltas_forces_and_virial(
    configuration: &Configuration,
    kernel: RealSpaceKernel,
    pairs: &[(usize, usize, f64, f64)],
    forces: &mut [Vector3D],
) -> Matrix3 {
    use crate::consts::FOUR_PI_EPSILON_0;
    use crate::math::{erf, erfc};
    use rayon::prelude::*;
    use std::f64::consts::FRAC_2_SQRT_PI;

    #[inline]
    fn ewald_force_pair(alpha: f64, cutoff: f64, scale: f64, qiqj: f64, r: f64) -> f64 {
        if r > cutoff && scale == 1.0 {
            return 0.0;
        }
        let coulomb = qiqj / FOUR_PI_EPSILON_0;
        let damping = alpha * FRAC_2_SQRT_PI * f64::exp(-alpha * alpha * r * r);
        if scale == 1.0 {
            coulomb / (r * r) * (damping + erfc(alpha * r) / r)
        } else if scale == 0.0 {
            coulomb / (r * r) * (damping - erf(alpha * r) / r)
        } else {
            coulomb / (r * r) * (damping + (scale - erf(alpha * r)) / r)
        }
    }

    #[inline]
    fn pair_delta(
        configuration: &Configuration,
        kernel: RealSpaceKernel,
        i: usize,
        j: usize,
        qiqj: f64,
        scale: f64,
    ) -> Option<(usize, usize, Vector3D, Matrix3)> {
        if qiqj == 0.0 || scale == 1.0 {
            return None;
        }
        let rij = configuration.nearest_image(i, j);
        let distance = rij.norm();
        if distance < 1e-12 {
            return None;
        }
        let force_scalar = match kernel {
            RealSpaceKernel::Ewald { alpha, cutoff } => {
                ewald_force_pair(alpha, cutoff, scale, qiqj, distance)
                    - ewald_force_pair(alpha, cutoff, 1.0, qiqj, distance)
            }
            RealSpaceKernel::Wolf {
                alpha,
                cutoff,
                force_shift,
                ..
            } => {
                if distance > cutoff {
                    return None;
                }
                let r2 = distance * distance;
                let ar = alpha * distance;
                let factor = erfc(ar) / r2 + alpha * FRAC_2_SQRT_PI * f64::exp(-ar * ar) / distance;
                let force_pair = qiqj * (factor - force_shift) / (distance * FOUR_PI_EPSILON_0);
                (scale - 1.0) * force_pair
            }
        };
        if force_scalar == 0.0 {
            None
        } else {
            let force = force_scalar * rij;
            Some((i, j, force, force.tensorial(&rij)))
        }
    }

    let mut virial = Matrix3::zero();
    if pairs.len() >= 1024 {
        let chunks: Vec<(Vec<(usize, usize, Vector3D)>, Matrix3)> = pairs
            .par_chunks(1024)
            .map(|chunk| {
                let mut out = Vec::with_capacity(chunk.len());
                let mut local_v = Matrix3::zero();
                for &(i, j, qiqj, scale) in chunk {
                    if let Some((a, b, force, dv)) =
                        pair_delta(configuration, kernel, i, j, qiqj, scale)
                    {
                        out.push((a, b, force));
                        local_v += dv;
                    }
                }
                (out, local_v)
            })
            .collect();
        for (chunk, local_v) in chunks {
            virial += local_v;
            for (i, j, force) in chunk {
                forces[i] += force;
                forces[j] -= force;
            }
        }
    } else {
        for &(i, j, qiqj, scale) in pairs {
            if let Some((i, j, force, dv)) = pair_delta(configuration, kernel, i, j, qiqj, scale) {
                forces[i] += force;
                forces[j] -= force;
                virial += dv;
            }
        }
    }
    virial
}

/// Minimum fixed-point fractional shift accepted for deterministic GPU SPME.
/// At `shift >= 30`, `1 LSB <= 2^-30 ≈ 9.31e-10 e`; systems with astronomical
/// total charge that cannot fit within signed 64-bit headroom at `shift >= 30`
/// return `Ok(None)` so deterministic mode falls back cleanly to validated
/// deterministic CPU SPME rather than silently using FP64 `atomicAdd`.
pub const PME_MIN_FIXED_POINT_SHIFT: u32 = 30;
/// Maximum fixed-point fractional shift used for deterministic GPU SPME (`2^46`).
pub const PME_MAX_FIXED_POINT_SHIFT: u32 = 46;

/// Choose the largest exact power-of-two fixed-point scale `2^shift` (and exact
/// inverse `2^-shift`) in `[PME_MIN_FIXED_POINT_SHIFT, PME_MAX_FIXED_POINT_SHIFT]`
/// that unconditionally guarantees zero signed 64-bit wraparound for ANY particle
/// positions, grid dimensions, or thread interleaving:
///
/// ```text
/// max |fixed_grid[idx]| <= (sum_i |q_i|) * 2^shift + 0.5 * N * order^3 < 2^62
/// ```
pub fn pme_fixed_point_scale(
    charges: &[f64],
    order: usize,
) -> Result<Option<(f64, f64)>, &'static str> {
    let mut sum_abs = 0.0_f64;
    for &q in charges {
        if !q.is_finite() {
            return Err("non-finite charge encountered in GPU PME");
        }
        sum_abs += q.abs();
    }
    if !sum_abs.is_finite() {
        return Ok(None);
    }
    let stencil_writes = (charges.len() as f64) * (order as f64).powi(3);
    let rounding_bound = 0.5 * stencil_writes;
    let limit = (1_u64 << 62) as f64;
    if !rounding_bound.is_finite() || rounding_bound >= limit {
        return Ok(None);
    }
    for shift in (PME_MIN_FIXED_POINT_SHIFT..=PME_MAX_FIXED_POINT_SHIFT).rev() {
        let scale = (1_u64 << shift) as f64;
        let worst_case = sum_abs * scale + rounding_bound;
        if worst_case.is_finite() && worst_case < limit {
            let inv_scale = (-(shift as f64)).exp2();
            return Ok(Some((scale, inv_scale)));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod pme_fixed_point_tests {
    use super::*;

    #[test]
    fn fixed_point_scale_prevents_signed_64_wrap_on_vers_counterexample() {
        // Exact O7-VERS-01 counterexample: 131,072 unit charges all landing on one voxel at order 2.
        let charges = vec![1.0_f64; 131_072];
        let (scale, inv_scale) = pme_fixed_point_scale(&charges, 2)
            .expect("valid charges")
            .expect("131,072 unit charges must qualify for fixed-point GPU PME");
        assert!(scale < (1_u64 << 46) as f64, "shift 46 would wrap at 2^63; got scale={scale}");

        let mut acc: u64 = 0;
        for &q in &charges {
            let fixed = (q * scale).round_ties_even() as i64;
            acc = acc.wrapping_add(fixed as u64);
        }
        let decoded = (acc as i64) as f64 * inv_scale;
        assert_eq!(decoded, 131_072.0, "signed decode must match exact +131,072 without wrap");
    }

    #[test]
    fn fixed_point_scale_covers_cxcr4_scale_and_rejects_extreme_or_nan() {
        let cxcr4_like = vec![-1.0_f64; 266_968];
        let (scale, inv_scale) = pme_fixed_point_scale(&cxcr4_like, 6)
            .expect("valid charges")
            .expect("CXCR4-scale total charge must qualify");
        assert!(inv_scale <= 1e-12, "LSB must stay <= 1e-12 e (got {inv_scale:.3e})");
        let worst = 266_968.0 * scale + 0.5 * 266_968.0 * 216.0;
        assert!(worst < (1_u64 << 62) as f64, "worst-case accumulator must stay < 2^62");

        let huge = vec![1e10_f64; 10];
        assert!(
            pme_fixed_point_scale(&huge, 6).expect("finite huge").is_none(),
            "extreme total charge must return None to route to deterministic CPU PME"
        );
        assert!(pme_fixed_point_scale(&[1.0, f64::NAN], 6).is_err());
        assert!(pme_fixed_point_scale(&[f64::INFINITY], 6).is_err());
    }
}

mod wolf;
pub use self::wolf::Wolf;

mod ewald;
pub use self::ewald::{Ewald, SharedEwald};

#[cfg(feature = "pme")]
mod pme;
#[cfg(feature = "pme")]
pub use self::pme::{Pme, SharedPme};
