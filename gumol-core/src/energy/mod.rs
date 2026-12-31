// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Interaction potentials for energy and forces computations
//!
//! # Potentials
//!
//! In classical simulations, the total energy of a system is separated as a
//! sum containing terms from the non-bonded pairs, the bonds, the angles, the
//! dihedral angles in the system; and the electrostatic interactions.
//!
//! Potentials are used to compute the interaction energy in a system. They are
//! represented by a [`Potential`][Potential] trait, used to compute the force
//! and the energy of interaction. In order to add a new potential to gumol,
//! one has to implement the Potential trait, and then indicate how the
//! potential can be used. This is done by implementing one or more of the
//! potentials marker traits:
//!
//! - [`PairPotential`][PairPotential] for non-bonded two body interactions;
//! - [`BondPotential`][BondPotential] for covalent bonds interactions;
//! - [`AnglePotential`][AnglePotential] for covalent angles interactions;
//! - [`DihedralPotential`][DihedralPotential] for covalent dihedral angles
//!   interactions.
//!
//! ```
//! use gumol_core::energy::{Potential, PairPotential, DihedralPotential};
//!
//! #[derive(Clone)]
//! struct OnePotential;
//!
//! // OnePotential is a potential
//! impl Potential for OnePotential {
//!     fn energy(&self, _: f64) -> f64 {1.0}
//!     fn force(&self, _: f64) -> f64 {0.0}
//! }
//!
//! // It can be used for pair and dihedral potentials, but not for angles or
//! // bonds.
//! impl PairPotential for OnePotential {
//!     /* some code omitted */
//!     # fn tail_energy(&self, cutoff: f64) -> f64 {0.0}
//!     # fn tail_virial(&self, cutoff: f64) -> f64 {0.0}
//! }
//! impl DihedralPotential for OnePotential {}
//! assert_eq!(OnePotential.energy(1.0), 1.0);
//! ```
//!
//! # Global and Coulombic potentials
//!
//! Global potentials are potentials that have an effect on the whole system at
//! once. They are defined by implementing the [`GlobalPotential`]
//! [GlobalPotential] trait. [`CoulombicPotential`][CoulombicPotential] are a
//! specific version of global potentials used to compute electrostatic
//! interactions.
//!
//! [Potential]: trait.Potential.html
//! [PairPotential]: trait.PairPotential.html
//! [BondPotential]: trait.BondPotential.html
//! [AnglePotential]: trait.AnglePotential.html
//! [DihedralPotential]: trait.DihedralPotential.html
//! [GlobalPotential]: trait.GlobalPotential.html
//! [CoulombicPotential]: trait.CoulombicPotential.html
use crate::{Matrix3, Vector3D};

/// Plain-data representation of built-in bonded potentials for device offload.
#[derive(Clone, Debug, PartialEq)]
pub enum GpuBondedPotential {
    /// Zero-force potential (`NullPotential`).
    Null,
    /// Harmonic potential `V(x) = 0.5 * k * (x - x0)^2`.
    Harmonic {
        /// Force constant `k`.
        k: f64,
        /// Equilibrium distance or angle `x0`.
        x0: f64,
    },
    /// Cosine harmonic potential `V(x) = 0.5 * k * (cos(x) - cos_x0)^2`.
    CosineHarmonic {
        /// Force constant `k`.
        k: f64,
        /// Precomputed `cos(x0)`.
        cos_x0: f64,
    },
    /// Morse potential `V(x) = depth * (1 - exp(a * (x0 - x)))^2`.
    Morse {
        /// Well width `a`.
        a: f64,
        /// Well depth.
        depth: f64,
        /// Equilibrium distance or angle `x0`.
        x0: f64,
    },
    /// Single periodic torsion `V(phi) = k * (1 + cos(n * phi - delta))`.
    Torsion {
        /// Multiplicity `n`.
        n: u32,
        /// Force constant `k`.
        k: f64,
        /// Phase offset `delta`.
        delta: f64,
    },
    /// Sum of periodic torsions `(n, k, delta)`.
    TorsionSum(Vec<(u32, f64, f64)>),
}

/// A potential for force and energy computations.
///
/// A potential is defined with two functions that takes a single scalar
/// variable and return the corresponding energy or norm of the force. The
/// scalar variable will be the distance for pair potentials, the angle for
/// angles or dihedral angles potentials, *etc.*
///
/// # Example
///
/// ```
/// # use std::f64;
/// use gumol_core::energy::Potential;
///
/// /// An hard sphere potential
/// #[derive(Clone)]
/// struct HardSphere {
///     /// Sphere radius
///     pub r: f64
/// }
///
/// impl Potential for HardSphere {
///     fn energy(&self, x: f64) -> f64 {
///         if x < self.r {
///             f64::INFINITY
///         } else {
///             0.0
///         }
///     }
///
///     fn force(&self, x: f64) -> f64 {
///         0.0
///     }
/// }
/// assert!(HardSphere { r: 1.0 }.energy(0.5).is_infinite());
/// ```
pub trait Potential: Sync + Send {
    /// Get the energy corresponding to the variable `x`
    fn energy(&self, x: f64) -> f64;
    /// Get the force norm corresponding to the variable `x`
    fn force(&self, x: f64) -> f64;
    /// Equilibrium value of `x`, when this potential has one.
    ///
    /// Bond and angle constraints use this as the target distance or angle.
    /// Potentials without a defined equilibrium return `None`, and the
    /// constraint then keeps the distance from the configuration at setup.
    fn equilibrium(&self) -> Option<f64> {
        None
    }
    /// Plain-data parameters for GPU bonded force evaluation when supported.
    fn gpu_bonded_desc(&self) -> Option<GpuBondedPotential> {
        None
    }
}

/// Marker trait for potentials that can be used for non-bonded two body
/// interactions.
///
/// # Example
///
/// ```
/// use gumol_core::energy::{Potential, PairPotential};
///
/// // A no-op potential
/// #[derive(Clone)]
/// struct Null;
///
/// impl Potential for Null {
///     fn energy(&self, x: f64) -> f64 {0.0}
///     fn force(&self, x: f64) -> f64 {0.0}
/// }
///
/// // By implementing this trait, we can use the Null potential for pair
/// // interactions
/// impl PairPotential for Null {
///     fn tail_energy(&self, cutoff: f64) -> f64 {
///         return 0.0;
///     }
///
///     fn tail_virial(&self, cutoff: f64) -> f64 {
///         return 0.0;
///     }
/// }
/// assert_eq!(Null.energy(1.0), 0.0);
/// ```
pub trait PairPotential: Potential + BoxClonePair {
    /// Compute the virial contribution corresponding to the distance `r`
    /// between the particles.
    fn virial(&self, r: &Vector3D) -> Matrix3 {
        let norm = r.norm();
        if norm < 1e-10 {
            return Matrix3::zero();
        }
        // force = f(r) * r / r avoids a second sqrt from normalized()
        let force = (self.force(norm) / norm) * r;
        force.tensorial(r)
    }

    /// Compute the tail correction to the energy for the given cutoff.
    ///
    /// Calling `V(r)` the `Potential::energy(r)` function corresponding to this
    /// potential, this function should return the integral from `cutoff` to
    /// infinity of `r^2 V(r)`: `\int_{cutoff}^\infty r^2 V(r) dr`.
    ///
    /// If this integral does not converge for the current potential, this
    /// function should then return 0 to disable tail corrections.
    fn tail_energy(&self, cutoff: f64) -> f64;

    /// Compute the tail correction to the virial for the given cutoff.
    ///
    /// Calling `f(r)` the `Potential::force(r)` function corresponding to this
    /// potential, this function should return the integral from `cutoff` to
    /// infinity of `f(r) r^3`: `\int_{cutoff}^\infty r^3 f(r) dr`.
    ///
    /// If this integral does not converge for the current potential, this
    /// function should then return 0.0 to disable tail corrections.
    fn tail_virial(&self, cutoff: f64) -> f64;

    /// Get Lennard-Jones parameters (sigma, epsilon) if this potential is LJ.
    /// Returns `None` for non-LJ potentials. Used for GPU acceleration.
    fn lj_params(&self) -> Option<(f64, f64)> {
        None
    }

    /// Get ZBL parameters (coulomb_prefactor, screening_length) if this
    /// potential is ZBL. Returns `None` for non-ZBL potentials.
    fn zbl_params(&self) -> Option<(f64, f64)> {
        None
    }

    /// Get GPU parameter block for the generalized kernel.
    ///
    /// Returns a fixed-size array of doubles that encodes the potential type
    /// and its parameters in a format the GPU kernel understands. Returns
    /// `None` if this potential cannot be computed on GPU.
    fn gpu_params(&self, cutoff: f64) -> Option<[f64; 24]> {
        if let Some((sigma, epsilon)) = self.lj_params() {
            let mut p = [0.0; 24];
            p[0] = 0.0; // POT_LJ
            p[1] = cutoff;
            p[2] = sigma;
            p[3] = epsilon;
            return Some(p);
        }
        if let Some((coulomb, screen)) = self.zbl_params() {
            let mut p = [0.0; 24];
            p[0] = 1.0; // POT_ZBL
            p[1] = cutoff;
            p[2] = coulomb;
            p[3] = screen;
            return Some(p);
        }
        None
    }
}
impl_box_clone!(PairPotential, BoxClonePair, box_clone_pair);

/// Marker trait for potentials that can be used for molecular bonds.
///
/// # Example
///
/// ```
/// use gumol_core::energy::{Potential, BondPotential};
///
/// // A no-op potential
/// #[derive(Clone)]
/// struct Null;
///
/// impl Potential for Null {
///     fn energy(&self, x: f64) -> f64 {0.0}
///     fn force(&self, x: f64) -> f64 {0.0}
/// }
///
/// // Now we can use the Null potential for bonds
/// impl BondPotential for Null {}
/// assert_eq!(Null.energy(1.0), 0.0);
/// ```
pub trait BondPotential: Potential + BoxCloneBond {
    /// Compute the virial contribution corresponding to the distance `r`
    /// between the particles.
    fn virial(&self, r: &Vector3D) -> Matrix3 {
        let norm = r.norm();
        if norm < 1e-10 {
            return Matrix3::zero();
        }
        // force = f(r) * r / r avoids a second sqrt from normalized()
        let force = (self.force(norm) / norm) * r;
        force.tensorial(r)
    }
}
impl_box_clone!(BondPotential, BoxCloneBond, box_clone_bond);

/// Marker trait for potentials that can be used for molecular angles.
///
/// # Example
///
/// ```
/// use gumol_core::energy::{Potential, AnglePotential};
///
/// // A no-op potential
/// #[derive(Clone)]
/// struct Null;
///
/// impl Potential for Null {
///     fn energy(&self, x: f64) -> f64 {0.0}
///     fn force(&self, x: f64) -> f64 {0.0}
/// }
///
/// // Now we can use the Null potential for angles
/// impl AnglePotential for Null {}
/// assert_eq!(Null.energy(1.0), 0.0);
/// ```
pub trait AnglePotential: Potential + BoxCloneAngle {}
impl_box_clone!(AnglePotential, BoxCloneAngle, box_clone_angle);

/// Marker trait for potentials that can be used for molecular dihedral angles.
///
/// # Example
///
/// ```
/// use gumol_core::energy::{Potential, DihedralPotential};
///
/// // A no-op potential
/// #[derive(Clone)]
/// struct Null;
///
/// impl Potential for Null {
///     fn energy(&self, x: f64) -> f64 {0.0}
///     fn force(&self, x: f64) -> f64 {0.0}
/// }
///
/// // Now we can use the Null potential for dihedral angles
/// impl DihedralPotential for Null {}
/// assert_eq!(Null.energy(1.0), 0.0);
/// ```
pub trait DihedralPotential: Potential + BoxCloneDihedral {}
impl_box_clone!(DihedralPotential, BoxCloneDihedral, box_clone_dihedral);

mod functions;
pub use self::functions::Mie;
pub use self::functions::{BornMayerHuggins, Buckingham, Gaussian, Morse, Torsion, TorsionSum};
pub use self::functions::{CosineHarmonic, Harmonic, LennardJones, LennardJonesAB, NullPotential};
pub use self::functions::{PotentialSpline, ZBL};

mod computations;
pub use self::computations::{Computation, TableComputation};

mod restrictions;
pub use self::restrictions::{BondPath, PairRestriction, RestrictionInfo};

mod global;
pub use self::global::{
    apply_coulomb_scale_deltas_forces_and_virial, apply_coulomb_scale_deltas_forces_only,
    pme_fixed_point_scale, CoulombicPotential, GlobalCache, GlobalPotential, PmeReciprocalParams,
    RealSpaceKernel,
};
pub use self::global::{Ewald, SharedEwald, Wolf};
#[cfg(feature = "pme")]
pub use self::global::{Pme, SharedPme};

mod pairs;
pub use self::pairs::PairInteraction;

mod cmap;
pub use self::cmap::{CmapGrid, CmapGridError, CmapTerm};
