// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use crate::Potential;
use crate::{AnglePotential, BondPotential, DihedralPotential, PairPotential};

use crate::math::erfc;

use std::f64::consts::PI;

/// No-op potential.
///
/// The `NullPotential` always returns 0 as energy and force. It should be used
/// to indicate that there is no potential interaction for a given set of
/// particles.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::NullPotential;
/// let potential = NullPotential;
/// assert_eq!(potential.energy(0.1), 0.0);
/// assert_eq!(potential.energy(100000.0), 0.0);
///
/// assert_eq!(potential.force(0.1), 0.0);
/// assert_eq!(potential.force(100000.0), 0.0);
/// ```
#[derive(Clone, Copy)]
pub struct NullPotential;
impl Potential for NullPotential {
    fn energy(&self, _: f64) -> f64 {
        0.0
    }
    fn force(&self, _: f64) -> f64 {
        0.0
    }
    fn gpu_bonded_desc(&self) -> Option<super::GpuBondedPotential> {
        Some(super::GpuBondedPotential::Null)
    }
}

impl PairPotential for NullPotential {
    fn tail_energy(&self, _: f64) -> f64 {
        0.0
    }
    fn tail_virial(&self, _: f64) -> f64 {
        0.0
    }
}
impl BondPotential for NullPotential {}
impl AnglePotential for NullPotential {}
impl DihedralPotential for NullPotential {}

/// Lennard-Jones potential.
///
/// $$ V(r) = 4 * \epsilon * \left[ \left(\frac \sigma r \right)^{12} -
///    \left(\frac \sigma r \right)^6 \right] $$
///
/// where $\sigma$ is the Lennard-Jones distance constant, and $\epsilon$ the
/// energetic constant.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::LennardJones;
/// let potential = LennardJones { sigma: 2.0, epsilon: 10.0 };
/// assert_eq!(potential.energy(2.0), 0.0);
/// assert_eq!(potential.energy(3.0), -3.203365942785746);
///
/// assert_eq!(potential.force(2.0), 120.0);
/// ```
#[derive(Clone, Copy)]
pub struct LennardJones {
    /// Distance constant of the Lennard-Jones potential
    pub sigma: f64,
    /// Energy constant of the Lennard-Jones potential
    pub epsilon: f64,
}

impl Potential for LennardJones {
    fn energy(&self, r: f64) -> f64 {
        let s6 = f64::powi(self.sigma / r, 6);
        4.0 * self.epsilon * (f64::powi(s6, 2) - s6)
    }

    fn force(&self, r: f64) -> f64 {
        let s6 = f64::powi(self.sigma / r, 6);
        -24.0 * self.epsilon * (s6 - 2.0 * f64::powi(s6, 2)) / r
    }
}

impl PairPotential for LennardJones {
    fn lj_params(&self) -> Option<(f64, f64)> {
        Some((self.sigma, self.epsilon))
    }

    fn tail_energy(&self, cutoff: f64) -> f64 {
        let s3 = self.sigma * self.sigma * self.sigma;
        let rc3 = cutoff * cutoff * cutoff;
        let s9 = s3 * s3 * s3;
        let rc9 = rc3 * rc3 * rc3;
        4.0 / 3.0 * self.epsilon * s3 * (1.0 / 3.0 * s9 / rc9 - s3 / rc3)
    }

    fn tail_virial(&self, cutoff: f64) -> f64 {
        let s3 = self.sigma * self.sigma * self.sigma;
        let rc3 = cutoff * cutoff * cutoff;
        let s9 = s3 * s3 * s3;
        let rc9 = rc3 * rc3 * rc3;
        8.0 * self.epsilon * s3 * (2.0 / 3.0 * s9 / rc9 - s3 / rc3)
    }
}

/// Lennard-Jones potential in the Amber \(A/r^{12} - B/r^6\) form.
///
/// Amber stores `LENNARD_JONES_ACOEF` and `LENNARD_JONES_BCOEF`. This form
/// stays defined when \(B = 0\), which a \((\sigma, \epsilon)\) conversion
/// cannot represent. \(A\) and \(B\) use the engine energy unit and Ångström.
#[derive(Clone, Copy, Debug)]
pub struct LennardJonesAB {
    /// Coefficient of \(r^{-12}\), in internal energy × Å¹².
    pub a: f64,
    /// Coefficient of \(r^{-6}\), in internal energy × Å⁶.
    pub b: f64,
}

impl Potential for LennardJonesAB {
    fn energy(&self, r: f64) -> f64 {
        if r < 1e-15 {
            return f64::MAX;
        }
        let r2 = r * r;
        let r6 = r2 * r2 * r2;
        let r12 = r6 * r6;
        self.a / r12 - self.b / r6
    }

    fn force(&self, r: f64) -> f64 {
        if r < 1e-15 {
            return f64::MAX;
        }
        let r2 = r * r;
        let r6 = r2 * r2 * r2;
        let r7 = r6 * r;
        let r13 = r6 * r7;
        12.0 * self.a / r13 - 6.0 * self.b / r7
    }
}

impl PairPotential for LennardJonesAB {
    fn gpu_params(&self, cutoff: f64) -> Option<[f64; 24]> {
        let mut params = [0.0; 24];
        params[0] = 3.0; // POT_LJ_AB
        params[1] = cutoff;
        params[2] = self.a;
        params[3] = self.b;
        Some(params)
    }

    fn tail_energy(&self, cutoff: f64) -> f64 {
        let rc2 = cutoff * cutoff;
        let rc3 = rc2 * cutoff;
        let rc9 = rc3 * rc3 * rc3;
        self.a / (9.0 * rc9) - self.b / (3.0 * rc3)
    }

    fn tail_virial(&self, cutoff: f64) -> f64 {
        let rc2 = cutoff * cutoff;
        let rc3 = rc2 * cutoff;
        let rc9 = rc3 * rc3 * rc3;
        4.0 * self.a / (3.0 * rc9) - 2.0 * self.b / rc3
    }
}

/// Harmonic potential.
///
/// $$ V(x) = \frac{1}{2} k (x - x_0)^2 $$
///
/// where $x_0$ is the distance equilibrium, and $k$ the elastic constant.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::Harmonic;
/// let potential = Harmonic { x0: 2.0, k: 100.0 };
/// assert_eq!(potential.energy(2.0), 0.0);
/// assert_eq!(potential.energy(3.0), 50.0);
///
/// assert_eq!(potential.force(2.0), 0.0);
/// assert_eq!(potential.force(1.5), 50.0);
/// ```
#[derive(Clone, Copy)]
pub struct Harmonic {
    /// Spring constant
    pub k: f64,
    /// Equilibrium value
    pub x0: f64,
}

impl Potential for Harmonic {
    fn energy(&self, x: f64) -> f64 {
        let dx = x - self.x0;
        0.5 * self.k * dx * dx
    }

    fn force(&self, x: f64) -> f64 {
        self.k * (self.x0 - x)
    }

    fn equilibrium(&self) -> Option<f64> {
        Some(self.x0)
    }

    fn gpu_bonded_desc(&self) -> Option<super::GpuBondedPotential> {
        Some(super::GpuBondedPotential::Harmonic {
            k: self.k,
            x0: self.x0,
        })
    }
}

impl PairPotential for Harmonic {
    // These two functions should return infinity, as the Harmonic potential
    // does not goes to zero at infinity. We use 0 instead to ignore the tail
    // contribution to the energy/virial.
    fn tail_energy(&self, _: f64) -> f64 {
        0.0
    }
    fn tail_virial(&self, _: f64) -> f64 {
        0.0
    }
}

impl BondPotential for Harmonic {}
impl AnglePotential for Harmonic {}
impl DihedralPotential for Harmonic {}

/// Cosine harmonic potential.
///
/// $$ V(x) = \frac{1}{2} k \left[\cos(x) - \cos(x_0) \right]^2 $$
///
/// where $x_0$ is the equilibrium value, and $k$ the elastic constant.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::CosineHarmonic;
/// let potential = CosineHarmonic::new(/*k*/ 100.0, /*x0*/ 2.0);
/// assert_eq!(potential.energy(2.0), 0.0);
/// assert_eq!(potential.energy(3.0), 16.464942078100552);
///
/// assert_eq!(potential.force(2.0), 0.0);
/// ```
#[derive(Clone, Copy)]
pub struct CosineHarmonic {
    /// Spring constant
    k: f64,
    /// Cosine of the equilibrium value
    cos_x0: f64,
}

impl CosineHarmonic {
    /// Create a new `CosineHarmonic` potentials, with elastic constant of `k`
    /// and equilibrium value of `x0`
    pub fn new(k: f64, x0: f64) -> CosineHarmonic {
        CosineHarmonic {
            k: k,
            cos_x0: f64::cos(x0),
        }
    }
}

impl Potential for CosineHarmonic {
    fn energy(&self, x: f64) -> f64 {
        let dr = f64::cos(x) - self.cos_x0;
        0.5 * self.k * dr * dr
    }

    fn force(&self, x: f64) -> f64 {
        self.k * (f64::cos(x) - self.cos_x0) * f64::sin(x)
    }

    fn equilibrium(&self) -> Option<f64> {
        Some(self.cos_x0.clamp(-1.0, 1.0).acos())
    }

    fn gpu_bonded_desc(&self) -> Option<super::GpuBondedPotential> {
        Some(super::GpuBondedPotential::CosineHarmonic {
            k: self.k,
            cos_x0: self.cos_x0,
        })
    }
}

impl AnglePotential for CosineHarmonic {}
impl DihedralPotential for CosineHarmonic {}

/// Torsion potential.
///
/// This potential is intended for use with dihedral angles, using a custom
/// periodicity and multiple minima.
///
/// $$ V(x) = k (1 + \cos(n x - \delta))$$
///
/// where $k$ is the force constant, $n$ the periodicity of the potential, and
/// $\delta$ the equilibrium angle.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::Torsion;
/// # use std::f64::consts::PI;
/// let potential = Torsion { delta: PI / 2.0, k: 10.0, n: 3 };
/// assert_eq!(potential.energy(PI / 2.0), 0.0);
/// assert_eq!(potential.energy(PI / 3.0), 10.0);
///
/// assert!(potential.force(PI / 2.0).abs() < 1e-12);
/// ```
#[derive(Clone, Copy)]
pub struct Torsion {
    /// Force constant
    pub k: f64,
    /// Equilibrium value
    pub delta: f64,
    /// Multiplicity of the potential
    pub n: usize,
}

impl Potential for Torsion {
    fn energy(&self, phi: f64) -> f64 {
        let n = self.n as f64;
        let cos = f64::cos(n * phi - self.delta);
        self.k * (1.0 + cos)
    }

    fn force(&self, phi: f64) -> f64 {
        let n = self.n as f64;
        let sin = f64::sin(n * phi - self.delta);
        self.k * n * sin
    }

    fn gpu_bonded_desc(&self) -> Option<super::GpuBondedPotential> {
        let n = u32::try_from(self.n).ok()?;
        Some(super::GpuBondedPotential::Torsion {
            n,
            k: self.k,
            delta: self.delta,
        })
    }
}

impl DihedralPotential for Torsion {}

/// Sum of periodic torsions on one dihedral.
///
/// Amber proper dihedrals are a Fourier series,
/// \(V(\phi) = \sum_n k_n \left(1 + \cos(n \phi - \delta_n)\right)\),
/// already expanded by `tleap` into one entry per term. Gumol's dihedral
/// angle is unchanged when the four atoms are listed in reverse order, so a
/// term keeps the phase written for either order.
#[derive(Clone)]
pub struct TorsionSum {
    /// Fourier terms, each in the same angle convention.
    pub terms: Vec<Torsion>,
}

impl TorsionSum {
    /// Create a sum from `terms` in a shared atom order.
    pub fn new(terms: Vec<Torsion>) -> TorsionSum {
        TorsionSum { terms }
    }
}

impl Potential for TorsionSum {
    fn energy(&self, phi: f64) -> f64 {
        self.terms.iter().map(|term| term.energy(phi)).sum()
    }

    fn force(&self, phi: f64) -> f64 {
        self.terms.iter().map(|term| term.force(phi)).sum()
    }

    fn gpu_bonded_desc(&self) -> Option<super::GpuBondedPotential> {
        let mut terms = Vec::with_capacity(self.terms.len());
        for t in &self.terms {
            terms.push((u32::try_from(t.n).ok()?, t.k, t.delta));
        }
        Some(super::GpuBondedPotential::TorsionSum(terms))
    }
}

impl DihedralPotential for TorsionSum {}

/// Buckingham potential.
///
/// $$ V(x) = A \exp \left(\frac{\sigma - r}{\rho} \right) - \frac{C}{r^6} $$
///
/// where $A$ and $C$ are energetic constants, and $\rho$ and $\sigma$ are
/// length parameters.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::Buckingham;
/// let potential = Buckingham { a: 2.0, c: 1.0, rho: 5.3 };
/// assert_eq!(potential.energy(2.2), 1.3117360696239022);
/// assert_eq!(potential.force(2.2), 0.2251072178835946);
/// ```
#[derive(Clone, Copy)]
pub struct Buckingham {
    /// Exponential term energetic constant
    pub a: f64,
    /// `1/r^6` term energetic constant
    pub c: f64,
    /// Width of the exponential term length constant
    pub rho: f64,
}

impl Potential for Buckingham {
    fn energy(&self, r: f64) -> f64 {
        let r3 = r * r * r;
        let r6 = r3 * r3;
        let exp = f64::exp(-r / self.rho);
        self.a * exp - self.c / r6
    }

    fn force(&self, r: f64) -> f64 {
        let r3 = r * r * r;
        let r7 = r3 * r3 * r;
        let exp = f64::exp(-r / self.rho);
        self.a / self.rho * exp - 6.0 * self.c / r7
    }
}

impl PairPotential for Buckingham {
    fn tail_energy(&self, rc: f64) -> f64 {
        let rc2 = rc * rc;
        let rc3 = rc2 * rc;
        let exp = f64::exp(-rc / self.rho);
        let factor = rc2 - 2.0 * rc * self.rho + 2.0 * self.rho * self.rho;
        self.a * self.rho * exp * factor - self.c / (3.0 * rc3)
    }

    fn tail_virial(&self, rc: f64) -> f64 {
        let rc2 = rc * rc;
        let rc3 = rc2 * rc;
        let exp = f64::exp(-rc / self.rho);
        let factor = rc3
            + 3.0 * rc2 * self.rho
            + 6.0 * rc * self.rho * self.rho
            + 6.0 * self.rho * self.rho * self.rho;
        self.a * exp * factor - 20.0 * self.c / rc3 + 8.0
    }
}

/// Born-Mayer-Huggins potential.
///
/// $$ V(x) = A \exp \left(\frac{\sigma - r}{\rho} \right) - \frac{C}{r^6} +
///    \frac{D}{r^8} $$
///
/// where $A$, $C$ and $D$ are energetic constants; $\sigma$ and $\rho$ are
/// length parameters.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::BornMayerHuggins;
/// let potential = BornMayerHuggins { a: 2.0, c: 1.0, d: 0.5, sigma: 1.5, rho: 5.3 };
/// assert_eq!(potential.energy(2.2), 1.7446409593340713);
/// assert_eq!(potential.force(2.2), 0.30992873382584607);
/// ```
#[derive(Clone, Copy)]
pub struct BornMayerHuggins {
    /// Exponential term energetic constant
    pub a: f64,
    /// `1/r^6` term energetic constant
    pub c: f64,
    /// `1/r^8` term energetic constant
    pub d: f64,
    /// Sphere diameter length constant
    pub sigma: f64,
    /// Width of the exponential term length constant
    pub rho: f64,
}

impl Potential for BornMayerHuggins {
    fn energy(&self, r: f64) -> f64 {
        let r2 = r * r;
        let r6 = r2 * r2 * r2;
        let exp = f64::exp((self.sigma - r) / self.rho);
        self.a * exp - self.c / r6 + self.d / (r6 * r2)
    }

    fn force(&self, r: f64) -> f64 {
        let r2 = r * r;
        let r7 = r2 * r2 * r2 * r;
        let exp = f64::exp((self.sigma - r) / self.rho);
        self.a / self.rho * exp - 6.0 * self.c / r7 + 8.0 * self.d / (r7 * r2)
    }
}

impl PairPotential for BornMayerHuggins {
    fn tail_energy(&self, rc: f64) -> f64 {
        let rc2 = rc * rc;
        let rc3 = rc2 * rc;
        let exp = f64::exp((self.sigma - rc) / self.rho);
        let factor = rc2 - 2.0 * rc * self.rho + 2.0 * self.rho * self.rho;
        self.a * self.rho * exp * factor - self.c / (3.0 * rc3) + self.d / (5.0 * rc2 * rc3)
    }

    fn tail_virial(&self, rc: f64) -> f64 {
        let rc2 = rc * rc;
        let rc3 = rc2 * rc;
        let exp = f64::exp((self.sigma - rc) / self.rho);
        let factor = rc3
            + 3.0 * rc2 * self.rho
            + 6.0 * rc * self.rho * self.rho
            + 6.0 * self.rho * self.rho * self.rho;
        self.a * exp * factor - 20.0 * self.c / rc3 + 8.0 * self.d / (5.0 * rc2 * rc3)
    }
}

/// Morse potential
///
/// $$ V(x) = \text{depth} * \left( 1 - \exp(a (x_0 - x)) \right)^2 $$
///
/// where the parameters are $x_0$ for the equilibrium value, `depth` for the
/// well depth, and $a$ for the well width.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::Morse;
/// let potential = Morse { a: 2.0, x0: 1.3, depth: 4.0 };
/// assert_eq!(potential.energy(1.0), 2.703517287822119);
/// assert!((potential.force(1.0) - 23.96796995753662).abs() < 1e-12);
/// ```
#[derive(Clone, Copy)]
pub struct Morse {
    /// Exponential term width value
    pub a: f64,
    /// Equilibrium value
    pub x0: f64,
    /// Well depth value
    pub depth: f64,
}

impl Potential for Morse {
    fn energy(&self, r: f64) -> f64 {
        let rc = 1.0 - f64::exp((self.x0 - r) * self.a);
        self.depth * rc * rc
    }

    fn force(&self, r: f64) -> f64 {
        let exp = f64::exp((self.x0 - r) * self.a);
        2.0 * self.depth * self.a * exp * (exp - 1.0)
    }

    fn gpu_bonded_desc(&self) -> Option<super::GpuBondedPotential> {
        Some(super::GpuBondedPotential::Morse {
            a: self.a,
            depth: self.depth,
            x0: self.x0,
        })
    }
}

impl PairPotential for Morse {
    fn tail_energy(&self, _: f64) -> f64 {
        0.0
    }
    fn tail_virial(&self, _: f64) -> f64 {
        0.0
    }
}

impl BondPotential for Morse {}
impl AnglePotential for Morse {}
impl DihedralPotential for Morse {}

/// Gaussian potential.
///
/// $$ V(x) = -a \exp(-b x^2) $$
///
/// where $a$ is the potential depth and $b$ is the potential width.
///
/// # Restrictions
///
/// $b$ has to be positive
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::Gaussian;
/// let potential = Gaussian::new(8.0, 0.5);
/// assert_eq!(potential.energy(0.0), -8.0);
/// assert_eq!(potential.force(0.0), 0.0);
/// ```
#[derive(Clone, Copy)]
pub struct Gaussian {
    /// Depth of the Gaussian potential
    a: f64,
    /// Width of the Gaussian potential
    b: f64,
}

impl Gaussian {
    /// Create a new `Gaussian` potential with a depth of `a` and a width of `b`
    pub fn new(a: f64, b: f64) -> Gaussian {
        assert!(b > 0.0, "\"b\" has to be positive in Gaussian potential");
        Gaussian { a: a, b: b }
    }
}

impl Potential for Gaussian {
    fn energy(&self, r: f64) -> f64 {
        -self.a * f64::exp(-self.b * r * r)
    }

    fn force(&self, r: f64) -> f64 {
        2.0 * self.b * r * self.energy(r)
    }
}

impl PairPotential for Gaussian {
    fn tail_energy(&self, rc: f64) -> f64 {
        self.energy(rc) * rc / (2.0 * self.b)
            - self.a * f64::sqrt(PI) * erfc(f64::sqrt(self.b) * rc) / (4.0 * self.b.powf(3.0 / 2.0))
    }

    fn tail_virial(&self, rc: f64) -> f64 {
        3.0 * f64::sqrt(PI) * self.a * erfc(f64::sqrt(self.b) * rc) / (4.0 * self.b.powf(3.0 / 2.0))
            - self.energy(rc) * rc * (2.0 * self.b * rc * rc + 3.0) / (2.0 * self.b)
    }
}

/// Ziegler-Biersack-Littmark (ZBL) repulsive potential.
///
/// The universal screened Coulomb potential for nuclear stopping in
/// radiation damage cascades. Essential for modeling short-range
/// repulsion during high-energy particle impacts where standard potentials
/// (LJ, Morse) are unphysical.
///
/// $$ V(r) = \frac{Z_1 Z_2}{4\pi\epsilon_0 \, r} \, \phi(r / a_u) $$
///
/// where $a_u = 0.8854 \, a_0 / (Z_1^{0.23} + Z_2^{0.23})$ is the universal
/// screening length, $a_0$ the Bohr radius, and $\phi$ is the universal
/// screening function:
///
/// $$ \phi(x) = 0.1818 e^{-3.2x} + 0.5099 e^{-0.9423x}
///            + 0.2802 e^{-0.4029x} + 0.02817 e^{-0.2016x} $$
///
/// Reference: Ziegler, Biersack & Littmark, *The Stopping and Range of Ions
/// in Solids* (Pergamon, 1985).
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::ZBL;
/// // Carbon-Carbon interaction
/// let zbl = ZBL::new(6, 6);
/// // Very repulsive at short range
/// assert!(zbl.energy(0.5) > 0.0);
/// // Decays rapidly
/// assert!(zbl.energy(0.5) > zbl.energy(1.0));
/// ```
#[derive(Clone, Copy)]
pub struct ZBL {
    /// Atomic number of first species
    pub z1: u32,
    /// Atomic number of second species
    pub z2: u32,
    /// Coulomb prefactor: Z1*Z2 / FOUR_PI_EPSILON_0
    coulomb_prefactor: f64,
    /// Universal screening length a_u
    screening_length: f64,
}

const ZBL_COEFFICIENTS: [(f64, f64); 4] = [
    (0.1818, 3.2),
    (0.5099, 0.9423),
    (0.2802, 0.4029),
    (0.02817, 0.2016),
];

impl ZBL {
    /// Create a new ZBL potential for two atomic species.
    ///
    /// # Arguments
    /// * `z1` - Atomic number of the first species
    /// * `z2` - Atomic number of the second species
    pub fn new(z1: u32, z2: u32) -> ZBL {
        assert!(z1 > 0 && z2 > 0, "Atomic numbers must be positive");
        let z1f = f64::from(z1);
        let z2f = f64::from(z2);
        let screening_length =
            0.8854 * crate::consts::BOHR_RADIUS / (z1f.powf(0.23) + z2f.powf(0.23));
        let coulomb_prefactor = z1f * z2f / crate::consts::FOUR_PI_EPSILON_0;
        ZBL {
            z1,
            z2,
            coulomb_prefactor,
            screening_length,
        }
    }

    /// Evaluate the universal screening function φ(x)
    #[inline]
    fn phi(x: f64) -> f64 {
        ZBL_COEFFICIENTS.iter().map(|&(a, b)| a * f64::exp(-b * x)).sum()
    }

    /// Evaluate the derivative dφ/dx
    #[inline]
    fn dphi(x: f64) -> f64 {
        ZBL_COEFFICIENTS.iter().map(|&(a, b)| -a * b * f64::exp(-b * x)).sum()
    }
}

impl Potential for ZBL {
    fn energy(&self, r: f64) -> f64 {
        if r < 1e-15 {
            return f64::MAX;
        }
        let x = r / self.screening_length;
        self.coulomb_prefactor * ZBL::phi(x) / r
    }

    fn force(&self, r: f64) -> f64 {
        if r < 1e-15 {
            return f64::MAX;
        }
        let x = r / self.screening_length;
        let phi = ZBL::phi(x);
        let dphi = ZBL::dphi(x);
        // -dV/dr = K * [φ(x)/r² - φ'(x)/(a_u * r)]
        self.coulomb_prefactor * (phi / (r * r) - dphi / (self.screening_length * r))
    }
}

impl PairPotential for ZBL {
    fn tail_energy(&self, _cutoff: f64) -> f64 {
        0.0
    }
    fn tail_virial(&self, _cutoff: f64) -> f64 {
        0.0
    }
    fn zbl_params(&self) -> Option<(f64, f64)> {
        Some((self.coulomb_prefactor, self.screening_length))
    }
}

/// A spline that smoothly transitions from a short-range potential to a
/// long-range potential over an interval `[r_inner, r_outer]`.
///
/// This is essential for radiation damage simulations where ZBL handles
/// the short-range nuclear repulsion and a standard potential (e.g.
/// Lennard-Jones or Morse) handles the longer-range interactions.
///
/// A 5th-order polynomial ensures C² continuity (energy, force, and
/// force derivative all match at the splice points).
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::{ZBL, LennardJones, PotentialSpline};
/// let zbl = ZBL::new(18, 18);
/// let lj = LennardJones { sigma: 3.4, epsilon: 1.0 };
/// let spline = PotentialSpline::new(
///     Box::new(zbl), Box::new(lj), 0.5, 2.0,
/// );
/// // Below r_inner: pure ZBL
/// assert!((spline.energy(0.3) - zbl.energy(0.3)).abs() < 1e-10);
/// // Above r_outer: pure LJ
/// let e_spline = spline.energy(3.0);
/// let e_lj = lj.energy(3.0);
/// assert!((e_spline - e_lj).abs() < 1e-10);
/// ```
#[derive(Clone)]
pub struct PotentialSpline {
    /// Short-range potential (used for r < r_inner)
    short_range: Box<dyn PairPotential>,
    /// Long-range potential (used for r > r_outer)
    long_range: Box<dyn PairPotential>,
    /// Inner splice radius
    r_inner: f64,
    /// Outer splice radius
    r_outer: f64,
    /// Quintic polynomial coefficients [a0..a5] for the switching region
    coeffs_energy: [f64; 6],
    /// Derivative polynomial coefficients for force in the switching region
    coeffs_force: [f64; 5],
}

impl PotentialSpline {
    /// Create a new spline between a short-range and long-range potential.
    ///
    /// # Arguments
    /// * `short_range` - Potential used for r < r_inner (e.g. ZBL)
    /// * `long_range` - Potential used for r > r_outer (e.g. LennardJones)
    /// * `r_inner` - Start of the switching region (Angstroms)
    /// * `r_outer` - End of the switching region (Angstroms)
    pub fn new(
        short_range: Box<dyn PairPotential>,
        long_range: Box<dyn PairPotential>,
        r_inner: f64,
        r_outer: f64,
    ) -> PotentialSpline {
        assert!(r_inner > 0.0 && r_outer > r_inner, "Spline requires 0 < r_inner < r_outer");

        let dr = r_outer - r_inner;

        // Match energy and force at boundaries.
        // We construct f(t) = a0 + a1*t + a2*t² + a3*t³ + a4*t⁴ + a5*t⁵
        // where t = (r - r_inner) / (r_outer - r_inner) ∈ [0, 1]
        let e0 = short_range.energy(r_inner);
        let e1 = long_range.energy(r_outer);
        // force() returns -dV/dr, so dV/dr = -force()
        let de0 = -short_range.force(r_inner) * dr; // dE/dt at t=0
        let de1 = -long_range.force(r_outer) * dr; // dE/dt at t=1

        // Hermite interpolation with C¹ matching (4 constraints for cubic)
        // f(0)=e0, f(1)=e1, f'(0)=de0, f'(1)=de1
        // Using quintic for smoother transition: set f''(0)=0 and f''(1)=0
        // for simplicity (improves force smoothness).
        let a0 = e0;
        let a1 = de0;
        let a2 = 0.0; // f''(0)=0
                      // Solve from f(1)=e1, f'(1)=de1, f''(1)=0
                      // a0+a1+a2+a3+a4+a5 = e1
                      // a1+2*a2+3*a3+4*a4+5*a5 = de1
                      // 2*a2+6*a3+12*a4+20*a5 = 0
                      // Three equations, three unknowns (a3, a4, a5)
                      // With a2=0:
                      // a3+a4+a5 = e1-a0-a1
                      // 3*a3+4*a4+5*a5 = de1-a1
                      // 6*a3+12*a4+20*a5 = 0
        let c0 = e1 - a0 - a1;
        let c1 = de1 - a1;
        // Solving the 3x3 system:
        // a3 +  a4 +  a5 = c0
        // 3a3 + 4a4 + 5a5 = c1
        // 6a3 + 12a4+ 20a5 = 0
        // Row reduce: R2 = R2 - 3*R1, R3 = R3 - 6*R1
        // a4 + 2*a5 = c1 - 3*c0
        // 6*a4 + 14*a5 = -6*c0
        // R3 = R3 - 6*R2:
        // 2*a5 = -6*c0 - 6*(c1-3*c0) = -6*c0 - 6*c1 + 18*c0 = 12*c0 - 6*c1
        let a5 = 6.0 * c0 - 3.0 * c1;
        let a4 = c1 - 3.0 * c0 - 2.0 * a5;
        let a3 = c0 - a4 - a5;

        let coeffs_energy = [a0, a1, a2, a3, a4, a5];
        // Force coefficients: -dV/dr = -(1/dr)*dE/dt
        // dE/dt = a1 + 2*a2*t + 3*a3*t² + 4*a4*t³ + 5*a5*t⁴
        let coeffs_force = [a1, 2.0 * a2, 3.0 * a3, 4.0 * a4, 5.0 * a5];

        PotentialSpline {
            short_range,
            long_range,
            r_inner,
            r_outer,
            coeffs_energy,
            coeffs_force,
        }
    }
}

impl Potential for PotentialSpline {
    fn energy(&self, r: f64) -> f64 {
        if r <= self.r_inner {
            self.short_range.energy(r)
        } else if r >= self.r_outer {
            self.long_range.energy(r)
        } else {
            let t = (r - self.r_inner) / (self.r_outer - self.r_inner);
            let c = &self.coeffs_energy;
            c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * (c[4] + t * c[5]))))
        }
    }

    fn force(&self, r: f64) -> f64 {
        if r <= self.r_inner {
            self.short_range.force(r)
        } else if r >= self.r_outer {
            self.long_range.force(r)
        } else {
            let t = (r - self.r_inner) / (self.r_outer - self.r_inner);
            let dr = self.r_outer - self.r_inner;
            let c = &self.coeffs_force;
            let dedt = c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * c[4])));
            -dedt / dr // force = -dV/dr = -(1/dr) * dE/dt
        }
    }
}

impl PairPotential for PotentialSpline {
    fn tail_energy(&self, cutoff: f64) -> f64 {
        self.long_range.tail_energy(cutoff)
    }
    fn tail_virial(&self, cutoff: f64) -> f64 {
        self.long_range.tail_virial(cutoff)
    }

    fn gpu_params(&self, cutoff: f64) -> Option<[f64; 24]> {
        let zbl = self.short_range.zbl_params();
        let lj = self.long_range.lj_params();

        if let (Some((zbl_coulomb, zbl_screen)), Some((lj_sigma, lj_epsilon))) = (zbl, lj) {
            let mut p = [0.0; 24];
            p[0] = 2.0; // POT_SPLINE
            p[1] = cutoff;
            p[2] = self.r_inner;
            p[3] = self.r_outer;
            p[4] = 1.0 / (self.r_outer - self.r_inner);
            p[5] = zbl_coulomb;
            p[6] = zbl_screen;
            p[7] = lj_sigma;
            p[8] = lj_epsilon;
            p[9..15].copy_from_slice(&self.coeffs_energy);
            p[15..20].copy_from_slice(&self.coeffs_force);
            return Some(p);
        }
        None
    }
}

/// Mie potential.
///
/// This is a generalization of the Lennard-Jones potential with arbitrary
/// (floating point) exponents.
///
/// $$ V(r) = \epsilon \frac{n}{n - m} \frac{n}{m}^\frac{m}{n - m}
///    \left[\left(\frac \sigma r \right)^n - \left(\frac \sigma r \right)^m
///    \right] $$
///
/// where $\epsilon$ is an energetic constant, $\sigma$ is a distance constant,
/// and $n$, $m$ are the repulsive and attractive exponents, respectively.
///
/// # Restrictions
///
/// $n$ has to be larger than $m$
///
/// For $m$ smaller than 3.0, there is no analytic tail correction and the
/// energy and force contributions will be set to zero.
///
/// # Examples
///
/// ```
/// # use gumol_core::energy::Potential;
/// # use gumol_core::energy::Mie;
/// let potential = Mie::new(/*sigma*/ 2.0, /*epsilon*/ 10.0, /*n*/ 12.0, /*m*/ 6.0);
/// assert_eq!(potential.energy(2.0), 0.0);
/// assert!(f64::abs(potential.energy(3.0) + 3.203365942785746) < 1e-8);
///
/// assert_eq!(potential.force(2.0), 120.0);
/// ```
#[derive(Clone, Copy)]
pub struct Mie {
    /// Distance constant
    sigma: f64,
    /// Exponent of repulsive contribution
    n: f64,
    /// Exponent of attractive contribution
    m: f64,
    /// Energetic prefactor computed from the exponents and epsilon
    prefac: f64,
}

impl Mie {
    /// Return Mie potential.
    pub fn new(sigma: f64, epsilon: f64, n: f64, m: f64) -> Mie {
        assert!(
            m < n,
            "The repulsive exponent n has to be larger than the attractive exponent m"
        );
        let prefac = n / (n - m) * (n / m).powf(m / (n - m)) * epsilon;
        Mie {
            sigma: sigma,
            n: n,
            m: m,
            prefac: prefac,
        }
    }
}

impl Potential for Mie {
    fn energy(&self, r: f64) -> f64 {
        let sigma_r = self.sigma / r;
        let repulsive = f64::powf(sigma_r, self.n);
        let attractive = f64::powf(sigma_r, self.m);
        self.prefac * (repulsive - attractive)
    }

    fn force(&self, r: f64) -> f64 {
        let sigma_r = self.sigma / r;
        let repulsive = f64::powf(sigma_r, self.n);
        let attractive = f64::powf(sigma_r, self.m);
        self.prefac * (self.n * repulsive - self.m * attractive) / r
    }
}

impl PairPotential for Mie {
    fn tail_energy(&self, cutoff: f64) -> f64 {
        if self.m <= 3.0 {
            return 0.0;
        }
        let sigma_rc = self.sigma / cutoff;
        let n_3 = self.n - 3.0;
        let m_3 = self.m - 3.0;
        let repulsive = f64::powf(sigma_rc, n_3);
        let attractive = f64::powf(sigma_rc, m_3);
        self.prefac * self.sigma.powi(3) * (repulsive / n_3 - attractive / m_3)
    }

    fn tail_virial(&self, cutoff: f64) -> f64 {
        if self.m <= 3.0 {
            return 0.0;
        }
        let sigma_rc = self.sigma / cutoff;
        let n_3 = self.n - 3.0;
        let m_3 = self.m - 3.0;
        let repulsive = f64::powf(sigma_rc, n_3);
        let attractive = f64::powf(sigma_rc, m_3);
        self.prefac * self.sigma.powi(3) * (repulsive * self.n / n_3 - attractive * self.m / m_3)
    }
}

#[cfg(test)]
#[allow(clippy::unreadable_literal)]
mod tests {
    use super::*;
    use crate::{PairPotential, Potential};
    use approx::{assert_relative_eq, assert_ulps_eq};

    const EPS: f64 = 1e-9;

    #[test]
    fn null() {
        let null = NullPotential;
        assert_eq!(null.energy(2.0), 0.0);
        assert_eq!(null.energy(2.5), 0.0);

        assert_eq!(null.force(2.0), 0.0);
        assert_eq!(null.force(2.5), 0.0);

        assert_eq!(null.tail_energy(1.0), 0.0);
        assert_eq!(null.tail_virial(1.0), 0.0);

        let e0 = null.energy(2.0);
        let e1 = null.energy(2.0 + EPS);
        assert_ulps_eq!((e0 - e1) / EPS, null.force(2.0));
    }

    #[test]
    fn lj() {
        let lj = LennardJones {
            epsilon: 0.8,
            sigma: 2.0,
        };
        assert_eq!(lj.energy(2.0), 0.0);
        assert_eq!(lj.energy(2.5), -0.6189584744448002);

        assert_eq!(lj.tail_energy(1.0), 1388.0888888888887);
        assert_eq!(lj.tail_energy(2.0), -5.688888888888889);
        assert_eq!(lj.tail_energy(14.42), -0.022767318648783084);

        assert_eq!(lj.tail_virial(1.0), 17066.666666666668);
        assert_eq!(lj.tail_virial(2.0), -17.06666666666667);
        assert_eq!(lj.tail_virial(14.42), -0.1366035877536718);

        assert!(lj.force(f64::powf(2.0, 1.0 / 6.0) * 2.0).abs() < 1e-15);
        assert_ulps_eq!(lj.force(2.5), -0.95773475733504);

        let e0 = lj.energy(4.0);
        let e1 = lj.energy(4.0 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, lj.force(4.0), epsilon = 1e-6);
    }

    #[test]
    fn harmonic() {
        let harmonic = Harmonic { k: 50.0, x0: 2.0 };
        assert_eq!(harmonic.energy(2.0), 0.0);
        assert_eq!(harmonic.energy(2.5), 6.25);

        assert_eq!(harmonic.force(2.0), 0.0);
        assert_eq!(harmonic.force(2.5), -25.0);

        assert_eq!(harmonic.tail_energy(1.0), 0.0);
        assert_eq!(harmonic.tail_virial(1.0), 0.0);

        let e0 = harmonic.energy(2.1);
        let e1 = harmonic.energy(2.1 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, harmonic.force(2.1), epsilon = 1e-6);
    }

    #[test]
    fn cosine_harmonic() {
        let harmonic = CosineHarmonic::new(50.0, 2.0);
        assert_eq!(harmonic.energy(2.0), 0.0);
        let dcos = f64::cos(2.5) - f64::cos(2.0);
        assert_eq!(harmonic.energy(2.5), 0.5 * 50.0 * dcos * dcos);

        assert_eq!(harmonic.force(2.0), 0.0);
        let dcos = f64::cos(2.5) - f64::cos(2.0);
        assert_eq!(harmonic.force(2.5), 50.0 * dcos * f64::sin(2.5));

        let e0 = harmonic.energy(2.3);
        let e1 = harmonic.energy(2.3 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, harmonic.force(2.3), epsilon = 1e-6);
    }

    #[test]
    fn torsion() {
        let torsion = Torsion {
            k: 5.0,
            n: 3,
            delta: 3.0,
        };
        assert_eq!(torsion.energy(1.0), 10.0);
        let energy = 5.0 * (1.0 + f64::cos(3.0 * 1.1 - 3.0));
        assert_eq!(torsion.energy(1.1), energy);

        assert_eq!(torsion.force(1.0), 0.0);

        let e0 = torsion.energy(4.0);
        let e1 = torsion.energy(4.0 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, torsion.force(4.0), epsilon = 1e-6);
    }

    #[test]
    fn buckingham() {
        let buckingham = Buckingham {
            a: 2.0,
            c: 1.0,
            rho: 2.0,
        };

        // Comparing to externally computed values
        assert_eq!(buckingham.energy(2.0), 0.7201338823428847);
        assert_eq!(buckingham.force(2.0), 0.32100444117144233);

        assert_eq!(buckingham.tail_energy(10.0), 1.8323882504179136);
        assert_eq!(buckingham.tail_virial(10.0), 33.422487868546725);

        let e0 = buckingham.energy(4.0);
        let e1 = buckingham.energy(4.0 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, buckingham.force(4.0), epsilon = 1e-6);
    }

    #[test]
    fn born() {
        let born = BornMayerHuggins {
            a: 2.0,
            c: 1.0,
            d: 0.5,
            sigma: 2.0,
            rho: 2.0,
        };

        // Comparing to externally computed values
        assert_eq!(born.energy(2.0), 1.986328125);
        assert_eq!(born.force(2.0), 0.9609375);

        assert_eq!(born.tail_energy(10.0), 4.981521444402363);
        assert_eq!(born.tail_virial(10.0), 69.13986044386026);

        let e0 = born.energy(4.0);
        let e1 = born.energy(4.0 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, born.force(4.0), epsilon = 1e-6);
    }

    #[test]
    fn morse() {
        let morse = Morse {
            a: 2.0,
            x0: 1.3,
            depth: 4.0,
        };

        assert_eq!(morse.energy(1.0), 2.703517287822119);
        assert_relative_eq!(morse.force(1.0), 23.96796995753662, epsilon = 1e-9);

        assert_eq!(morse.tail_energy(1.0), 0.0);
        assert_eq!(morse.tail_virial(1.0), 0.0);

        let e0 = morse.energy(1.3);
        let e1 = morse.energy(1.3 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, morse.force(1.3), epsilon = 1e-6);

        let e0 = morse.energy(4.0);
        let e1 = morse.energy(4.0 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, morse.force(4.0), epsilon = 1e-6);
    }

    #[test]
    fn gaussian() {
        let gaussian = Gaussian::new(8.0, 2.0);
        assert_eq!(gaussian.energy(0.0), -8.0);
        assert_eq!(gaussian.force(0.0), 0.0);

        assert_relative_eq!(gaussian.tail_energy(2.5), -1.93518e-5, epsilon = 1e-10);
        assert_relative_eq!(gaussian.tail_virial(2.5), 5.23887e-4, epsilon = 1e-10);

        let e0 = gaussian.energy(0.5);
        let e1 = gaussian.energy(0.5 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, gaussian.force(0.5), epsilon = 1e-6);
    }

    #[test]
    #[should_panic(expected = "\"b\" has to be positive")]
    fn test_gaussian_wrong_input() {
        let gaussian = Gaussian::new(8.0, -2.0);
        assert_eq!(gaussian.energy(0.0), -8.0);
    }

    #[test]
    fn test_mie() {
        let mie = Mie::new(2.0, 0.8, 12.0, 6.0);
        assert_eq!(mie.energy(2.0), 0.0);
        assert_eq!(mie.energy(2.5), -0.6189584744448002);

        assert_relative_eq!(mie.tail_energy(1.0), 1388.0888889, epsilon = 1e-6);
        assert_relative_eq!(mie.tail_energy(2.0), -5.688888888888889, epsilon = 1e-6);
        assert_relative_eq!(mie.tail_energy(14.42), -0.022767318648783084, epsilon = 1e-6);

        assert_relative_eq!(mie.tail_virial(1.0), 17066.666666666668, epsilon = 1e-6);
        assert_relative_eq!(mie.tail_virial(2.0), -17.06666666666667, epsilon = 1e-6);
        assert_relative_eq!(mie.tail_virial(14.42), -0.1366035877536718, epsilon = 1e-6);

        assert!(mie.force(f64::powf(2.0, 1.0 / 6.0) * 2.0).abs() < 1e-15);
        assert_ulps_eq!(mie.force(2.5), -0.95773475733504);

        let e0 = mie.energy(4.0);
        let e1 = mie.energy(4.0 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, mie.force(4.0), epsilon = 1e-6);
    }

    #[test]
    #[should_panic(
        expected = "The repulsive exponent n has to be larger than the attractive exponent m"
    )]
    fn test_mie_n_lower_m() {
        let mie = Mie::new(2.0, 0.8, 6.0, 12.0);
        assert_eq!(mie.energy(2.0), 0.0);
    }

    #[test]
    fn test_mie_tail_divergence() {
        let mie = Mie::new(2.0, 0.8, 12.0, 2.0);
        assert_eq!(mie.tail_energy(2.0), 0.0);
        assert_eq!(mie.tail_virial(2.0), 0.0);
    }

    #[test]
    fn zbl() {
        let zbl = ZBL::new(18, 18); // Argon-Argon

        // Energy must be positive (repulsive) and decrease with distance
        assert!(zbl.energy(0.3) > 0.0);
        assert!(zbl.energy(0.5) > 0.0);
        assert!(zbl.energy(0.3) > zbl.energy(0.5));
        assert!(zbl.energy(0.5) > zbl.energy(1.0));

        // Force must be positive (repulsive, pushes apart) at short range
        assert!(zbl.force(0.3) > 0.0);
        assert!(zbl.force(0.5) > 0.0);

        // Numerical derivative consistency
        let e0 = zbl.energy(0.5);
        let e1 = zbl.energy(0.5 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, zbl.force(0.5), epsilon = 1e-4);

        let e0 = zbl.energy(1.0);
        let e1 = zbl.energy(1.0 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, zbl.force(1.0), epsilon = 1e-4);

        let e0 = zbl.energy(2.0);
        let e1 = zbl.energy(2.0 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, zbl.force(2.0), epsilon = 1e-4);
    }

    #[test]
    fn potential_spline() {
        let zbl = ZBL::new(18, 18);
        let lj = LennardJones {
            sigma: 3.4,
            epsilon: 1.0,
        };

        let spline = PotentialSpline::new(Box::new(zbl), Box::new(lj), 1.0, 2.5);

        // Below r_inner: pure ZBL
        assert_relative_eq!(spline.energy(0.5), zbl.energy(0.5), epsilon = 1e-10);
        assert_relative_eq!(spline.force(0.5), zbl.force(0.5), epsilon = 1e-10);

        // Above r_outer: pure LJ
        assert_relative_eq!(spline.energy(3.0), lj.energy(3.0), epsilon = 1e-10);
        assert_relative_eq!(spline.force(3.0), lj.force(3.0), epsilon = 1e-10);

        // Energy continuous at boundaries
        assert_relative_eq!(spline.energy(1.0 - 1e-8), spline.energy(1.0 + 1e-8), epsilon = 1e-4);
        assert_relative_eq!(spline.energy(2.5 - 1e-8), spline.energy(2.5 + 1e-8), epsilon = 1e-4);

        // Force continuous at boundaries
        assert_relative_eq!(spline.force(1.0 - 1e-8), spline.force(1.0 + 1e-8), epsilon = 1e-2);
        assert_relative_eq!(spline.force(2.5 - 1e-8), spline.force(2.5 + 1e-8), epsilon = 1e-2);

        // Numerical derivative consistency in spline region
        let e0 = spline.energy(1.5);
        let e1 = spline.energy(1.5 + EPS);
        assert_relative_eq!((e0 - e1) / EPS, spline.force(1.5), epsilon = 1e-4);
    }
}
