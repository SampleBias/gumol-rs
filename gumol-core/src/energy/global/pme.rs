// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Smooth Particle-Mesh Ewald (SPME) electrostatics.
//!
//! Classical [`Ewald`][crate::energy::Ewald] summation evaluates the
//! reciprocal-space part of the electrostatic energy as an explicit
//! `O(N · k³)` sum over reciprocal-lattice vectors. For large charged systems
//! this reciprocal sum is the scaling wall, since the real-space part is
//! already reduced to `O(N)` with neighbor lists.
//!
//! This module implements the Smooth Particle-Mesh Ewald method of Essmann
//! *et al.* (1995), which replaces the reciprocal sum with a particle–mesh
//! pipeline of overall `O(N log N)` cost:
//!
//! 1. **Charge assignment** — every point charge is spread onto a regular grid
//!    using cardinal B-splines of order `n` (the interpolation order).
//! 2. **Forward FFT** of the charge grid.
//! 3. **Convolution** with the reciprocal-space *influence function*
//!    `B(m) · exp(-k²/4α²) / k²`, where `B(m)` is the B-spline structure factor
//!    correction.
//! 4. **Inverse FFT** to obtain the reciprocal potential on the grid, then a
//!    B-spline gather to accumulate forces.
//!
//! The real-space and self-energy contributions are *identical* to those of
//! classical Ewald (same `erfc` splitting with parameter `alpha`), so they are
//! delegated to an internal [`Ewald`] instance. Only the reciprocal space is
//! replaced by the mesh pipeline. As a result, PME energies and forces
//! converge to the Ewald reference as the grid is refined and the
//! interpolation order is increased.
//!
//! # Accuracy trade-offs
//!
//! Two knobs control reciprocal-space accuracy:
//!
//! - **Grid spacing** (`spacing`, in Å): the grid dimension along each cell
//!   vector is `ceil(length / spacing)`, rounded up to an FFT-friendly size.
//!   Finer grids reduce the interpolation error. A spacing around `1.0` Å is a
//!   typical starting point; `≤ 0.5` Å reproduces Ewald to ~`1e-4` relative.
//! - **Interpolation order** (`order`, the B-spline order `n`): higher order
//!   gives smoother interpolation and smaller error at fixed grid spacing, at
//!   the cost of `n³` grid points touched per charge. Order `4` (cubic) is the
//!   common default; `6` or `8` are used when higher accuracy is required.
//!
//! # Non-goals (for this implementation)
//!
//! GPU PME, anisotropic (non-diagonal) reciprocal decompositions, and
//! polarizable models are out of scope. The molecular virial defaults to the
//! atomic virial.

use std::f64::consts::PI;
use std::sync::{Arc, Mutex, MutexGuard, RwLock, RwLockReadGuard, RwLockWriteGuard};

use rayon::prelude::*;
use rustfft::num_complex::Complex as FftComplex;
use rustfft::{Fft, FftPlanner};

use log::info;
use log_once::warn_once;

use crate::consts::FOUR_PI_EPSILON_0;
use crate::{CellShape, Configuration, UnitCell};
use crate::{Matrix3, PairRestriction, Vector3D};

use super::ewald::Ewald;
use super::{CoulombicPotential, GlobalCache, GlobalPotential};

type C64 = FftComplex<f64>;

/// Evaluate the cardinal B-splines of the given `order` and their derivatives
/// at the shifted points `frac`, `frac + 1`, …, `frac + order - 1`.
///
/// `frac` must lie in `[0, 1)`. Returns `(values, derivatives)` where
/// `values[t] = M_order(frac + t)` is the interpolation weight for the grid
/// point `floor(u) - t` (with `u` the scaled fractional coordinate), and
/// `derivatives[t] = M_order'(frac + t)` is the derivative with respect to
/// `u`.
///
/// The recursion used is the standard one:
/// `M_1(x) = 1` on `[0, 1)` and
/// `M_k(x) = x/(k-1) · M_{k-1}(x) + (k-x)/(k-1) · M_{k-1}(x-1)`,
/// with `M_k'(x) = M_{k-1}(x) - M_{k-1}(x-1)`.
fn bspline(frac: f64, order: usize) -> (Vec<f64>, Vec<f64>) {
    let mut values = vec![0.0; order];
    let mut derivatives = vec![0.0; order];
    bspline_into(frac, &mut values, &mut derivatives);
    (values, derivatives)
}

fn bspline_into(frac: f64, values: &mut [f64], derivatives: &mut [f64]) {
    let order = values.len();
    values.fill(0.0);
    values[0] = 1.0;
    for k in 2..order {
        for t in (0..order).rev() {
            let x = frac + t as f64;
            let left = if t > 0 { values[t - 1] } else { 0.0 };
            values[t] = (x * values[t] + (k as f64 - x) * left) / (k - 1) as f64;
        }
    }
    for t in 0..order {
        derivatives[t] = values[t] - if t > 0 { values[t - 1] } else { 0.0 };
    }
    for t in (0..order).rev() {
        let x = frac + t as f64;
        let left = if t > 0 { values[t - 1] } else { 0.0 };
        values[t] = (x * values[t] + (order as f64 - x) * left) / (order - 1) as f64;
    }
}

/// Compute the per-dimension B-spline modulus array `|b(m)|²` for a grid of
/// size `grid` and the given interpolation `order`.
///
/// This is the `1 / |Σ_k M_order(k) exp(2πi m k / K)|²` factor that corrects
/// for the smoothing introduced by B-spline charge assignment.
fn bspline_moduli(order: usize, grid: usize) -> Vec<f64> {
    // M_order at the integer points 0, 1, …, order - 1 (evaluated with a zero
    // fractional part). Only these are non-zero.
    let (integer_values, _) = bspline(0.0, order);

    let mut moduli = vec![0.0; grid];
    for m in 0..grid {
        let mut real = 0.0;
        let mut imag = 0.0;
        for (k, &value) in integer_values.iter().enumerate() {
            let arg = 2.0 * PI * (m as f64) * (k as f64) / (grid as f64);
            real += value * f64::cos(arg);
            imag += value * f64::sin(arg);
        }
        let denom = real * real + imag * imag;
        moduli[m] = denom;
    }

    // For even orders the denominator vanishes at isolated frequencies; patch
    // those points by averaging their neighbors (standard SPME fix-up).
    let eps = 1e-7 * moduli.iter().copied().fold(0.0, f64::max);
    for m in 0..grid {
        if moduli[m] <= eps {
            let prev = moduli[(m + grid - 1) % grid];
            let next = moduli[(m + 1) % grid];
            moduli[m] = 0.5 * (prev + next);
        }
    }

    // Invert to obtain |b(m)|².
    for value in &mut moduli {
        *value = 1.0 / *value;
    }
    moduli
}

/// Round `n` up to the next integer whose only prime factors are 2, 3, 5 and 7
/// (fast FFT sizes), keeping it even.
fn next_fft_size(n: usize) -> usize {
    let mut candidate = if n < 4 { 4 } else { n };
    if candidate % 2 != 0 {
        candidate += 1;
    }
    loop {
        let mut remainder = candidate;
        for factor in [2, 3, 5, 7] {
            while remainder % factor == 0 {
                remainder /= factor;
            }
        }
        if remainder == 1 {
            return candidate;
        }
        candidate += 2;
    }
}

/// Cached FFT plans for the three grid dimensions (forward and inverse).
///
/// Axis 2 uses half-length complex FFTs paired with precomputed twiddle factors
/// to perform exact real-to-complex (R2C) and complex-to-real (C2R) transforms
/// on even-length real grids, halving memory and axis-0/axis-1 FFT work.
#[derive(Clone)]
struct Plans {
    forward: [Arc<dyn Fft<f64>>; 2],
    inverse: [Arc<dyn Fft<f64>>; 2],
    forward_half2: Arc<dyn Fft<f64>>,
    inverse_half2: Arc<dyn Fft<f64>>,
    twiddle_fwd: Vec<C64>,
    twiddle_inv: Vec<C64>,
}

impl Plans {
    fn new(grid: [usize; 3]) -> Plans {
        assert!(
            grid[2] >= 4 && grid[2].is_multiple_of(2),
            "PME R2C grid axis 2 must be even and >= 4"
        );
        let half = grid[2] / 2;
        let mut planner = FftPlanner::new();
        let forward = [
            planner.plan_fft_forward(grid[0]),
            planner.plan_fft_forward(grid[1]),
        ];
        let inverse = [
            planner.plan_fft_inverse(grid[0]),
            planner.plan_fft_inverse(grid[1]),
        ];
        let forward_half2 = planner.plan_fft_forward(half);
        let inverse_half2 = planner.plan_fft_inverse(half);
        let mut twiddle_fwd = Vec::with_capacity(half);
        let mut twiddle_inv = Vec::with_capacity(half);
        for k in 0..half {
            let angle = 2.0 * PI * (k as f64) / (grid[2] as f64);
            let (s, c) = angle.sin_cos();
            twiddle_fwd.push(C64::new(c, -s));
            twiddle_inv.push(C64::new(c, s));
        }
        Plans {
            forward,
            inverse,
            forward_half2,
            inverse_half2,
            twiddle_fwd,
            twiddle_inv,
        }
    }
}

/// Real-space grid and Hermitian-half complex spectrum for 3D R2C/C2R PME FFTs.
struct Grid {
    real: Vec<f64>,
    spec: Vec<C64>,
    transpose: Vec<C64>,
    dims: [usize; 3],
}

impl Grid {
    fn zeros(dims: [usize; 3]) -> Grid {
        let k2_c = if dims[2] == 0 { 0 } else { dims[2] / 2 + 1 };
        Grid {
            real: vec![0.0; dims[0] * dims[1] * dims[2]],
            spec: vec![C64::new(0.0, 0.0); dims[0] * dims[1] * k2_c],
            transpose: Vec::new(),
            dims,
        }
    }

    /// Forward 3D real-to-complex FFT: `self.real` -> `self.spec` (`[k0, k1, k2/2 + 1]`).
    fn forward_r2c(&mut self, plans: &Plans) {
        let [k0, k1, k2] = self.dims;
        let half = k2 / 2;
        let k2_c = half + 1;
        let scratch_half = plans.forward_half2.get_inplace_scratch_len();
        let scratch_1 = plans.forward[1].get_inplace_scratch_len();
        let scratch_0 = plans.forward[0].get_inplace_scratch_len();

        // Axis 2: exact R2C via length-(k2/2) complex FFT per real row.
        let twiddle = &plans.twiddle_fwd;
        self.real
            .par_chunks_exact(k2)
            .zip(self.spec.par_chunks_exact_mut(k2_c))
            .for_each_init(
                || (vec![C64::new(0.0, 0.0); half], vec![C64::new(0.0, 0.0); scratch_half]),
                |(buf, scratch), (row, out)| {
                    for j in 0..half {
                        buf[j] = C64::new(row[2 * j], row[2 * j + 1]);
                    }
                    plans.forward_half2.process_with_scratch(buf, scratch);
                    out[0] = C64::new(buf[0].re + buf[0].im, 0.0);
                    out[half] = C64::new(buf[0].re - buf[0].im, 0.0);
                    for k in 1..half {
                        let z_k = buf[k];
                        let z_conj = buf[half - k].conj();
                        let even = 0.5 * (z_k + z_conj);
                        let diff = z_k - z_conj;
                        let odd = C64::new(0.5 * diff.im, -0.5 * diff.re);
                        out[k] = even + twiddle[k] * odd;
                    }
                },
            );

        // Axis 1: complex FFT over k1 for each of the k2_c columns within disjoint i0 slabs.
        let slab_c = k1 * k2_c;
        self.spec.par_chunks_exact_mut(slab_c).for_each_init(
            || (vec![C64::new(0.0, 0.0); k1], vec![C64::new(0.0, 0.0); scratch_1]),
            |(line, scratch), slab| {
                for i2 in 0..k2_c {
                    for j in 0..k1 {
                        line[j] = slab[j * k2_c + i2];
                    }
                    plans.forward[1].process_with_scratch(line, scratch);
                    for j in 0..k1 {
                        slab[j * k2_c + i2] = line[j];
                    }
                }
            },
        );

        // Axis 0: transpose into contiguous length-k0 rows, transform, scatter back.
        self.transpose.resize(k0 * slab_c, C64::new(0.0, 0.0));
        {
            let src = &self.spec;
            self.transpose.par_chunks_exact_mut(k0).enumerate().for_each_init(
                || vec![C64::new(0.0, 0.0); scratch_0],
                |scratch, (offset, line)| {
                    for j in 0..k0 {
                        line[j] = src[offset + j * slab_c];
                    }
                    plans.forward[0].process_with_scratch(line, scratch);
                },
            );
        }
        let trans = &self.transpose;
        self.spec.par_chunks_exact_mut(slab_c).enumerate().for_each(|(j, slab)| {
            for offset in 0..slab_c {
                slab[offset] = trans[offset * k0 + j];
            }
        });
    }

    /// Inverse unnormalized 3D complex-to-real FFT: `self.spec` -> `self.real`.
    fn inverse_c2r(&mut self, plans: &Plans) {
        let [k0, k1, k2] = self.dims;
        let half = k2 / 2;
        let k2_c = half + 1;
        let slab_c = k1 * k2_c;
        let scratch_half = plans.inverse_half2.get_inplace_scratch_len();
        let scratch_1 = plans.inverse[1].get_inplace_scratch_len();
        let scratch_0 = plans.inverse[0].get_inplace_scratch_len();

        // Axis 0 inverse C2C on the half-spectrum.
        self.transpose.resize(k0 * slab_c, C64::new(0.0, 0.0));
        {
            let src = &self.spec;
            self.transpose.par_chunks_exact_mut(k0).enumerate().for_each_init(
                || vec![C64::new(0.0, 0.0); scratch_0],
                |scratch, (offset, line)| {
                    for j in 0..k0 {
                        line[j] = src[offset + j * slab_c];
                    }
                    plans.inverse[0].process_with_scratch(line, scratch);
                },
            );
        }
        let trans = &self.transpose;
        self.spec.par_chunks_exact_mut(slab_c).enumerate().for_each(|(j, slab)| {
            for offset in 0..slab_c {
                slab[offset] = trans[offset * k0 + j];
            }
        });

        // Axis 1 inverse C2C within disjoint i0 slabs.
        self.spec.par_chunks_exact_mut(slab_c).for_each_init(
            || (vec![C64::new(0.0, 0.0); k1], vec![C64::new(0.0, 0.0); scratch_1]),
            |(line, scratch), slab| {
                for i2 in 0..k2_c {
                    for j in 0..k1 {
                        line[j] = slab[j * k2_c + i2];
                    }
                    plans.inverse[1].process_with_scratch(line, scratch);
                    for j in 0..k1 {
                        slab[j * k2_c + i2] = line[j];
                    }
                }
            },
        );

        // Axis 2 inverse C2R via length-(k2/2) complex inverse FFT.
        let twiddle = &plans.twiddle_inv;
        self.spec
            .par_chunks_exact(k2_c)
            .zip(self.real.par_chunks_exact_mut(k2))
            .for_each_init(
                || (vec![C64::new(0.0, 0.0); half], vec![C64::new(0.0, 0.0); scratch_half]),
                |(buf, scratch), (row, out)| {
                    buf[0] = C64::new(row[0].re + row[half].re, row[0].re - row[half].re);
                    for k in 1..half {
                        let x_k = row[k];
                        let x_conj = row[half - k].conj();
                        let even = x_k + x_conj;
                        let odd = (x_k - x_conj) * twiddle[k];
                        buf[k] = even + C64::new(-odd.im, odd.re);
                    }
                    plans.inverse_half2.process_with_scratch(buf, scratch);
                    for j in 0..half {
                        out[2 * j] = buf[j].re;
                        out[2 * j + 1] = buf[j].im;
                    }
                },
            );
    }
}

enum SplineAxis {
    Small([f64; 8], usize),
    Large(Vec<f64>),
}

impl SplineAxis {
    fn new(order: usize) -> Self {
        if order <= 8 {
            Self::Small([0.0; 8], order)
        } else {
            Self::Large(vec![0.0; order])
        }
    }

    #[inline]
    fn as_slice(&self) -> &[f64] {
        match self {
            Self::Small(arr, len) => &arr[..*len],
            Self::Large(vec) => vec.as_slice(),
        }
    }

    #[inline]
    fn as_mut_slice(&mut self) -> &mut [f64] {
        match self {
            Self::Small(arr, len) => &mut arr[..*len],
            Self::Large(vec) => vec.as_mut_slice(),
        }
    }
}

struct AtomSpline {
    base: [isize; 3],
    weights: [SplineAxis; 3],
    derivatives: [SplineAxis; 3],
}
impl AtomSpline {
    fn new(order: usize) -> Self {
        Self {
            base: [0; 3],
            weights: std::array::from_fn(|_| SplineAxis::new(order)),
            derivatives: std::array::from_fn(|_| SplineAxis::new(order)),
        }
    }
    fn update(&mut self, fractional: Vector3D, grid: [usize; 3]) {
        for axis in 0..3 {
            let scaled = fractional[axis] * grid[axis] as f64;
            self.base[axis] = scaled.floor() as isize;
            bspline_into(
                scaled - scaled.floor(),
                self.weights[axis].as_mut_slice(),
                self.derivatives[axis].as_mut_slice(),
            );
        }
    }
}

struct MeshWorkspace {
    cell: Option<UnitCell>,
    positions: Vec<Vector3D>,
    charges: Vec<f64>,
    grid: Grid,
    plane_hits: Vec<Vec<(usize, usize)>>,
    stencils: Vec<AtomSpline>,
    forces: Vec<Vector3D>,
    force_valid: bool,
    virial_valid: bool,
    energy: f64,
    virial: Matrix3,
}
impl MeshWorkspace {
    fn new() -> Self {
        Self {
            cell: None,
            positions: Vec::new(),
            charges: Vec::new(),
            grid: Grid::zeros([0; 3]),
            plane_hits: Vec::new(),
            stencils: Vec::new(),
            forces: Vec::new(),
            force_valid: false,
            virial_valid: false,
            energy: 0.0,
            virial: Matrix3::zero(),
        }
    }
}

/// Smooth Particle-Mesh Ewald solver for coulombic interactions.
///
/// See the [module documentation][self] for the algorithm and accuracy
/// trade-offs. Use [`SharedPme`] to obtain a thread-safe
/// [`CoulombicPotential`] that can be handed to
/// [`System::set_coulomb_potential`][crate::sys::System::set_coulomb_potential].
///
/// # Examples
///
/// ```
/// # use gumol_core::sys::{Particle, Molecule, UnitCell, System};
/// # use gumol_core::energy::{Pme, SharedPme};
/// # use gumol_core::types::Vector3D;
/// let pme = SharedPme::new(
///     // real-space cutoff, grid spacing (Å), B-spline order, alpha
///     Pme::new(8.0, 1.0, 6, None)
/// );
///
/// let mut system = System::with_cell(UnitCell::cubic(30.0));
///
/// let mut na = Particle::new("Na");
/// na.charge = 1.0;
/// na.position = Vector3D::new(0.0, 0.0, 0.0);
///
/// let mut cl = Particle::new("Cl");
/// cl.charge = -1.0;
/// cl.position = Vector3D::new(2.0, 0.0, 0.0);
///
/// system.add_molecule(Molecule::new(na));
/// system.add_molecule(Molecule::new(cl));
///
/// system.set_coulomb_potential(Box::new(pme));
/// println!("energy is {}", system.potential_energy());
/// ```
#[derive(Clone)]
pub struct Pme {
    /// Real-space and self-energy are handled by classical Ewald with the same
    /// `alpha` splitting; only the reciprocal space is replaced by the mesh.
    ewald: Ewald,
    /// B-spline interpolation order `n`.
    order: usize,
    /// Target reciprocal-grid spacing in Å; the grid is derived from the cell.
    spacing: f64,
    /// Grid dimensions along the three cell vectors.
    grid: [usize; 3],
    /// Per-dimension B-spline moduli `|b(m)|²`, one vector per axis.
    moduli: [Vec<f64>; 3],
    /// Cached FFT plans (recomputed when the grid changes).
    plans: Option<Plans>,
    /// Guard for cache invalidation of grid-dependent quantities.
    previous_cell: Option<UnitCell>,
    /// Half-spectrum influence coefficients `(prefactor, k, virial_factor, multiplicity)`.
    influences: Vec<(f64, Vector3D, f64, f64)>,
    /// Cloned solvers can share scratch safely: keys include exact coordinates,
    /// charges, cell and grid dimensions, not just the simulation step number.
    workspace: Arc<Mutex<MeshWorkspace>>,
}

impl Pme {
    /// Create a PME solver.
    ///
    /// - `cutoff`: real-space cutoff radius (Å), as in [`Ewald`].
    /// - `spacing`: target reciprocal-grid spacing (Å). The grid dimension
    ///   along each cell vector is `ceil(length / spacing)`, rounded up to an
    ///   FFT-friendly size.
    /// - `order`: B-spline interpolation order `n` (must be `≥ 2`; even orders
    ///   such as 4, 6, 8 are recommended).
    /// - `alpha`: Ewald splitting parameter. If `None`, defaults to
    ///   `π / cutoff` (the same default as [`Ewald`]).
    ///
    /// # Panics
    ///
    /// Panics if `cutoff` or `spacing` is not strictly positive, if `alpha` is
    /// negative, or if `order < 2`.
    pub fn new<I: Into<Option<f64>>>(cutoff: f64, spacing: f64, order: usize, alpha: I) -> Pme {
        assert!(spacing > 0.0, "the PME grid spacing must be positive");
        assert!(order >= 2, "the PME interpolation order must be at least 2");
        if !order.is_multiple_of(2) {
            warn_once!("PME interpolation order is usually even; odd orders are unusual");
        }

        // `Ewald::new` validates cutoff/alpha and applies the `π / cutoff`
        // default for alpha. The `kmax` argument is unused because we never
        // touch the Ewald reciprocal path, so a placeholder of 1 is fine.
        let ewald = Ewald::new(cutoff, 1, alpha);

        Pme {
            ewald,
            order,
            spacing,
            grid: [0, 0, 0],
            moduli: [Vec::new(), Vec::new(), Vec::new()],
            plans: None,
            previous_cell: None,
            influences: Vec::new(),
            workspace: Arc::new(Mutex::new(MeshWorkspace::new())),
        }
    }

    /// Set the pair restriction scheme for real-space interactions.
    pub fn set_restriction(&mut self, restriction: PairRestriction) {
        self.ewald.set_restriction(restriction);
    }

    /// Replace the per-pair Coulomb scales used by the real-space Ewald term.
    ///
    /// See [`Ewald::set_coulomb_pair_scales`]. PME reciprocal space is unchanged;
    /// the real-space term carries the 1–4 correction.
    pub fn set_coulomb_pair_scales(
        &mut self,
        scales: std::collections::HashMap<(usize, usize), f64>,
    ) {
        self.ewald.set_coulomb_pair_scales(scales);
    }

    /// The Ewald splitting parameter `alpha`.
    #[inline]
    fn alpha(&self) -> f64 {
        self.ewald.alpha
    }

    /// The real-space cutoff radius.
    #[inline]
    fn cutoff(&self) -> f64 {
        self.ewald.rc
    }

    /// (Re)compute grid dimensions, B-spline moduli and FFT plans for `cell`.
    fn prepare(&mut self, cell: &UnitCell) {
        if let Some(ref previous) = self.previous_cell {
            if cell == previous && self.plans.is_some() {
                return;
            }
        }

        assert!(
            cell.shape() != CellShape::Infinite,
            "PME is not defined with infinite unit cell"
        );

        let lengths = cell.lengths();
        let mut grid = [0usize; 3];
        for dim in 0..3 {
            let target = f64::ceil(lengths[dim] / self.spacing) as usize;
            grid[dim] = next_fft_size(usize::max(target, self.order));
        }

        if grid != self.grid || self.plans.is_none() {
            self.moduli = [
                bspline_moduli(self.order, grid[0]),
                bspline_moduli(self.order, grid[1]),
                bspline_moduli(self.order, grid[2]),
            ];
            self.plans = Some(Plans::new(grid));
            self.grid = grid;
            info!(
                "PME grid set to {}x{}x{} (order {}, spacing target {} Å)",
                grid[0], grid[1], grid[2], self.order, self.spacing
            );
        }

        let half_min_length = lengths.min() / 2.0;
        if self.cutoff() > half_min_length {
            warn_once!(
                "The PME cutoff is too high for this unit cell, energy and forces might be wrong."
            );
        }

        let half = grid[2] / 2;
        let k2_c = half + 1;
        let slab_c = grid[1] * k2_c;
        self.influences.resize(grid[0] * slab_c, (0.0, Vector3D::zero(), 0.0, 1.0));
        let alpha_sq_inv = 0.25 / self.alpha().powi(2);
        let moduli = &self.moduli;
        let grid_dims = self.grid;
        let alpha = self.alpha();
        let four_pi_v = 4.0 * PI / cell.volume();
        self.influences.par_chunks_exact_mut(slab_c).enumerate().for_each(|(i0, slab)| {
            let m0 = if i0 * 2 <= grid_dims[0] {
                i0 as isize
            } else {
                i0 as isize - grid_dims[0] as isize
            } as f64;
            let mod0 = moduli[0][i0];
            for i1 in 0..grid_dims[1] {
                let m1 = if i1 * 2 <= grid_dims[1] {
                    i1 as isize
                } else {
                    i1 as isize - grid_dims[1] as isize
                } as f64;
                let mod01 = mod0 * moduli[1][i1];
                let row_offset = i1 * k2_c;
                for i2 in 0..k2_c {
                    let m2 = i2 as f64;
                    let multiplicity = if i2 == 0 || i2 == half { 1.0 } else { 2.0 };
                    if m0 == 0.0 && m1 == 0.0 && m2 == 0.0 {
                        slab[row_offset + i2] = (0.0, Vector3D::zero(), 0.0, multiplicity);
                    } else {
                        let k = cell.k_vector([m0, m1, m2]);
                        let k2 = k.norm2();
                        let modulus = mod01 * moduli[2][i2];
                        let prefactor = four_pi_v * f64::exp(-k2 * alpha_sq_inv) / k2 * modulus
                            / (2.0 * FOUR_PI_EPSILON_0);
                        slab[row_offset + i2] = (
                            prefactor,
                            k,
                            -2.0 * (1.0 / k2 + 0.25 / (alpha * alpha)),
                            multiplicity,
                        );
                    }
                }
            }
        });
        self.previous_cell = Some(*cell);
    }

    /// Prepare the mesh once for a configuration, deriving energy and optionally
    /// virial from the same R2C FFT. Forces lazily perform the inverse C2R FFT and gather.
    fn mesh(
        &self,
        cell: &UnitCell,
        positions: &[Vector3D],
        charges: &[f64],
        forces: bool,
        need_virial: bool,
    ) -> MutexGuard<'_, MeshWorkspace> {
        let _timer = crate::profiling::span("cpu_pme_mesh");
        let mut guard = self.workspace.lock().expect("PME workspace lock poisoned");
        let ws = &mut *guard;
        let [k0, k1, k2] = self.grid;
        let plans = self.plans.as_ref().expect("PME must be prepared before use");
        let state_changed = ws.cell.as_ref() != Some(cell)
            || ws.positions != positions
            || ws.charges != charges
            || ws.grid.dims != self.grid;
        if state_changed || (need_virial && !ws.virial_valid) {
            if ws.grid.dims != self.grid {
                ws.grid = Grid::zeros(self.grid);
            }
            ws.grid.real.fill(0.0);
            ws.stencils.resize_with(positions.len(), || AtomSpline::new(self.order));
            let grid_dims = self.grid;
            ws.stencils
                .par_iter_mut()
                .zip(positions.par_iter().zip(charges.par_iter()))
                .for_each(|(stencil, (position, &charge))| {
                    if charge != 0.0 {
                        stencil.update(cell.fractional(position), grid_dims);
                    }
                });
            if ws.plane_hits.len() != k0 {
                ws.plane_hits.resize_with(k0, Vec::new);
            }
            for slab_hits in &mut ws.plane_hits {
                slab_hits.clear();
            }
            for (atom, &charge) in charges.iter().enumerate() {
                if charge == 0.0 {
                    continue;
                }
                let b0 = ws.stencils[atom].base[0];
                for t0 in 0..self.order {
                    ws.plane_hits[wrap(b0 - t0 as isize, k0)].push((atom, t0));
                }
            }
            let order = self.order;
            let stencils = &ws.stencils;
            let plane_hits = &ws.plane_hits;
            ws.grid.real.par_chunks_exact_mut(k1 * k2).zip(plane_hits.par_iter()).for_each(
                |(slab, hits)| {
                    for &(atom, t0) in hits {
                        let stencil = &stencils[atom];
                        let [_, b1, b2] = stencil.base;
                        let w0 = stencil.weights[0].as_slice()[t0];
                        let w1 = stencil.weights[1].as_slice();
                        let w2 = stencil.weights[2].as_slice();
                        let c_w0 = charges[atom] * w0;
                        for t1 in 0..order {
                            let row_offset = wrap(b1 - t1 as isize, k1) * k2;
                            let c_w01 = c_w0 * w1[t1];
                            for t2 in 0..order {
                                let col = wrap(b2 - t2 as isize, k2);
                                slab[row_offset + col] += c_w01 * w2[t2];
                            }
                        }
                    }
                },
            );
            ws.grid.forward_r2c(plans);
            if need_virial {
                let chunk_sums: Vec<(f64, Matrix3)> = ws
                    .grid
                    .spec
                    .par_chunks_mut(4096)
                    .zip(self.influences.par_chunks(4096))
                    .map(|(values, influences)| {
                        let mut e_acc = 0.0_f64;
                        let mut v_acc = Matrix3::zero();
                        for (value, &(prefactor, k, factor, mult)) in
                            values.iter_mut().zip(influences)
                        {
                            let weight = mult * prefactor * value.norm_sqr();
                            e_acc += weight;
                            v_acc += weight * (Matrix3::one() + factor * k.tensorial(&k));
                            *value *= prefactor;
                        }
                        (e_acc, v_acc)
                    })
                    .collect();
                ws.energy = 0.0;
                ws.virial = Matrix3::zero();
                for (e_chunk, v_chunk) in chunk_sums {
                    ws.energy += e_chunk;
                    ws.virial += v_chunk;
                }
                ws.virial_valid = true;
            } else {
                let chunk_energies: Vec<f64> = ws
                    .grid
                    .spec
                    .par_chunks_mut(4096)
                    .zip(self.influences.par_chunks(4096))
                    .map(|(values, influences)| {
                        let mut e_acc = 0.0_f64;
                        for (value, &(prefactor, _, _, mult)) in values.iter_mut().zip(influences) {
                            e_acc += mult * prefactor * value.norm_sqr();
                            *value *= prefactor;
                        }
                        e_acc
                    })
                    .collect();
                ws.energy = chunk_energies.into_iter().sum();
                ws.virial_valid = false;
            }
            ws.cell = Some(*cell);
            ws.positions.clear();
            ws.positions.extend_from_slice(positions);
            ws.charges.clear();
            ws.charges.extend_from_slice(charges);
            ws.force_valid = false;
        }
        if forces && !ws.force_valid {
            ws.grid.inverse_c2r(plans);
            ws.forces.resize(positions.len(), Vector3D::zero());
            let inverse = cell.matrix().inverse().transposed();
            let order = self.order;
            let grid_dims = self.grid;
            let grid_data = &ws.grid.real;
            let stencils = &ws.stencils;
            ws.forces.par_iter_mut().enumerate().for_each(|(atom, force_out)| {
                let charge = charges[atom];
                if charge == 0.0 {
                    *force_out = Vector3D::zero();
                    return;
                }
                let stencil = &stencils[atom];
                let [b0, b1, b2] = stencil.base;
                let w0 = stencil.weights[0].as_slice();
                let w1 = stencil.weights[1].as_slice();
                let w2 = stencil.weights[2].as_slice();
                let d0 = stencil.derivatives[0].as_slice();
                let d1 = stencil.derivatives[1].as_slice();
                let d2 = stencil.derivatives[2].as_slice();
                let mut derivative = Vector3D::zero();
                for t0 in 0..order {
                    let i0_offset = wrap(b0 - t0 as isize, k0) * k1 * k2;
                    for t1 in 0..order {
                        let row_offset = i0_offset + wrap(b1 - t1 as isize, k1) * k2;
                        for t2 in 0..order {
                            let idx = row_offset + wrap(b2 - t2 as isize, k2);
                            let potential = grid_data[idx];
                            derivative[0] += d0[t0] * w1[t1] * w2[t2] * potential;
                            derivative[1] += w0[t0] * d1[t1] * w2[t2] * potential;
                            derivative[2] += w0[t0] * w1[t1] * d2[t2] * potential;
                        }
                    }
                }
                for axis in 0..3 {
                    derivative[axis] *= grid_dims[axis] as f64;
                }
                *force_out = -2.0 * charge * (inverse * derivative);
            });
            ws.force_valid = true;
        }
        guard
    }

    fn reciprocal_energy_positions(
        &self,
        cell: &UnitCell,
        positions: &[Vector3D],
        charges: &[f64],
    ) -> f64 {
        self.mesh(cell, positions, charges, false, false).energy
    }

    fn reciprocal_energy(&self, configuration: &Configuration) -> f64 {
        self.reciprocal_energy_positions(
            &configuration.cell,
            configuration.particles().position,
            configuration.particles().charge,
        )
    }

    fn reciprocal_forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        let mesh = self.mesh(
            &configuration.cell,
            configuration.particles().position,
            configuration.particles().charge,
            true,
            false,
        );
        for (force, reciprocal) in forces.iter_mut().zip(&mesh.forces) {
            *force += reciprocal;
        }
    }

    fn reciprocal_atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
        self.mesh(
            &configuration.cell,
            configuration.particles().position,
            configuration.particles().charge,
            false,
            true,
        )
        .virial
    }
}

/// Wrap a possibly-negative grid index into `[0, size)`.
#[inline]
fn wrap(index: isize, size: usize) -> usize {
    index.rem_euclid(size as isize) as usize
}

/// Thread-safe wrapper around [`Pme`] implementing [`CoulombicPotential`].
///
/// Like [`SharedEwald`][crate::energy::SharedEwald], this wrapper allows the
/// solver to be shared between threads while still using interior mutability
/// for the grid/plan cache.
pub struct SharedPme(RwLock<Pme>);

impl SharedPme {
    /// Wrap `pme` in a thread-safe structure.
    pub fn new(pme: Pme) -> SharedPme {
        SharedPme(RwLock::new(pme))
    }

    fn read(&self) -> RwLockReadGuard<'_, Pme> {
        self.0.read().expect("PME lock is poisoned")
    }

    fn write(&self) -> RwLockWriteGuard<'_, Pme> {
        self.0.write().expect("PME lock is poisoned")
    }
}

impl Clone for SharedPme {
    fn clone(&self) -> SharedPme {
        SharedPme::new(self.read().clone())
    }
}

impl GlobalPotential for SharedPme {
    fn cutoff(&self) -> Option<f64> {
        Some(self.read().cutoff())
    }

    fn energy(&self, configuration: &Configuration) -> f64 {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        let real = pme.ewald.real_space_energy(configuration);
        let self_energy = pme.ewald.self_energy(configuration);
        let reciprocal = pme.reciprocal_energy(configuration);
        real + self_energy + reciprocal
    }

    fn forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        assert_eq!(forces.len(), configuration.size());
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        {
            let _timer = crate::profiling::span("cpu_real_space_coulomb_forces");
            pme.ewald.real_space_forces(configuration, forces);
        }
        // No self force.
        pme.reciprocal_forces(configuration, forces);
    }

    fn atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        let real = pme.ewald.real_space_atomic_virial(configuration);
        // No self virial.
        let reciprocal = pme.reciprocal_atomic_virial(configuration);
        real + reciprocal
    }
}

impl CoulombicPotential for SharedPme {
    fn set_restriction(&mut self, restriction: PairRestriction) {
        self.write().set_restriction(restriction);
    }

    fn real_space_kernel(&self) -> Option<crate::energy::RealSpaceKernel> {
        let pme = self.read();
        Some(crate::energy::RealSpaceKernel::Ewald {
            alpha: pme.alpha(),
            cutoff: pme.cutoff(),
        })
    }

    fn coulomb_scale(&self, configuration: &Configuration, i: usize, j: usize) -> f64 {
        self.read().ewald.coulomb_pair_scale(configuration, i, j)
    }

    fn real_space_exception_pairs(
        &self,
        configuration: &Configuration,
    ) -> Option<Vec<(usize, usize)>> {
        self.read().ewald.device_exception_pairs(configuration)
    }

    #[allow(clippy::float_cmp)]
    fn real_space_scale_delta(&self, qiqj: f64, distance: f64, scale: f64) -> (f64, f64) {
        if scale == 1.0 {
            return (0.0, 0.0);
        }
        let pme = self.read();
        let energy = pme.ewald.real_space_energy_pair(scale, qiqj, distance)
            - pme.ewald.real_space_energy_pair(1.0, qiqj, distance);
        let force = pme.ewald.real_space_force_pair(scale, qiqj, distance)
            - pme.ewald.real_space_force_pair(1.0, qiqj, distance);
        (energy, force)
    }

    fn add_reciprocal_forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        pme.reciprocal_forces(configuration, forces);
    }

    fn reciprocal_energy(&self, configuration: &Configuration) -> f64 {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        pme.ewald.self_energy(configuration) + pme.reciprocal_energy(configuration)
    }

    fn reciprocal_atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        pme.reciprocal_atomic_virial(configuration)
    }

    fn pme_reciprocal_header(
        &self,
        configuration: &Configuration,
    ) -> Option<([usize; 3], usize, f64)> {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        Some((pme.grid, pme.order, pme.alpha()))
    }

    fn pme_reciprocal_params(
        &self,
        configuration: &Configuration,
    ) -> Option<crate::energy::PmeReciprocalParams> {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        Some(crate::energy::PmeReciprocalParams {
            grid: pme.grid,
            order: pme.order,
            alpha: pme.alpha(),
            influences_prefactor: pme.influences.iter().map(|&(pref, _, _, _)| pref).collect(),
        })
    }

    fn pme_reciprocal_virial_influences(&self, configuration: &Configuration) -> Option<Vec<f64>> {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);
        let mut packed = Vec::with_capacity(pme.influences.len() * 6);
        for &(pref, k, factor, mult) in &pme.influences {
            packed.push(pref);
            packed.push(k[0]);
            packed.push(k[1]);
            packed.push(k[2]);
            packed.push(factor);
            packed.push(mult);
        }
        Some(packed)
    }
}

impl GlobalCache for SharedPme {
    fn move_molecule_cost(
        &self,
        configuration: &Configuration,
        molecule_id: usize,
        new_positions: &[Vector3D],
    ) -> f64 {
        let mut pme = self.write();
        pme.prepare(&configuration.cell);

        let real =
            pme.ewald
                .real_space_move_molecule_cost(configuration, molecule_id, new_positions);

        // The reciprocal energy is a global functional of all positions, so we
        // recompute it with the moved molecule. This is correct but not
        // incremental; Monte Carlo on large PME systems is not a design goal.
        let cell = configuration.cell;
        let charges = configuration.particles().charge.to_vec();
        let mut positions = configuration.particles().position.to_vec();
        let old_reciprocal = pme.reciprocal_energy_positions(&cell, &positions, &charges);

        let molecule = configuration.molecule(molecule_id);
        for (local, part) in molecule.indexes().enumerate() {
            positions[part] = new_positions[local];
        }
        let new_reciprocal = pme.reciprocal_energy_positions(&cell, &positions, &charges);

        real + (new_reciprocal - old_reciprocal)
    }

    fn update(&self) {
        // Exact configuration keys distinguish accepted and rejected trials;
        // the next evaluation can reuse the accepted trial mesh directly.
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::energy::{CoulombicPotential, Ewald, GlobalPotential, SharedEwald};
    use crate::utils::system_from_xyz;
    use crate::{Molecule, Particle, System, UnitCell};

    use approx::assert_relative_eq;

    fn nacl_pair() -> System {
        let mut system = system_from_xyz(
            "2
        cell: 20.0
        Cl 0.0 0.0 0.0
        Na 1.5 0.0 0.0
        ",
        );
        system.particles_mut().charge[0] = -1.0;
        system.particles_mut().charge[1] = 1.0;
        system
    }

    fn charged_cluster() -> System {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let data = [
            (Vector3D::new(2.0, 2.0, 2.0), 1.0),
            (Vector3D::new(5.0, 3.0, 2.5), -1.0),
            (Vector3D::new(3.5, 6.0, 4.0), 0.5),
            (Vector3D::new(7.0, 5.0, 6.5), -0.5),
            (Vector3D::new(4.0, 8.0, 3.0), 1.0),
            (Vector3D::new(8.5, 7.5, 8.0), -1.0),
        ];
        for (position, charge) in data {
            let mut particle = Particle::new("ion");
            particle.position = position;
            particle.charge = charge;
            system.add_molecule(Molecule::new(particle));
        }
        system
    }

    #[test]
    #[should_panic(expected = "PME is not defined with infinite unit cell")]
    fn infinite_cell() {
        let mut system = nacl_pair();
        system.cell = UnitCell::infinite();
        let pme = SharedPme::new(Pme::new(8.0, 1.0, 6, None));
        let _ = pme.energy(&system);
    }

    #[test]
    #[should_panic(expected = "grid spacing must be positive")]
    fn bad_spacing() {
        let _ = Pme::new(8.0, 0.0, 6, None);
    }

    #[test]
    #[should_panic(expected = "interpolation order must be at least 2")]
    fn bad_order() {
        let _ = Pme::new(8.0, 1.0, 1, None);
    }

    #[test]
    fn energy_matches_ewald_pair() {
        let system = nacl_pair();
        let ewald = SharedEwald::new(Ewald::new(8.0, 12, None));
        let pme = SharedPme::new(Pme::new(8.0, 0.5, 8, None));

        let e_ewald = ewald.energy(&system);
        let e_pme = pme.energy(&system);
        assert_relative_eq!(e_ewald, e_pme, max_relative = 1e-4);
    }

    #[test]
    fn mesh_cache_tracks_mutations_and_shared_clones() {
        let mut system = charged_cluster();
        let cached = SharedPme::new(Pme::new(9.0, 0.7, 6, None));
        let clone = cached.clone();
        for change in 0..4 {
            let _ = cached.energy(&system);
            match change {
                0 => system.particles_mut().position[0][0] += 0.2,
                1 => {
                    system.particles_mut().charge[0] += 0.2;
                    system.particles_mut().charge[1] -= 0.2;
                }
                2 => system.cell.scale_mut(1.01 * Matrix3::one()),
                _ => system.particles_mut().position[1][1] -= 0.3,
            }
            let fresh = SharedPme::new(Pme::new(9.0, 0.7, 6, None));
            let mut actual = vec![Vector3D::zero(); system.size()];
            let mut expected = actual.clone();
            clone.forces(&system, &mut actual);
            fresh.forces(&system, &mut expected);
            for (a, b) in actual.iter().zip(&expected) {
                assert_relative_eq!(a, b, epsilon = 1e-12);
            }
            assert_relative_eq!(cached.energy(&system), fresh.energy(&system), epsilon = 1e-12);
            assert_relative_eq!(
                cached.atomic_virial(&system),
                fresh.atomic_virial(&system),
                epsilon = 1e-12
            );
        }
    }

    #[test]
    fn energy_matches_ewald_cluster() {
        let system = charged_cluster();
        let ewald = SharedEwald::new(Ewald::new(9.0, 14, None));
        let pme = SharedPme::new(Pme::new(9.0, 0.5, 8, None));

        let e_ewald = ewald.energy(&system);
        let e_pme = pme.energy(&system);
        assert_relative_eq!(e_ewald, e_pme, max_relative = 1e-4);
    }

    #[test]
    fn total_reciprocal_force_is_null() {
        let system = charged_cluster();
        let pme = SharedPme::new(Pme::new(9.0, 0.5, 6, None));
        let mut forces = vec![Vector3D::zero(); system.size()];
        pme.write().prepare(&system.cell);
        pme.read().reciprocal_forces(&system, &mut forces);
        let total: Vector3D = forces.iter().fold(Vector3D::zero(), |acc, f| acc + *f);
        assert!(total.norm() < 1e-8, "net reciprocal force = {}", total.norm());
    }

    #[test]
    fn reciprocal_forces_finite_differences() {
        let system = charged_cluster();
        let pme = SharedPme::new(Pme::new(9.0, 0.5, 6, None));
        pme.write().prepare(&system.cell);

        let mut forces = vec![Vector3D::zero(); system.size()];
        pme.read().reciprocal_forces(&system, &mut forces);

        let eps = 1e-7;
        for atom in 0..system.size() {
            for dim in 0..3 {
                let mut plus = system.clone();
                plus.particles_mut().position[atom][dim] += eps;
                let mut minus = system.clone();
                minus.particles_mut().position[atom][dim] -= eps;
                let e_plus = pme.read().reciprocal_energy(&plus);
                let e_minus = pme.read().reciprocal_energy(&minus);
                let numerical = -(e_plus - e_minus) / (2.0 * eps);
                assert_relative_eq!(forces[atom][dim], numerical, epsilon = 1e-4);
            }
        }
    }

    #[test]
    fn total_forces_match_ewald() {
        let system = charged_cluster();
        let ewald = SharedEwald::new(Ewald::new(9.0, 14, None));
        let pme = SharedPme::new(Pme::new(9.0, 0.5, 8, None));

        let mut forces_ewald = vec![Vector3D::zero(); system.size()];
        ewald.forces(&system, &mut forces_ewald);
        let mut forces_pme = vec![Vector3D::zero(); system.size()];
        pme.forces(&system, &mut forces_pme);

        for (a, b) in forces_ewald.iter().zip(forces_pme.iter()) {
            for dim in 0..3 {
                assert_relative_eq!(a[dim], b[dim], epsilon = 1e-3);
            }
        }
    }

    #[test]
    fn virial_matches_ewald() {
        let system = charged_cluster();
        let ewald = SharedEwald::new(Ewald::new(9.0, 14, None));
        let pme = SharedPme::new(Pme::new(9.0, 0.5, 8, None));

        let v_ewald = ewald.atomic_virial(&system);
        let v_pme = pme.atomic_virial(&system);
        for i in 0..3 {
            for j in 0..3 {
                assert_relative_eq!(v_ewald[i][j], v_pme[i][j], epsilon = 1e-3);
            }
        }
    }

    #[test]
    fn restriction_forwarded() {
        // A bonded, charge-neutral water molecule with intramolecular
        // exclusions must give the same energy under Ewald and PME.
        let mut system = system_from_xyz(
            "3
        cell: 20.0
        O  0.0  0.0  0.0
        H -0.7 -0.7  0.3
        H  0.3 -0.3 -0.8
        ",
        );
        assert!(system.add_bond(0, 1).is_empty());
        assert!(system.add_bond(0, 2).is_empty());
        for particle in system.particles_mut() {
            if particle.name == "O" {
                *particle.charge = -0.8476;
            } else {
                *particle.charge = 0.4238;
            }
        }

        let mut ewald = SharedEwald::new(Ewald::new(8.0, 12, None));
        ewald.set_restriction(PairRestriction::InterMolecular);
        let mut pme = SharedPme::new(Pme::new(8.0, 0.5, 8, None));
        pme.set_restriction(PairRestriction::InterMolecular);

        assert_relative_eq!(ewald.energy(&system), pme.energy(&system), max_relative = 1e-3);
    }
}
