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
use std::sync::{Arc, RwLock, RwLockReadGuard, RwLockWriteGuard};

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
    debug_assert!(order >= 2);
    // `values[t]` holds `M_k(frac + t)` for the current order `k`.
    let mut values = vec![0.0; order];
    // Order 1: M_1(frac + t) is 1 only for t = 0, since frac ∈ [0, 1).
    values[0] = 1.0;

    // Build up to order - 1 so that we can form the derivative from the
    // (order - 1)-degree splines.
    for k in 2..order {
        let inv = 1.0 / f64::from((k - 1) as u32);
        let mut next = vec![0.0; order];
        for t in 0..order {
            let xt = frac + t as f64;
            let left = if t > 0 { values[t - 1] } else { 0.0 };
            next[t] = xt * inv * values[t] + (k as f64 - xt) * inv * left;
        }
        values = next;
    }

    // Derivative of the order-`order` spline from the (order-1) splines.
    let mut derivatives = vec![0.0; order];
    for t in 0..order {
        let left = if t > 0 { values[t - 1] } else { 0.0 };
        derivatives[t] = values[t] - left;
    }

    // One more recursion step to reach the requested order.
    let k = order;
    let inv = 1.0 / f64::from((k - 1) as u32);
    let mut next = vec![0.0; order];
    for t in 0..order {
        let xt = frac + t as f64;
        let left = if t > 0 { values[t - 1] } else { 0.0 };
        next[t] = xt * inv * values[t] + (k as f64 - xt) * inv * left;
    }
    values = next;

    (values, derivatives)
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
#[derive(Clone)]
struct Plans {
    forward: [Arc<dyn Fft<f64>>; 3],
    inverse: [Arc<dyn Fft<f64>>; 3],
}

impl Plans {
    fn new(grid: [usize; 3]) -> Plans {
        let mut planner = FftPlanner::new();
        let forward = [
            planner.plan_fft_forward(grid[0]),
            planner.plan_fft_forward(grid[1]),
            planner.plan_fft_forward(grid[2]),
        ];
        let inverse = [
            planner.plan_fft_inverse(grid[0]),
            planner.plan_fft_inverse(grid[1]),
            planner.plan_fft_inverse(grid[2]),
        ];
        Plans { forward, inverse }
    }
}

/// A dense complex grid stored in C order: index `(i0, i1, i2)` maps to
/// `(i0 * K1 + i1) * K2 + i2`.
struct Grid {
    data: Vec<C64>,
    dims: [usize; 3],
}

impl Grid {
    fn zeros(dims: [usize; 3]) -> Grid {
        Grid {
            data: vec![C64::new(0.0, 0.0); dims[0] * dims[1] * dims[2]],
            dims,
        }
    }

    #[inline]
    fn index(&self, i0: usize, i1: usize, i2: usize) -> usize {
        (i0 * self.dims[1] + i1) * self.dims[2] + i2
    }

    /// In-place 3D FFT along all three axes, using `plans` in the given
    /// `direction` (`true` for the inverse, unnormalized transform).
    fn transform(&mut self, plans: &Plans, inverse: bool) {
        let [k0, k1, k2] = self.dims;
        let fft = |axis: usize| -> &Arc<dyn Fft<f64>> {
            if inverse {
                &plans.inverse[axis]
            } else {
                &plans.forward[axis]
            }
        };

        // Axis 2 is contiguous: process each row of length k2 directly.
        let fft2 = fft(2);
        let mut scratch = vec![C64::new(0.0, 0.0); fft2.get_inplace_scratch_len()];
        for row in self.data.chunks_exact_mut(k2) {
            fft2.process_with_scratch(row, &mut scratch);
        }

        // Axis 1 has stride k2.
        let fft1 = fft(1);
        let mut line = vec![C64::new(0.0, 0.0); k1];
        let mut scratch = vec![C64::new(0.0, 0.0); fft1.get_inplace_scratch_len()];
        for i0 in 0..k0 {
            for i2 in 0..k2 {
                let base = i0 * k1 * k2 + i2;
                for j in 0..k1 {
                    line[j] = self.data[base + j * k2];
                }
                fft1.process_with_scratch(&mut line, &mut scratch);
                for j in 0..k1 {
                    self.data[base + j * k2] = line[j];
                }
            }
        }

        // Axis 0 has stride k1 * k2.
        let fft0 = fft(0);
        let stride = k1 * k2;
        let mut line = vec![C64::new(0.0, 0.0); k0];
        let mut scratch = vec![C64::new(0.0, 0.0); fft0.get_inplace_scratch_len()];
        for offset in 0..stride {
            for j in 0..k0 {
                line[j] = self.data[offset + j * stride];
            }
            fft0.process_with_scratch(&mut line, &mut scratch);
            for j in 0..k0 {
                self.data[offset + j * stride] = line[j];
            }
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
        }
    }

    /// Set the pair restriction scheme for real-space interactions.
    pub fn set_restriction(&mut self, restriction: PairRestriction) {
        self.ewald.set_restriction(restriction);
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

        self.previous_cell = Some(*cell);
    }

    /// Spread the point charges onto the reciprocal grid using B-splines.
    fn spread_charges(&self, cell: &UnitCell, positions: &[Vector3D], charges: &[f64]) -> Grid {
        let [k0, k1, k2] = self.grid;
        let mut grid = Grid::zeros(self.grid);

        for (position, &charge) in positions.iter().zip(charges.iter()) {
            if charge == 0.0 {
                continue;
            }

            let fractional = cell.fractional(position);
            let (base, weights) = self.atom_bsplines(fractional);
            let (w0, w1, w2) = (&weights[0], &weights[1], &weights[2]);
            let (b0, b1, b2) = (base[0], base[1], base[2]);

            for t0 in 0..self.order {
                let g0 = wrap(b0 - t0 as isize, k0);
                let cw0 = charge * w0[t0];
                for t1 in 0..self.order {
                    let g1 = wrap(b1 - t1 as isize, k1);
                    let cw01 = cw0 * w1[t1];
                    for t2 in 0..self.order {
                        let g2 = wrap(b2 - t2 as isize, k2);
                        let idx = grid.index(g0, g1, g2);
                        grid.data[idx].re += cw01 * w2[t2];
                    }
                }
            }
        }

        grid
    }

    /// Compute the integer base grid index and B-spline weights for an atom at
    /// the given `fractional` coordinate.
    fn atom_bsplines(&self, fractional: Vector3D) -> ([isize; 3], [Vec<f64>; 3]) {
        let mut base = [0isize; 3];
        let mut weights: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for dim in 0..3 {
            let scaled = fractional[dim] * self.grid[dim] as f64;
            let floor = f64::floor(scaled);
            base[dim] = floor as isize;
            let (values, _) = bspline(scaled - floor, self.order);
            weights[dim] = values;
        }
        (base, weights)
    }

    /// Compute the base grid index, B-spline weights and their derivatives for
    /// an atom at the given `fractional` coordinate.
    fn atom_bsplines_with_derivatives(
        &self,
        fractional: Vector3D,
    ) -> ([isize; 3], [Vec<f64>; 3], [Vec<f64>; 3]) {
        let mut base = [0isize; 3];
        let mut weights: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut derivatives: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for dim in 0..3 {
            let scaled = fractional[dim] * self.grid[dim] as f64;
            let floor = f64::floor(scaled);
            base[dim] = floor as isize;
            let (values, deriv) = bspline(scaled - floor, self.order);
            weights[dim] = values;
            derivatives[dim] = deriv;
        }
        (base, weights, derivatives)
    }

    /// The signed reciprocal-lattice index and combined influence prefactor for
    /// a grid frequency `(i0, i1, i2)`. Returns `None` for the zero vector.
    ///
    /// The prefactor is
    /// `1/(2 · 4πε₀) · (4π/V) · exp(-k²/4α²) / k² · B(m)`, so that the
    /// reciprocal energy is `Σ_m prefactor(m) · |F(Q)(m)|²`.
    #[inline]
    fn influence(&self, cell: &UnitCell, i: [usize; 3]) -> Option<(Vector3D, f64, f64)> {
        let mut signed = [0.0f64; 3];
        for dim in 0..3 {
            let k = self.grid[dim];
            let m = if i[dim] * 2 <= k {
                i[dim] as isize
            } else {
                i[dim] as isize - k as isize
            };
            signed[dim] = m as f64;
        }
        if signed[0] == 0.0 && signed[1] == 0.0 && signed[2] == 0.0 {
            return None;
        }

        let k_vector = cell.k_vector(signed);
        let k2 = k_vector.norm2();
        let alpha = self.alpha();
        let alpha_sq_inv_fourth = 0.25 / (alpha * alpha);
        let four_pi_v = 4.0 * PI / cell.volume();

        let modulus = self.moduli[0][i[0]] * self.moduli[1][i[1]] * self.moduli[2][i[2]];
        let base = four_pi_v * f64::exp(-k2 * alpha_sq_inv_fourth) / k2 * modulus;
        let prefactor = base / (2.0 * FOUR_PI_EPSILON_0);
        Some((k_vector, k2, prefactor))
    }

    /// Reciprocal-space energy for an explicit set of positions and charges.
    fn reciprocal_energy_positions(
        &self,
        cell: &UnitCell,
        positions: &[Vector3D],
        charges: &[f64],
    ) -> f64 {
        let plans = self.plans.as_ref().expect("PME must be prepared before use");
        let mut grid = self.spread_charges(cell, positions, charges);
        grid.transform(plans, false);

        let [k0, k1, k2] = self.grid;
        let mut energy = 0.0;
        for i0 in 0..k0 {
            for i1 in 0..k1 {
                for i2 in 0..k2 {
                    if let Some((_, _, prefactor)) = self.influence(cell, [i0, i1, i2]) {
                        let idx = grid.index(i0, i1, i2);
                        energy += prefactor * grid.data[idx].norm_sqr();
                    }
                }
            }
        }
        energy
    }

    /// Reciprocal-space energy for the current configuration.
    fn reciprocal_energy(&self, configuration: &Configuration) -> f64 {
        let positions = configuration.particles().position;
        let charges = configuration.particles().charge;
        self.reciprocal_energy_positions(&configuration.cell, positions, charges)
    }

    /// Add the reciprocal-space forces for the current configuration.
    fn reciprocal_forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        let plans = self.plans.as_ref().expect("PME must be prepared before use");
        let cell = &configuration.cell;
        let positions = configuration.particles().position;
        let charges = configuration.particles().charge;

        let mut grid = self.spread_charges(cell, positions, charges);
        grid.transform(plans, false);

        // Convolve with the influence function in reciprocal space.
        let [k0, k1, k2] = self.grid;
        for i0 in 0..k0 {
            for i1 in 0..k1 {
                for i2 in 0..k2 {
                    let idx = grid.index(i0, i1, i2);
                    match self.influence(cell, [i0, i1, i2]) {
                        Some((_, _, prefactor)) => {
                            grid.data[idx] *= prefactor;
                        }
                        None => grid.data[idx] = C64::new(0.0, 0.0),
                    }
                }
            }
        }

        // Inverse transform gives the reciprocal potential on the grid.
        grid.transform(plans, true);

        // Gather forces by differentiating the B-spline assignment.
        let inv_transposed = cell.matrix().inverse().transposed();
        for (atom, (&position, &charge)) in positions.iter().zip(charges.iter()).enumerate() {
            if charge == 0.0 {
                continue;
            }

            let fractional = cell.fractional(&position);
            let (base, weights, derivatives) = self.atom_bsplines_with_derivatives(fractional);
            let (w0, w1, w2) = (&weights[0], &weights[1], &weights[2]);
            let (d0, d1, d2) = (&derivatives[0], &derivatives[1], &derivatives[2]);
            let (b0, b1, b2) = (base[0], base[1], base[2]);

            let mut derivative = Vector3D::zero();
            for t0 in 0..self.order {
                let g0 = wrap(b0 - t0 as isize, k0);
                for t1 in 0..self.order {
                    let g1 = wrap(b1 - t1 as isize, k1);
                    for t2 in 0..self.order {
                        let g2 = wrap(b2 - t2 as isize, k2);
                        let idx = grid.index(g0, g1, g2);
                        let potential = grid.data[idx].re;
                        derivative[0] += d0[t0] * w1[t1] * w2[t2] * potential;
                        derivative[1] += w0[t0] * d1[t1] * w2[t2] * potential;
                        derivative[2] += w0[t0] * w1[t1] * d2[t2] * potential;
                    }
                }
            }

            // Scale each fractional-derivative by the grid dimension, then map
            // from fractional to Cartesian gradient via the inverse cell.
            let scaled = Vector3D::new(
                derivative[0] * self.grid[0] as f64,
                derivative[1] * self.grid[1] as f64,
                derivative[2] * self.grid[2] as f64,
            );
            // energy derivative w.r.t. Q(l) contributes a factor of 2.
            forces[atom] += -2.0 * charge * (inv_transposed * scaled);
        }
    }

    /// Reciprocal-space contribution to the atomic virial.
    fn reciprocal_atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
        let plans = self.plans.as_ref().expect("PME must be prepared before use");
        let cell = &configuration.cell;
        let positions = configuration.particles().position;
        let charges = configuration.particles().charge;

        let mut grid = self.spread_charges(cell, positions, charges);
        grid.transform(plans, false);

        let alpha = self.alpha();
        let alpha_sq_inv_fourth = 0.25 / (alpha * alpha);

        let [k0, k1, k2] = self.grid;
        let mut virial = Matrix3::zero();
        for i0 in 0..k0 {
            for i1 in 0..k1 {
                for i2 in 0..k2 {
                    if let Some((k_vector, k2v, prefactor)) = self.influence(cell, [i0, i1, i2]) {
                        let idx = grid.index(i0, i1, i2);
                        let weight = prefactor * grid.data[idx].norm_sqr();
                        let factor = -2.0 * (1.0 / k2v + alpha_sq_inv_fourth);
                        let tensor = Matrix3::one() + factor * k_vector.tensorial(&k_vector);
                        virial += weight * tensor;
                    }
                }
            }
        }
        virial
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
        pme.ewald.real_space_forces(configuration, forces);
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
        // Nothing is cached across accepted moves: `reciprocal_energy`
        // recomputes the grid from the configuration on every call.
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
        let mut system = charged_cluster();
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
