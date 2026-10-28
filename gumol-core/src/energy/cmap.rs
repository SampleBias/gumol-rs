// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Periodic bicubic CMAP correction on a \((\phi, \psi)\) grid.
//!
//! The map is the CHARMM-style bicubic Hermite patch: each cell is fixed by
//! the value, the two first derivatives, and the mixed second derivative at
//! its four corners. Corner derivatives are periodic central differences of
//! the stored samples, so the surface is \(C^1\) across cell boundaries,
//! including the \(\pm\pi\) seam.
//!
//! Energies stored here are gumol internal energies. A file in kJ/mol or
//! kcal/mol is converted before it is passed to [`CmapGrid::periodic`].
//! Cartesian forces use \(-\partial V/\partial\phi\) and \(-\partial V/\partial\psi\),
//! the same sign as [`crate::energy::Potential::force`] on a one-dimensional torsion.

#![allow(clippy::similar_names, clippy::many_single_char_names)]

use std::fmt;

/// One \((\phi, \psi)\) correction. Atom indexes are into the [`crate::System`].
///
/// `phi` is C(*i−1*), N(*i*), CA(*i*), C(*i*). `psi` is N(*i*), CA(*i*), C(*i*),
/// N(*i+1*). `grid` indexes [`crate::System::cmap_grids`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CmapTerm {
    /// Atoms of φ, in dihedral order.
    pub phi: [usize; 4],
    /// Atoms of ψ, in dihedral order.
    pub psi: [usize; 4],
    /// Grid this term evaluates.
    pub grid: usize,
}

/// Failure while building a [`CmapGrid`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CmapGridError {
    message: String,
}

impl CmapGridError {
    fn new(message: impl Into<String>) -> CmapGridError {
        CmapGridError {
            message: message.into(),
        }
    }
}

impl fmt::Display for CmapGridError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}", self.message)
    }
}

impl std::error::Error for CmapGridError {}

/// Rectangular periodic energy grid on \((\phi, \psi)\).
///
/// Both angles are periodic. The stored samples do not repeat the endpoint:
/// the sample at `origin + count * step` is the sample at `origin`.
#[derive(Clone, Debug)]
pub struct CmapGrid {
    phi_min: f64,
    phi_step: f64,
    phi_count: usize,
    psi_min: f64,
    psi_step: f64,
    psi_count: usize,
    energy: Vec<f64>,
    dphi: Vec<f64>,
    dpsi: Vec<f64>,
    mixed: Vec<f64>,
}

impl CmapGrid {
    /// Build a grid from samples in internal energy units.
    ///
    /// `energies` is row-major with φ fastest: index `iφ + φ_count * iψ`.
    /// Angles are radians. `phi_count` and `psi_count` are at least 2, and
    /// both steps are positive. Samples must be finite.
    pub fn periodic(
        phi_min: f64,
        phi_step: f64,
        phi_count: usize,
        psi_min: f64,
        psi_step: f64,
        psi_count: usize,
        energies: Vec<f64>,
    ) -> Result<CmapGrid, CmapGridError> {
        if phi_count < 2 || psi_count < 2 {
            return Err(CmapGridError::new("CMAP grid needs at least 2 points on each axis"));
        }
        if !(phi_step.is_finite() && phi_step > 0.0 && psi_step.is_finite() && psi_step > 0.0) {
            return Err(CmapGridError::new("CMAP grid steps must be finite and positive"));
        }
        if !(phi_min.is_finite() && psi_min.is_finite()) {
            return Err(CmapGridError::new("CMAP grid origins must be finite"));
        }
        if energies.len() != phi_count * psi_count {
            return Err(CmapGridError::new(format!(
                "CMAP grid has {} samples, expected {}",
                energies.len(),
                phi_count * psi_count
            )));
        }
        if energies.iter().any(|value| !value.is_finite()) {
            return Err(CmapGridError::new("CMAP grid samples must be finite"));
        }
        let mut grid = CmapGrid {
            phi_min,
            phi_step,
            phi_count,
            psi_min,
            psi_step,
            psi_count,
            energy: energies,
            dphi: Vec::new(),
            dpsi: Vec::new(),
            mixed: Vec::new(),
        };
        let mut dphi = vec![0.0; grid.energy.len()];
        let mut dpsi = vec![0.0; grid.energy.len()];
        let mut mixed = vec![0.0; grid.energy.len()];
        for j in 0..psi_count {
            for i in 0..phi_count {
                let index = i + phi_count * j;
                let ii = i as isize;
                let jj = j as isize;
                dphi[index] = (grid.at(ii + 1, jj) - grid.at(ii - 1, jj)) / (2.0 * phi_step);
                dpsi[index] = (grid.at(ii, jj + 1) - grid.at(ii, jj - 1)) / (2.0 * psi_step);
                mixed[index] =
                    (grid.at(ii + 1, jj + 1) - grid.at(ii + 1, jj - 1) - grid.at(ii - 1, jj + 1)
                        + grid.at(ii - 1, jj - 1))
                        / (4.0 * phi_step * psi_step);
            }
        }
        grid.dphi = dphi;
        grid.dpsi = dpsi;
        grid.mixed = mixed;
        Ok(grid)
    }

    /// Value and \((\partial V/\partial\phi, \partial V/\partial\psi)\) in energy per radian.
    pub fn energy_and_derivatives(&self, phi: f64, psi: f64) -> (f64, f64, f64) {
        let (i, t) = locate(phi, self.phi_min, self.phi_step, self.phi_count);
        let (j, u) = locate(psi, self.psi_min, self.psi_step, self.psi_count);
        let (f00, ft00, fu00, ftu00) = self.corner(i, j);
        let (f10, ft10, fu10, ftu10) = self.corner(i + 1, j);
        let (f01, ft01, fu01, ftu01) = self.corner(i, j + 1);
        let (f11, ft11, fu11, ftu11) = self.corner(i + 1, j + 1);
        let g = [
            [f00, f01, fu00, fu01],
            [f10, f11, fu10, fu11],
            [ft00, ft01, ftu00, ftu01],
            [ft10, ft11, ftu10, ftu11],
        ];
        let hx = hermite(t);
        let hy = hermite(u);
        let gy = mul_vec(&g, &hy);
        let value = dot4(&hx, &gy);
        let d_dt = dot4(&hermite_derivative(t), &gy);
        let d_du = dot4(&hx, &mul_vec(&g, &hermite_derivative(u)));
        (value, d_dt / self.phi_step, d_du / self.psi_step)
    }

    /// Interpolated energy.
    pub fn energy(&self, phi: f64, psi: f64) -> f64 {
        self.energy_and_derivatives(phi, psi).0
    }

    fn at(&self, i: isize, j: isize) -> f64 {
        let i = i.rem_euclid(self.phi_count as isize) as usize;
        let j = j.rem_euclid(self.psi_count as isize) as usize;
        self.energy[i + self.phi_count * j]
    }

    /// Value and fractional derivatives at a wrapped grid point.
    fn corner(&self, i: usize, j: usize) -> (f64, f64, f64, f64) {
        let i = i % self.phi_count;
        let j = j % self.psi_count;
        let index = i + self.phi_count * j;
        (
            self.energy[index],
            self.dphi[index] * self.phi_step,
            self.dpsi[index] * self.psi_step,
            self.mixed[index] * self.phi_step * self.psi_step,
        )
    }
}

fn locate(angle: f64, origin: f64, step: f64, count: usize) -> (usize, f64) {
    let period = step * count as f64;
    let shifted = (angle - origin).rem_euclid(period);
    let mut index = (shifted / step) as usize;
    if index >= count {
        return (0, 0.0);
    }
    let mut fraction = shifted / step - index as f64;
    if fraction >= 1.0 {
        index = (index + 1) % count;
        fraction = 0.0;
    }
    if fraction < 0.0 {
        fraction = 0.0;
    }
    (index, fraction)
}

fn hermite(t: f64) -> [f64; 4] {
    let t2 = t * t;
    let t3 = t2 * t;
    [
        2.0 * t3 - 3.0 * t2 + 1.0,
        -2.0 * t3 + 3.0 * t2,
        t3 - 2.0 * t2 + t,
        t3 - t2,
    ]
}

fn hermite_derivative(t: f64) -> [f64; 4] {
    let t2 = t * t;
    [
        6.0 * t2 - 6.0 * t,
        -6.0 * t2 + 6.0 * t,
        3.0 * t2 - 4.0 * t + 1.0,
        3.0 * t2 - 2.0 * t,
    ]
}

fn dot4(left: &[f64; 4], right: &[f64; 4]) -> f64 {
    left[0] * right[0] + left[1] * right[1] + left[2] * right[2] + left[3] * right[3]
}

fn mul_vec(matrix: &[[f64; 4]; 4], vector: &[f64; 4]) -> [f64; 4] {
    [
        dot4(&matrix[0], vector),
        dot4(&matrix[1], vector),
        dot4(&matrix[2], vector),
        dot4(&matrix[3], vector),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    use crate::energy::{Potential, Torsion};
    use crate::{Molecule, Particle, System, UnitCell, Vector3D};
    use approx::assert_relative_eq;

    fn cosine_phi_grid(k: f64) -> CmapGrid {
        let count = 24;
        let step = 2.0 * PI / count as f64;
        let mut energies = Vec::with_capacity(count * count);
        for _psi in 0..count {
            for iphi in 0..count {
                let phi = -PI + iphi as f64 * step;
                energies.push(k * (1.0 - phi.cos()));
            }
        }
        CmapGrid::periodic(-PI, step, count, -PI, step, count, energies).expect("grid")
    }

    #[test]
    fn constant_grid_has_zero_derivatives() {
        let count = 8;
        let step = 2.0 * PI / count as f64;
        let grid = CmapGrid::periodic(-PI, step, count, -PI, step, count, vec![2.5; count * count])
            .expect("grid");
        for degree in [-179.0_f64, -90.0, -1.0, 0.0, 15.0, 179.0] {
            let angle = degree.to_radians();
            let (value, dphi, dpsi) = grid.energy_and_derivatives(angle, angle * 0.3);
            assert_relative_eq!(value, 2.5, epsilon = 1e-12);
            assert!(dphi.abs() < 1e-12, "dphi {dphi}");
            assert!(dpsi.abs() < 1e-12, "dpsi {dpsi}");
        }
    }

    #[test]
    fn phi_only_cosine_matches_torsion_and_ignores_psi() {
        let k = 4.0;
        let grid = cosine_phi_grid(k);
        let torsion = Torsion { k, delta: PI, n: 1 };
        for phi_deg in [-180.0_f64, -135.0, -90.0, -15.0, 0.0, 45.0, 150.0, 165.0] {
            let phi = phi_deg.to_radians();
            let (value, _, dpsi) = grid.energy_and_derivatives(phi, 0.4);
            assert_relative_eq!(value, torsion.energy(phi), epsilon = 1e-9);
            assert!(dpsi.abs() < 1e-9, "ψ derivative {dpsi} at {phi_deg}");
        }
        let (value, _, dpsi) = grid.energy_and_derivatives((-135.0_f64).to_radians() + 0.05, 0.7);
        assert!(dpsi.abs() < 1e-8, "off-node ψ derivative {dpsi}");
        assert!(value.is_finite());
    }

    #[test]
    fn periodic_seam_does_not_jump() {
        let count = 24;
        let step = 2.0 * PI / count as f64;
        let mut energies = Vec::new();
        for ipsi in 0..count {
            let psi = -PI + ipsi as f64 * step;
            for iphi in 0..count {
                let phi = -PI + iphi as f64 * step;
                energies.push(phi.cos() * (0.5 + 0.25 * psi.cos()));
            }
        }
        let grid = CmapGrid::periodic(-PI, step, count, -PI, step, count, energies).expect("grid");
        let low = (-179.0_f64).to_radians();
        let high = 179.0_f64.to_radians();
        let v_low = grid.energy(low, 0.2);
        let v_high = grid.energy(high, 0.2);
        assert!((v_low - low.cos() * (0.5 + 0.25 * 0.2_f64.cos())).abs() < 0.02);
        assert!((v_high - high.cos() * (0.5 + 0.25 * 0.2_f64.cos())).abs() < 0.02);
        assert!((v_low - v_high).abs() < 0.05, "seam jump {}", (v_low - v_high).abs());
    }

    fn chain() -> System {
        let positions = [
            Vector3D::new(0.0, 0.4, 0.1),
            Vector3D::new(1.33, 0.0, 0.0),
            Vector3D::new(2.15, 1.15, 0.25),
            Vector3D::new(3.55, 0.85, -0.15),
            Vector3D::new(4.35, 1.95, 0.35),
        ];
        let mut molecule = Molecule::new(Particle::with_position("C", positions[0]));
        for position in &positions[1..] {
            molecule.push_unbonded(Particle::with_position("C", *position));
        }
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        system.add_molecule(molecule);
        let grid = cosine_phi_grid(2.0);
        let id = system.add_cmap_grid(grid);
        system.add_cmap_term(CmapTerm {
            phi: [0, 1, 2, 3],
            psi: [1, 2, 3, 4],
            grid: id,
        });
        system
    }

    #[test]
    fn analytic_forces_match_a_central_difference() {
        let system = chain();
        let analytic = crate::compute::cmap_forces(&system);
        let delta = 1.0e-4;
        let mut max_error: f64 = 0.0;
        for atom in 0..system.size() {
            let mut numeric = Vector3D::zero();
            for axis in 0..3 {
                let plus = displaced(&system, atom, axis, delta);
                let minus = displaced(&system, atom, axis, -delta);
                numeric[axis] = -(plus - minus) / (2.0 * delta);
            }
            let diff = (analytic[atom] - numeric).norm();
            let scale = analytic[atom].norm() + 1.0e-6;
            max_error = max_error.max(diff / scale);
        }
        assert!(max_error < 1.0e-4, "relative force error {max_error}");
    }

    fn displaced(system: &System, atom: usize, axis: usize, delta: f64) -> f64 {
        let mut moved = system.clone();
        let mut step = Vector3D::zero();
        step[axis] = delta;
        moved.cell.vector_image(&mut step);
        let mut position = moved.particles().position[atom];
        position += step;
        moved.particles_mut().position[atom] = position;
        moved.energy_evaluator().cmap()
    }
}
