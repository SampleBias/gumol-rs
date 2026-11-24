// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Shrake–Rupley solvent-accessible surface area.
//!
//! Points are placed on a sphere of radius `vdw + probe` around each selected
//! atom. A point is buried when it lies inside another atom's expanded sphere.
//! Every atom in the system can bury a point, including solvent that is not
//! part of the reported selection. The reported area is the sum over the
//! selection only. The current probe radius is 1.4 Å.
//! See Shrake and Rupley, J. Mol. Biol. 79, 351–371 (1973).

use std::collections::HashMap;

use gumol_core::{System, Vector3D};

use super::element::{atomic_number, vdw_radius};
use super::AnalysisError;

/// Manuscript probe radius, in Å.
pub const PROBE_RADIUS: f64 = 1.4;
/// Fibonacci samples on each expanded sphere. An isolated sphere is exact at
/// any count because every point is exposed. Overlaps converge as this grows.
pub const SPHERE_POINTS: usize = 512;

/// Solvent-accessible area of `indices`, in Å².
pub fn area(
    system: &System,
    indices: &[usize],
    probe: f64,
    points: usize,
) -> Result<f64, AnalysisError> {
    if indices.is_empty() {
        return Err(AnalysisError::new("SASA selection is empty"));
    }
    if !(probe.is_finite() && probe >= 0.0) || points == 0 {
        return Err(AnalysisError::new("SASA probe and point count must be positive"));
    }
    let expanded = expanded_radii(system, probe);
    let directions = sphere_directions(points);
    let cell = expanded.iter().copied().fold(0.0, f64::max).max(probe);
    let grid = Grid::new(system, cell);
    let mut total = 0.0;
    for &index in indices {
        if index >= system.size() {
            return Err(AnalysisError::new(format!("atom index {index} is outside the system")));
        }
        let radius = expanded[index];
        let center = system.particles().position[index];
        let mut exposed = 0;
        for direction in &directions {
            let point = center + *direction * radius;
            if !grid.buried(system, &expanded, index, point) {
                exposed += 1;
            }
        }
        let fraction = expanded_count(exposed, points);
        total += 4.0 * std::f64::consts::PI * radius * radius * fraction;
    }
    Ok(total)
}

/// Area in Å² of one atom with every system atom occluding under fixed orthorhombic images.
/// The cell must permit one unique potentially overlapping image per neighbour.
pub fn periodic_site_area(system: &System, site: usize) -> Result<f64, AnalysisError> {
    if site >= system.size() || system.cell.shape() != gumol_core::CellShape::Orthorhombic {
        return Err(AnalysisError::new(
            "periodic site area requires a valid atom and orthorhombic cell",
        ));
    }
    let radii = expanded_radii(system, PROBE_RADIUS);
    let max_radius = radii.iter().copied().fold(0., f64::max);
    if system
        .cell
        .lengths()
        .iter()
        .any(|&length| !length.is_finite() || length <= 4. * max_radius)
    {
        return Err(AnalysisError::new("cell is too small for unique occluding images"));
    }
    let positions = system.particles().position;
    let radius = radii[site];
    let mut nearby = Vec::new();
    for (other, &other_radius) in radii.iter().enumerate() {
        let mut offset = positions[other] - positions[site];
        if !offset.iter().all(|v| v.is_finite()) {
            return Err(AnalysisError::new("nonfinite site or occluder position"));
        }
        system.cell.vector_image(&mut offset);
        if other != site && offset.norm2() < (radius + other_radius).powi(2) {
            nearby.push((offset, other_radius.powi(2)));
        }
    }
    let exposed = sphere_directions(SPHERE_POINTS)
        .into_iter()
        .filter(|direction| {
            let point = *direction * radius;
            nearby.iter().all(|&(center, r2)| (point - center).norm2() >= r2)
        })
        .count();
    Ok(4. * std::f64::consts::PI * radius.powi(2) * expanded_count(exposed, SPHERE_POINTS))
}

fn expanded_count(exposed: usize, points: usize) -> f64 {
    exposed as f64 / points as f64
}

fn expanded_radii(system: &System, probe: f64) -> Vec<f64> {
    (0..system.size())
        .map(|index| vdw_radius(atomic_number(system, index)) + probe)
        .collect()
}

fn sphere_directions(points: usize) -> Vec<Vector3D> {
    let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    (0..points)
        .map(|index| {
            let y = 1.0 - (2.0 * index as f64 + 1.0) / points as f64;
            let radius = (1.0 - y * y).max(0.0).sqrt();
            let theta = golden * index as f64;
            Vector3D::new(radius * theta.cos(), y, radius * theta.sin())
        })
        .collect()
}

struct Grid {
    origin: Vector3D,
    cell: f64,
    buckets: HashMap<(i32, i32, i32), Vec<usize>>,
}

impl Grid {
    fn new(system: &System, cell: f64) -> Grid {
        let mut origin = system.particles().position[0];
        for index in 1..system.size() {
            let position = system.particles().position[index];
            origin[0] = origin[0].min(position[0]);
            origin[1] = origin[1].min(position[1]);
            origin[2] = origin[2].min(position[2]);
        }
        let mut buckets: HashMap<(i32, i32, i32), Vec<usize>> = HashMap::new();
        let grid = Grid {
            origin,
            cell: cell.max(1.0e-6),
            buckets: HashMap::new(),
        };
        for index in 0..system.size() {
            let key = grid.key(system.particles().position[index]);
            buckets.entry(key).or_default().push(index);
        }
        Grid {
            origin: grid.origin,
            cell: grid.cell,
            buckets,
        }
    }

    fn key(&self, position: Vector3D) -> (i32, i32, i32) {
        let shifted = position - self.origin;
        (
            (shifted[0] / self.cell).floor() as i32,
            (shifted[1] / self.cell).floor() as i32,
            (shifted[2] / self.cell).floor() as i32,
        )
    }

    fn buried(&self, system: &System, expanded: &[f64], skip: usize, point: Vector3D) -> bool {
        let (ix, iy, iz) = self.key(point);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(bucket) = self.buckets.get(&(ix + dx, iy + dy, iz + dz)) else {
                        continue;
                    };
                    for &other in bucket {
                        if other == skip {
                            continue;
                        }
                        let reach = expanded[other];
                        if (point - system.particles().position[other]).norm2() < reach * reach {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }
}

#[cfg(test)]
mod periodic_tests {
    use super::*;
    use gumol_core::{Molecule, Particle, UnitCell};

    #[test]
    fn site_area_matches_isolated_buried_and_periodic_spherical_cap() {
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        system.add_molecule(Molecule::new(Particle::with_position("C", [0., 0., 0.].into())));
        let r = 1.70 + PROBE_RADIUS;
        let full = 4. * std::f64::consts::PI * r * r;
        assert!((periodic_site_area(&system, 0).unwrap() - full).abs() < 1e-12);
        system.add_molecule(Molecule::new(Particle::with_position("C", [28., 0., 0.].into())));
        let cap = 2. * std::f64::consts::PI * r * (r - 1.);
        let actual = periodic_site_area(&system, 0).unwrap();
        assert!((actual - (full - cap)).abs() < 2.);
        system.particles_mut().position[1][0] = -2.;
        assert_eq!(periodic_site_area(&system, 0).unwrap(), actual);
        system.particles_mut().position[1][0] = 0.;
        system.particles_mut().name[1] = "S".into();
        assert_eq!(periodic_site_area(&system, 0).unwrap(), 0.);
        system.cell = UnitCell::cubic(10.);
        assert!(periodic_site_area(&system, 0).is_err());
    }
}
