// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Shrake–Rupley solvent-accessible surface area.
//!
//! Points are placed on a sphere of radius `vdw + probe` around each selected
//! atom. A point is buried when it lies inside another atom's expanded sphere.
//! Every atom in the system can bury a point, including solvent that is not
//! part of the reported selection. The reported area is the sum over the
//! selection only. The probe radius used for the manuscript is 1.4 Å.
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
