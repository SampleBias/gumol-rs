//! Mutable spatial bins for finite-cutoff trial moves, including unbounded space.
use crate::{UnitCell, Vector3D};
use std::collections::HashMap;

/// Bin counts based on face separations, so a cutoff sphere spans at most
/// one neighboring bin per fractional axis, including skewed cells.
pub(super) fn dimensions(cell: &UnitCell, cutoff: f64) -> [usize; 3] {
    if cell.is_infinite() {
        return [1; 3];
    }
    let inverse = cell.matrix().inverse();
    std::array::from_fn(|i| {
        let reciprocal_norm = (0..3).map(|j| inverse[i][j].powi(2)).sum::<f64>().sqrt();
        (1.0 / (reciprocal_norm * cutoff)).floor().clamp(1.0, f64::from(i32::MAX)) as usize
    })
}

pub(super) struct SpatialBins {
    cell: UnitCell,
    cutoff: f64,
    dimensions: [usize; 3],
    buckets: HashMap<[i64; 3], Vec<usize>>,
    keys: Vec<[i64; 3]>,
}

impl SpatialBins {
    pub fn new(cell: UnitCell, positions: &[Vector3D], cutoff: f64) -> Self {
        let mut bins = Self {
            cell,
            cutoff,
            dimensions: dimensions(&cell, cutoff),
            buckets: HashMap::new(),
            keys: Vec::with_capacity(positions.len()),
        };
        for (atom, position) in positions.iter().enumerate() {
            let key = bins.key(position);
            bins.keys.push(key);
            bins.buckets.entry(key).or_default().push(atom);
        }
        bins
    }

    fn key(&self, position: &Vector3D) -> [i64; 3] {
        if self.cell.is_infinite() {
            std::array::from_fn(|i| (position[i] / self.cutoff).floor() as i64)
        } else {
            let fractional = self.cell.fractional(position);
            std::array::from_fn(|i| {
                ((fractional[i].rem_euclid(1.0) * self.dimensions[i] as f64) as usize)
                    .min(self.dimensions[i] - 1) as i64
            })
        }
    }

    pub fn candidates(&self, position: &Vector3D) -> Vec<usize> {
        let center = self.key(position);
        let mut keys = Vec::with_capacity(27);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let mut key = [center[0] + dx, center[1] + dy, center[2] + dz];
                    if !self.cell.is_infinite() {
                        for (i, k) in key.iter_mut().enumerate() {
                            *k = k.rem_euclid(self.dimensions[i] as i64);
                        }
                    }
                    keys.push(key);
                }
            }
        }
        keys.sort_unstable();
        keys.dedup();
        let mut atoms = Vec::new();
        for key in keys {
            if let Some(bucket) = self.buckets.get(&key) {
                atoms.extend_from_slice(bucket);
            }
        }
        atoms.sort_unstable();
        atoms
    }

    pub fn move_atom(&mut self, atom: usize, position: &Vector3D) {
        let old = self.keys[atom];
        let new = self.key(position);
        if old == new {
            return;
        }
        let bucket = self.buckets.get_mut(&old).expect("indexed atom");
        let index = bucket.iter().position(|&i| i == atom).expect("indexed atom");
        let _ = bucket.swap_remove(index);
        if bucket.is_empty() {
            let _ = self.buckets.remove(&old);
        }
        self.buckets.entry(new).or_default().push(atom);
        self.keys[atom] = new;
    }
}
