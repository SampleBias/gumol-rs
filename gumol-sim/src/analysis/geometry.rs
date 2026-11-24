// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Radius of gyration, named distances, fluctuations, and block means.

use gumol_core::{System, UnitCell, Vector3D};

use super::kabsch::align;
use super::AnalysisError;

/// Mass-weighted radius of gyration of `indices`, in Å.
///
/// The positions are the stored coordinates. The selection is treated as one
/// unwrapped group, which is the radius of gyration of a molecule that has
/// not been split across the cell.
pub fn radius_of_gyration(system: &System, indices: &[usize]) -> Result<f64, AnalysisError> {
    radius_of_gyration_at(system.particles().position, system.particles().mass, indices)
}

/// Mass-weighted radius in Å for explicitly imaged positions and Amber-order masses.
pub fn radius_of_gyration_at(
    positions: &[Vector3D],
    masses: &[f64],
    indices: &[usize],
) -> Result<f64, AnalysisError> {
    if positions.len() != masses.len() || indices.iter().any(|&i| i >= positions.len()) {
        return Err(AnalysisError::new("inconsistent radius-of-gyration selection or masses"));
    }
    if indices.is_empty() {
        return Err(AnalysisError::new("radius of gyration needs at least one atom"));
    }
    let mut weight = 0.0;
    let mut center = Vector3D::zero();
    for &index in indices {
        let mass = masses[index];
        if !mass.is_finite() || mass < 0.0 {
            return Err(AnalysisError::new(format!("atom {index} has an invalid mass")));
        }
        weight += mass;
        center += positions[index] * mass;
    }
    if weight <= 0.0 {
        return Err(AnalysisError::new("radius of gyration needs a positive total mass"));
    }
    center /= weight;
    let mut second = 0.0;
    for &index in indices {
        let mass = masses[index];
        second += mass * (positions[index] - center).norm2();
    }
    let rg = (second / weight).sqrt();
    if !rg.is_finite() {
        return Err(AnalysisError::new("nonfinite radius of gyration"));
    }
    Ok(rg)
}

/// Minimum-image distance between two atoms, in Å.
pub fn pair_distance(cell: &UnitCell, first: Vector3D, second: Vector3D) -> f64 {
    cell.distance(&first, &second)
}

/// RMSF of atoms already aligned into one frame, in Å.
///
/// `samples[frame][atom]` is the fitted position. The mean is the average of
/// those fitted positions, and the RMSF is the root-mean-square distance from
/// that mean. This is the fluctuation, not the distance from the reference.
pub fn fluctuation(samples: &[Vec<Vector3D>]) -> Result<Vec<f64>, AnalysisError> {
    if samples.is_empty() || samples[0].is_empty() {
        return Err(AnalysisError::new("RMSF needs at least one frame and one atom"));
    }
    let atoms = samples[0].len();
    let mut mean = vec![Vector3D::zero(); atoms];
    for frame in samples {
        if frame.len() != atoms {
            return Err(AnalysisError::new("RMSF frames do not have the same atoms"));
        }
        for (atom, position) in frame.iter().enumerate() {
            mean[atom] += *position;
        }
    }
    let frames = samples.len() as f64;
    for position in &mut mean {
        *position /= frames;
    }
    let mut result = vec![0.0; atoms];
    for frame in samples {
        for (atom, position) in frame.iter().enumerate() {
            result[atom] += (*position - mean[atom]).norm2();
        }
    }
    for value in &mut result {
        *value = (*value / frames).sqrt();
    }
    Ok(result)
}

/// Fitted RMSD of the current positions against `reference`, in Å.
pub fn fitted_rmsd(
    current: &[Vector3D],
    reference: &[Vector3D],
    indices: &[usize],
) -> Result<f64, AnalysisError> {
    let mobile = gather(current, indices)?;
    let target = gather(reference, indices)?;
    Ok(align(&mobile, &target)?.rmsd)
}

/// Selection coordinates after fitting `current` onto `reference`.
pub fn fitted_coordinates(
    current: &[Vector3D],
    reference: &[Vector3D],
    indices: &[usize],
) -> Result<Vec<Vector3D>, AnalysisError> {
    let mobile = gather(current, indices)?;
    let target = gather(reference, indices)?;
    Ok(align(&mobile, &target)?.coordinates)
}

pub fn gather(positions: &[Vector3D], indices: &[usize]) -> Result<Vec<Vector3D>, AnalysisError> {
    let mut gathered = Vec::with_capacity(indices.len());
    for &index in indices {
        let Some(position) = positions.get(index) else {
            return Err(AnalysisError::new(format!("atom index {index} is outside the system")));
        };
        gathered.push(*position);
    }
    Ok(gathered)
}

/// One block of a uniformly interpreted time series.
#[derive(Clone, Debug)]
pub struct BlockMean {
    /// Start of the block, in fs.
    pub start_fs: f64,
    /// End of the block, in fs. The interval is half-open.
    pub end_fs: f64,
    /// Samples whose times fell in the block, including a short final block.
    pub samples: usize,
    /// Arithmetic mean of each observable inside the block.
    pub means: Vec<f64>,
}

/// Arithmetic means of samples in successive blocks of length `block_fs`.
///
/// A sample at time `t` belongs to block `floor(t / block_fs)`. A trailing
/// block with fewer samples is kept; `samples` shows that it is short.
pub fn block_means(
    times_fs: &[f64],
    rows: &[Vec<f64>],
    block_fs: f64,
) -> Result<Vec<BlockMean>, AnalysisError> {
    if !(block_fs.is_finite() && block_fs > 0.0) {
        return Err(AnalysisError::new("block length must be positive"));
    }
    if times_fs.len() != rows.len() {
        return Err(AnalysisError::new("each analysis sample needs one time"));
    }
    if rows.is_empty() {
        return Ok(Vec::new());
    }
    let width = rows[0].len();
    let mut grouped: Vec<(usize, Vec<Vec<f64>>)> = Vec::new();
    for (time, row) in times_fs.iter().zip(rows) {
        if !time.is_finite() || *time < 0.0 {
            return Err(AnalysisError::new("sample times must be finite and non-negative"));
        }
        if row.len() != width {
            return Err(AnalysisError::new("analysis samples do not have the same columns"));
        }
        let bucket = (*time / block_fs).floor() as usize;
        if grouped.last().map(|(index, _)| *index) != Some(bucket) {
            grouped.push((bucket, Vec::new()));
        }
        grouped.last_mut().expect("bucket was just inserted").1.push(row.clone());
    }
    let mut blocks = Vec::with_capacity(grouped.len());
    for (bucket, rows) in grouped {
        let mut means = vec![0.0; width];
        for row in &rows {
            for (column, value) in row.iter().enumerate() {
                means[column] += *value;
            }
        }
        let count = rows.len() as f64;
        for value in &mut means {
            *value /= count;
        }
        blocks.push(BlockMean {
            start_fs: bucket as f64 * block_fs,
            end_fs: (bucket as f64 + 1.0) * block_fs,
            samples: rows.len(),
            means,
        });
    }
    Ok(blocks)
}
