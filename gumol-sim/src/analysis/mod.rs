// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Selection-driven structural analysis.
//!
//! RMSD and RMSF are computed after a Kabsch fit of the named atoms. The fit
//! removes translation and rotation; a rigid motion is not a structural
//! change. Radius of gyration uses that same selection and is mass-weighted.
//! A hydrogen bond has donor–acceptor distance at most 3.5 Å and
//! donor–hydrogen–acceptor angle at least 120°. SASA is Shrake–Rupley with a
//! 1.4 Å probe. Distances are named atom pairs under the minimum image. Block
//! means use a 1 ns block unless the plan says otherwise.
//!
//! The Kabsch reference is the first frame the analysis sees. RMSF is the
//! fluctuation of the fitted coordinates about their mean, not the distance
//! from that first frame. Scalar block means are arithmetic means of the
//! samples whose times fall in the block, and a short final block is kept.

mod assembly;
mod element;
mod geometry;
mod hbond;
mod kabsch;
mod reconstruct;
mod sasa;
mod selection;

#[cfg(test)]
mod lattice_diagnostic;

pub use self::assembly::{AnchoredAssembly, AssemblyLink};
pub use self::geometry::{fitted_coordinates, fitted_rmsd, radius_of_gyration_at, BlockMean};
pub use self::hbond::{
    triplet_present as hbond_present, validate_triplet as validate_hbond_triplet,
};
pub use self::hbond::{MAX_DISTANCE as HBOND_MAX_DISTANCE, MIN_ANGLE_DEGREES as HBOND_MIN_ANGLE};
pub use self::reconstruct::WholeMolecule;
pub use self::sasa::periodic_site_area;
pub use self::sasa::PROBE_RADIUS;
pub use self::selection::SelectionQuery;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use gumol_core::{System, Vector3D};

use self::geometry::{block_means, pair_distance, radius_of_gyration};
use self::hbond::count as count_hbonds;
use self::sasa::{area as sasa_area, SPHERE_POINTS};

/// Failure to define or evaluate an analysis.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnalysisError {
    message: String,
}

impl AnalysisError {
    pub(crate) fn new(message: impl Into<String>) -> AnalysisError {
        AnalysisError {
            message: message.into(),
        }
    }
}

impl fmt::Display for AnalysisError {
    fn fmt(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(fmt, "{}", self.message)
    }
}

impl std::error::Error for AnalysisError {}

/// What one named column measures.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ObservableKind {
    /// Kabsch RMSD of a selection against the first frame, in Å.
    Rmsd {
        /// Selection name.
        selection: String,
    },
    /// Per-atom RMSF of a selection, written at the end rather than per frame.
    Rmsf {
        /// Selection name.
        selection: String,
    },
    /// Mass-weighted radius of gyration, in Å.
    Rg {
        /// Selection name.
        selection: String,
    },
    /// Shrake–Rupley area of the selection, in Å². Solvent outside the
    /// selection still occludes it.
    Sasa {
        /// Selection name.
        selection: String,
    },
    /// Count of hydrogen bonds with both heavy atoms in the selection.
    Hbonds {
        /// Selection name.
        selection: String,
    },
    /// Presence of one explicitly chosen donor–hydrogen–acceptor triplet.
    /// The fraction of sampled frames with value 1 is its geometric occupancy.
    HbondOccupancy {
        /// Zero-based donor atom index.
        donor: usize,
        /// Zero-based hydrogen atom index.
        hydrogen: usize,
        /// Zero-based acceptor atom index.
        acceptor: usize,
    },
    /// Minimum-image distance between two 0-based atom indexes, in Å.
    Distance {
        /// First atom.
        first: usize,
        /// Second atom.
        second: usize,
    },
}

/// A named observable.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Observable {
    /// Column name.
    pub name: String,
    /// Definition.
    pub kind: ObservableKind,
}

/// A complete analysis request. Times are in fs.
#[derive(Clone, Debug)]
pub struct AnalysisPlan {
    /// Nominal propagator timestep in fs, recorded as metadata. Analysis
    /// output requires the actual accumulated physical simulation time.
    pub timestep_fs: f64,
    /// Block length in fs; the parser's project default is 1 ns.
    pub block_fs: f64,
    /// Named selections.
    pub selections: Vec<SelectionQuery>,
    /// Columns, in the order they are written.
    pub observables: Vec<Observable>,
}

/// Selections and columns after matching them to one system.
#[derive(Clone, Debug)]
pub struct ResolvedAnalysis {
    /// Selection name to 0-based indexes.
    pub selections: BTreeMap<String, Vec<usize>>,
    /// Scalar columns, excluding RMSF.
    pub scalars: Vec<ResolvedScalar>,
    /// RMSF requests.
    pub fluctuations: Vec<ResolvedFluctuation>,
}

/// One scalar column.
#[derive(Clone, Debug)]
pub enum ResolvedScalar {
    /// Kabsch RMSD.
    Rmsd {
        /// Column name.
        name: String,
        /// Atoms.
        indices: Vec<usize>,
    },
    /// Radius of gyration.
    Rg {
        /// Column name.
        name: String,
        /// Atoms.
        indices: Vec<usize>,
    },
    /// Solvent-accessible area.
    Sasa {
        /// Column name.
        name: String,
        /// Atoms whose area is summed.
        indices: Vec<usize>,
    },
    /// Hydrogen-bond count.
    Hbonds {
        /// Column name.
        name: String,
        /// Atoms that may donate or accept.
        indices: Vec<usize>,
    },
    /// Per-frame 0/1 presence for one explicitly specified hydrogen bond.
    HbondOccupancy {
        /// Column name.
        name: String,
        /// Zero-based donor index.
        donor: usize,
        /// Zero-based hydrogen index.
        hydrogen: usize,
        /// Zero-based acceptor index.
        acceptor: usize,
    },
    /// Named pair distance.
    Distance {
        /// Column name.
        name: String,
        /// First atom.
        first: usize,
        /// Second atom.
        second: usize,
    },
}

/// One RMSF column group.
#[derive(Clone, Debug)]
pub struct ResolvedFluctuation {
    /// Column name.
    pub name: String,
    /// Selection name.
    pub selection: String,
    /// Atoms, in the order of the RMSF values.
    pub indices: Vec<usize>,
}

/// Match a plan to a system. An empty selection is an error.
pub fn resolve(plan: &AnalysisPlan, system: &System) -> Result<ResolvedAnalysis, AnalysisError> {
    if !(plan.timestep_fs.is_finite() && plan.timestep_fs > 0.0) {
        return Err(AnalysisError::new("analysis timestep must be positive"));
    }
    if !(plan.block_fs.is_finite() && plan.block_fs > 0.0) {
        return Err(AnalysisError::new("analysis block length must be positive"));
    }
    let mut selections = BTreeMap::new();
    for query in &plan.selections {
        if selections.contains_key(&query.name) {
            return Err(AnalysisError::new(format!("selection '{}' is repeated", query.name)));
        }
        let _ = selections.insert(query.name.clone(), query.resolve(system)?);
    }
    let mut scalars = Vec::new();
    let mut fluctuations = Vec::new();
    let mut names = BTreeSet::new();
    for observable in &plan.observables {
        if observable.name.is_empty() {
            return Err(AnalysisError::new("an observable needs a name"));
        }
        if !names.insert(observable.name.clone()) {
            return Err(AnalysisError::new(format!(
                "observable '{}' is repeated",
                observable.name
            )));
        }
        match &observable.kind {
            ObservableKind::Rmsd { selection } => scalars.push(ResolvedScalar::Rmsd {
                name: observable.name.clone(),
                indices: lookup(&selections, selection)?,
            }),
            ObservableKind::Rg { selection } => scalars.push(ResolvedScalar::Rg {
                name: observable.name.clone(),
                indices: lookup(&selections, selection)?,
            }),
            ObservableKind::Sasa { selection } => scalars.push(ResolvedScalar::Sasa {
                name: observable.name.clone(),
                indices: lookup(&selections, selection)?,
            }),
            ObservableKind::Hbonds { selection } => scalars.push(ResolvedScalar::Hbonds {
                name: observable.name.clone(),
                indices: lookup(&selections, selection)?,
            }),
            ObservableKind::HbondOccupancy {
                donor,
                hydrogen,
                acceptor,
            } => {
                hbond::validate_triplet(system, *donor, *hydrogen, *acceptor)?;
                scalars.push(ResolvedScalar::HbondOccupancy {
                    name: observable.name.clone(),
                    donor: *donor,
                    hydrogen: *hydrogen,
                    acceptor: *acceptor,
                });
            }
            ObservableKind::Rmsf { selection } => fluctuations.push(ResolvedFluctuation {
                name: observable.name.clone(),
                selection: selection.clone(),
                indices: lookup(&selections, selection)?,
            }),
            ObservableKind::Distance { first, second } => {
                if *first >= system.size() || *second >= system.size() {
                    return Err(AnalysisError::new(format!(
                        "distance '{}' uses an atom outside the system",
                        observable.name
                    )));
                }
                if first == second {
                    return Err(AnalysisError::new(format!(
                        "distance '{}' uses one atom twice",
                        observable.name
                    )));
                }
                scalars.push(ResolvedScalar::Distance {
                    name: observable.name.clone(),
                    first: *first,
                    second: *second,
                });
            }
        }
    }
    if scalars.is_empty() && fluctuations.is_empty() {
        return Err(AnalysisError::new("analysis has no observables"));
    }
    Ok(ResolvedAnalysis {
        selections,
        scalars,
        fluctuations,
    })
}

fn lookup(
    selections: &BTreeMap<String, Vec<usize>>,
    name: &str,
) -> Result<Vec<usize>, AnalysisError> {
    selections
        .get(name)
        .cloned()
        .ok_or_else(|| AnalysisError::new(format!("observable uses unknown selection '{name}'")))
}

/// Scalar values for one frame, in plan order. `reference` is the first frame.
pub fn scalars(
    system: &System,
    resolved: &ResolvedAnalysis,
    reference: &[Vector3D],
) -> Result<Vec<f64>, AnalysisError> {
    let current = checked_positions(system)?;
    let mut values = Vec::with_capacity(resolved.scalars.len());
    for column in &resolved.scalars {
        let value = match column {
            ResolvedScalar::Rmsd { indices, .. } => fitted_rmsd(&current, reference, indices)?,
            ResolvedScalar::Rg { indices, .. } => radius_of_gyration(system, indices)?,
            ResolvedScalar::Sasa { indices, .. } => {
                sasa_area(system, indices, PROBE_RADIUS, SPHERE_POINTS)?
            }
            ResolvedScalar::Hbonds { indices, .. } => count_hbonds(system, indices)? as f64,
            ResolvedScalar::HbondOccupancy {
                donor,
                hydrogen,
                acceptor,
                ..
            } => {
                if hbond::triplet_present(system, *donor, *hydrogen, *acceptor)? {
                    1.0
                } else {
                    0.0
                }
            }
            ResolvedScalar::Distance { first, second, .. } => pair_distance(
                &system.cell,
                system.particles().position[*first],
                system.particles().position[*second],
            ),
        };
        if !value.is_finite() {
            return Err(AnalysisError::new("analysis produced a non-finite scalar"));
        }
        values.push(value);
    }
    Ok(values)
}

/// Fitted selection coordinates for one RMSF group.
pub fn fluctuation_frame(
    system: &System,
    fluctuation: &ResolvedFluctuation,
    reference: &[Vector3D],
) -> Result<Vec<Vector3D>, AnalysisError> {
    let fitted = fitted_coordinates(&checked_positions(system)?, reference, &fluctuation.indices)?;
    if fitted.iter().any(|point| point.iter().any(|value| !value.is_finite())) {
        return Err(AnalysisError::new("analysis produced non-finite fitted coordinates"));
    }
    Ok(fitted)
}

pub use self::geometry::{block_means as blocks, fluctuation as rmsf};

fn positions(system: &System) -> Vec<Vector3D> {
    system.particles().position.to_vec()
}

fn checked_positions(system: &System) -> Result<Vec<Vector3D>, AnalysisError> {
    let positions = positions(system);
    if positions.iter().any(|point| point.iter().any(|value| !value.is_finite())) {
        return Err(AnalysisError::new("analysis positions must be finite"));
    }
    Ok(positions)
}

/// Copy of the current coordinates, used as the Kabsch reference.
pub fn reference_frame(system: &System) -> Vec<Vector3D> {
    positions(system)
}

/// Block means of already computed scalar rows. `times_fs[i]` is the time of `rows[i]`.
pub fn means(
    times_fs: &[f64],
    rows: &[Vec<f64>],
    block_fs: f64,
) -> Result<Vec<BlockMean>, AnalysisError> {
    block_means(times_fs, rows, block_fs)
}

#[cfg(test)]
mod tests;
