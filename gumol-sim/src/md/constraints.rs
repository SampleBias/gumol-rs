// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Holonomic bond constraints for a 2 fs production step.
//!
//! Symmetric three-site water is reset by a Newton solve of the three
//! Miyamoto–Kollman multipliers. The correction from the unconstrained
//! coordinates lies along the bonds at the start of the step, and the O–H and
//! H–H distances are the target geometry. Converged SHAKE satisfies the same
//! equations; the water step solves them together. Every other bond to
//! hydrogen uses SHAKE for positions and RATTLE for velocities. See Miyamoto
//! and Kollman, J. Comput. Chem. 13, 952–962 (1992) and Ryckaert, Ciccotti,
//! and Berendsen, J. Comput. Phys. 23, 327–341 (1977).

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::sync::atomic::{AtomicU64, Ordering};

use log_once::warn_once;
use rayon::prelude::*;

use gumol_core::sys::{BondConstraintDesc, ConstraintTopologyDesc, WaterConstraintDesc};
use gumol_core::{Angle, Bond, CellShape, Matrix3, System, UnitCell, Vector3D};

use crate::SimulationError;

static NEXT_CONSTRAINT_MODEL_ID: AtomicU64 = AtomicU64::new(1);
const PARALLEL_VECTOR_THRESHOLD: usize = 4096;

/// Precomputed minimum-image helper avoiding inner-loop FP64 divisions on
/// orthorhombic boxes while falling back to exact `UnitCell::vector_image` for
/// triclinic and infinite cells.
#[derive(Clone, Copy)]
enum FastPbc {
    Orthorhombic { lengths: [f64; 3], inv: [f64; 3] },
    General(UnitCell),
}

impl FastPbc {
    #[inline]
    fn from_cell(cell: &UnitCell) -> Self {
        if cell.shape() == CellShape::Orthorhombic {
            let l = cell.lengths();
            if l[0] > 1e-10
                && l[1] > 1e-10
                && l[2] > 1e-10
                && l[0].is_finite()
                && l[1].is_finite()
                && l[2].is_finite()
            {
                return Self::Orthorhombic {
                    lengths: [l[0], l[1], l[2]],
                    inv: [1.0 / l[0], 1.0 / l[1], 1.0 / l[2]],
                };
            }
        }
        Self::General(*cell)
    }

    #[inline]
    fn wrap(&self, mut delta: Vector3D) -> Vector3D {
        match *self {
            Self::Orthorhombic { lengths, inv } => {
                delta[0] -= (delta[0] * inv[0]).round() * lengths[0];
                delta[1] -= (delta[1] * inv[1]).round() * lengths[1];
                delta[2] -= (delta[2] * inv[2]).round() * lengths[2];
                delta
            }
            Self::General(cell) => {
                cell.vector_image(&mut delta);
                delta
            }
        }
    }
}

/// Mass at or below which an atom is treated as hydrogen.
///
/// Protium and deuterium are included. Helium and heavier elements are not.
const HYDROGEN_MASS_LIMIT: f64 = 2.1;
/// Relative tolerance for calling the two O–H lengths and the two hydrogen
/// masses equal, which is the SETTLE case. Anything looser uses SHAKE.
const SETTLE_MATCH: f64 = 1e-4;
const SHAKE_TOLERANCE: f64 = 1e-10;
const SHAKE_MAX_ITERATIONS: usize = 100;
const RADIAL_VELOCITY_TOLERANCE: f64 = 1e-12;
/// Approved maximum relative distance error after each position projection.
const POSITION_MONITOR_TOLERANCE: f64 = 1e-4;

/// Audit of all active constrained distances at a completed integration step.
#[derive(Clone, Copy, Debug)]
pub struct ConstraintGeometry {
    /// Number of distances checked, including the H–H distance in rigid water.
    pub distances: usize,
    /// Largest absolute distance error divided by its positive target distance.
    pub maximum_relative_error: f64,
    /// Maximum permitted relative error.
    pub tolerance: f64,
}

/// A fixed constraint model for auditing unrounded, completed-step coordinates.
///
/// Construction does not project coordinates. Targets come from the current
/// bond and angle potentials; callers must keep these potentials unchanged.
/// Particle identities, masses and connectivity are verified via O(1)
/// `topology_revision` matching, falling back to full structural fingerprinting
/// whenever the revision advances.
pub struct ConstraintMonitor {
    model: ConstraintModel,
    structure: String,
    verified_revision: AtomicU64,
}

impl ConstraintMonitor {
    /// Capture the hydrogen-bond and three-site water constraint targets.
    pub fn hydrogen_bonds(system: &System) -> Result<Self, String> {
        Ok(Self {
            model: ConstraintModel::hydrogen_bonds(system),
            structure: crate::recovery::structural_fingerprint(system)?,
            verified_revision: AtomicU64::new(system.topology_revision()),
        })
    }

    /// Return sorted zero-based atom pairs and their target distances in Å.
    pub fn targets(&self) -> Vec<(usize, usize, f64)> {
        let mut targets = self.model.bonds.clone();
        for water in &self.model.waters {
            targets.extend(water_distances(water));
        }
        let mut targets: Vec<_> =
            targets.into_iter().map(|c| (c.i.min(c.j), c.i.max(c.j), c.distance)).collect();
        targets.sort_by_key(|&(i, j, _)| (i, j));
        targets
    }

    /// Check every distance using the current cell and in-memory coordinates.
    pub fn inspect(&self, system: &System) -> Result<ConstraintGeometry, String> {
        let current_rev = system.topology_revision();
        if current_rev != self.verified_revision.load(Ordering::Relaxed) {
            if crate::recovery::structural_fingerprint(system)? != self.structure {
                return Err("constraint monitor particle identities or topology changed".into());
            }
            self.verified_revision.store(current_rev, Ordering::Relaxed);
        }
        if let (Some(provider), Some(desc)) = (system.force_provider(), self.model.desc.as_ref()) {
            if let Ok(Some(maximum_relative_error)) = provider.monitor_constraints(
                desc,
                &system.cell,
                system.particles().position,
                POSITION_MONITOR_TOLERANCE,
            ) {
                return Ok(ConstraintGeometry {
                    distances: self.model.frozen(),
                    maximum_relative_error,
                    tolerance: POSITION_MONITOR_TOLERANCE,
                });
            }
        }
        let maximum_relative_error =
            self.model.monitor_positions(&system.cell, system.particles().position)?;
        Ok(ConstraintGeometry {
            distances: self.model.frozen(),
            maximum_relative_error,
            tolerance: POSITION_MONITOR_TOLERANCE,
        })
    }
}

/// Which distances an integrator constrains.
///
/// The default is unconstrained motion. Turning constraints on does not change
/// the timestep; a 2 fs production step is selected in the input.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConstraintPolicy {
    /// Integrate every bond as flexible.
    None,
    /// Constrain bonds to hydrogen and the geometry of symmetric three-site water.
    ///
    /// A molecule of three atoms with two equal bonds from a heavy atom to two
    /// hydrogens of equal mass is constrained with SETTLE. Every other bond
    /// that touches an atom of mass at most 2.1 u, including an asymmetric
    /// water, is constrained with SHAKE. Velocities are projected with RATTLE.
    /// After each position projection, every constrained distance is checked
    /// against a maximum relative error of `1e-4`; a failure stops the run.
    HydrogenBonds,
}

pub(crate) enum GpuConstraintSpec<'a> {
    Unconstrained,
    Device(&'a ConstraintTopologyDesc, f64, f64, f64),
    Unsupported,
}

/// Candidate step-averaged constraint virial from position and velocity
/// projection impulses. This is a fixed-cell diagnostic, not system pressure.
#[derive(Clone, Copy, Debug)]
pub struct ConstraintImpulseDiagnostic {
    /// Integration timestep, in femtoseconds.
    pub timestep_fs: f64,
    /// Position-projection contribution, in internal energy units.
    pub position_virial: Matrix3,
    /// Velocity-projection contribution, in internal energy units.
    pub velocity_virial: Matrix3,
    /// Sum of both contributions, in internal energy units.
    pub step_average_virial: Matrix3,
}

#[derive(Default)]
struct ProjectionMoments {
    scaled_cell: bool,
    reference_cell: Option<UnitCell>,
    reference_structure: Option<String>,
    verified_revision: Option<u64>,
    constrained_mask: Vec<bool>,
    mask_ready: bool,
    vel_correction: Vec<Vector3D>,
    error: Option<String>,
    position: Option<Result<Matrix3, String>>,
    velocity: Option<Result<Matrix3, String>>,
}

impl ProjectionMoments {
    fn ensure_constrained_mask(&mut self, model: &ConstraintModel, natoms: usize) -> &[bool] {
        if !self.mask_ready || self.constrained_mask.len() != natoms {
            self.constrained_mask.clear();
            self.constrained_mask.resize(natoms, false);
            for w in &model.waters {
                if w.oxygen < natoms {
                    self.constrained_mask[w.oxygen] = true;
                }
                if w.hydrogen_a < natoms {
                    self.constrained_mask[w.hydrogen_a] = true;
                }
                if w.hydrogen_b < natoms {
                    self.constrained_mask[w.hydrogen_b] = true;
                }
            }
            for b in &model.bonds {
                if b.i < natoms {
                    self.constrained_mask[b.i] = true;
                }
                if b.j < natoms {
                    self.constrained_mask[b.j] = true;
                }
            }
            self.mask_ready = true;
        }
        &self.constrained_mask
    }
}

#[derive(Clone, Copy)]
struct DistanceConstraint {
    i: usize,
    j: usize,
    distance: f64,
}

#[derive(Clone, Copy)]
struct SettledWater {
    oxygen: usize,
    hydrogen_a: usize,
    hydrogen_b: usize,
    oxygen_hydrogen: f64,
    hydrogen_hydrogen: f64,
    mass_oxygen: f64,
    mass_hydrogen: f64,
}

enum ThreeSite {
    Settle(SettledWater),
    Shake([DistanceConstraint; 3]),
}

struct SpanBondGroup {
    base: usize,
    len: usize,
    /// Independent connected-component clusters within `[base..base+len)`,
    /// with atom indices shifted by `-base`.
    clusters: Vec<Vec<DistanceConstraint>>,
}

struct ConstraintModel {
    waters: Vec<SettledWater>,
    bonds: Vec<DistanceConstraint>,
    /// Strictly disjoint atom-index spans for safe parallel CPU SHAKE/RATTLE,
    /// built from connected H-bond components (splitting large proteins into
    /// independent X-H / X-H2 / X-H3 clusters).
    span_groups: Vec<SpanBondGroup>,
    contiguous_water_start: Option<usize>,
    /// Plain-data CSR description of disjoint water and bond clusters for GPU offload.
    desc: Option<ConstraintTopologyDesc>,
}

impl ConstraintModel {
    fn hydrogen_bonds(system: &System) -> ConstraintModel {
        let mut model = ConstraintModel {
            waters: Vec::new(),
            bonds: Vec::new(),
            span_groups: Vec::new(),
            contiguous_water_start: None,
            desc: None,
        };
        for molecule in system.molecules() {
            model.add_molecule(system, molecule.bonds(), molecule.angles(), molecule.size());
        }
        if model.waters.len() >= 64 {
            let start = model.waters[0].oxygen;
            let end = start + 3 * model.waters.len();
            let contiguous = model.waters.iter().enumerate().all(|(idx, w)| {
                let base = start + 3 * idx;
                w.oxygen == base && w.hydrogen_a == base + 1 && w.hydrogen_b == base + 2
            }) && model
                .bonds
                .iter()
                .all(|b| (b.i < start || b.i >= end) && (b.j < start || b.j >= end));
            if contiguous {
                model.contiguous_water_start = Some(start);
            }
        }
        model.build_clusters_and_desc(system);
        model
    }

    fn build_clusters_and_desc(&mut self, system: &System) {
        // Decompose `self.bonds` into deterministic disjoint connected components.
        let mut atom_to_bonds: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (bond_idx, b) in self.bonds.iter().enumerate() {
            atom_to_bonds.entry(b.i).or_default().push(bond_idx);
            atom_to_bonds.entry(b.j).or_default().push(bond_idx);
        }

        let mut bond_visited = vec![false; self.bonds.len()];
        let mut components: Vec<(usize, usize, Vec<usize>)> = Vec::new();
        let mut queue: Vec<usize> = Vec::new();

        for (&start_atom, start_bonds) in &atom_to_bonds {
            if start_bonds.iter().all(|&b| bond_visited[b]) {
                continue;
            }
            let mut comp_bonds = Vec::new();
            let mut min_atom = start_atom;
            let mut max_atom = start_atom;
            queue.clear();
            queue.push(start_atom);

            let mut head = 0;
            while head < queue.len() {
                let u = queue[head];
                head += 1;
                if let Some(incident) = atom_to_bonds.get(&u) {
                    for &b_idx in incident {
                        if bond_visited[b_idx] {
                            continue;
                        }
                        bond_visited[b_idx] = true;
                        comp_bonds.push(b_idx);
                        let b = self.bonds[b_idx];
                        let other = if b.i == u { b.j } else { b.i };
                        min_atom = min_atom.min(other);
                        max_atom = max_atom.max(other);
                        queue.push(other);
                    }
                }
            }
            comp_bonds.sort_unstable();
            components.push((min_atom, max_atom, comp_bonds));
        }

        // Build strictly disjoint CPU slice groups by coalescing any overlapping
        // `[min_atom..=max_atom]` intervals in sorted `min_atom` order.
        components.sort_unstable_by_key(|&(min_a, max_a, _)| (min_a, max_a));
        for &(min_a, max_a, ref b_indices) in &components {
            if let Some(last) = self.span_groups.last_mut() {
                let last_end = last.base + last.len;
                if min_a < last_end {
                    let new_end = last_end.max(max_a + 1);
                    last.len = new_end - last.base;
                    let base = last.base;
                    last.clusters.push(
                        b_indices
                            .iter()
                            .map(|&idx| {
                                let b = self.bonds[idx];
                                DistanceConstraint {
                                    i: b.i - base,
                                    j: b.j - base,
                                    distance: b.distance,
                                }
                            })
                            .collect(),
                    );
                    continue;
                }
            }
            let base = min_a;
            let len = max_a + 1 - min_a;
            let local = b_indices
                .iter()
                .map(|&idx| {
                    let b = self.bonds[idx];
                    DistanceConstraint {
                        i: b.i - base,
                        j: b.j - base,
                        distance: b.distance,
                    }
                })
                .collect();
            self.span_groups.push(SpanBondGroup {
                base,
                len,
                clusters: vec![local],
            });
        }

        // Build flat CSR topology descriptor for optional GPU offload.
        let natoms = system.size();
        if natoms <= u32::MAX as usize && self.bonds.len() <= u32::MAX as usize {
            let masses = system.particles().mass;
            let waters: Vec<WaterConstraintDesc> = self
                .waters
                .iter()
                .map(|w| WaterConstraintDesc {
                    oxygen: w.oxygen as u32,
                    hydrogen_a: w.hydrogen_a as u32,
                    hydrogen_b: w.hydrogen_b as u32,
                    oxygen_hydrogen: w.oxygen_hydrogen,
                    hydrogen_hydrogen: w.hydrogen_hydrogen,
                    inv_mass_oxygen: 1.0 / w.mass_oxygen,
                    inv_mass_hydrogen: 1.0 / w.mass_hydrogen,
                })
                .collect();

            let mut flat_bonds = Vec::with_capacity(self.bonds.len());
            let mut cluster_offsets = Vec::with_capacity(components.len() + 1);
            cluster_offsets.push(0_u32);
            for (_, _, b_indices) in &components {
                for &idx in b_indices {
                    let b = self.bonds[idx];
                    flat_bonds.push(BondConstraintDesc {
                        i: b.i as u32,
                        j: b.j as u32,
                        distance: b.distance,
                        inv_mass_i: 1.0 / masses[b.i],
                        inv_mass_j: 1.0 / masses[b.j],
                    });
                }
                cluster_offsets.push(flat_bonds.len() as u32);
            }
            debug_assert_eq!(flat_bonds.len(), self.bonds.len());
            self.desc = Some(ConstraintTopologyDesc {
                topology_revision: NEXT_CONSTRAINT_MODEL_ID.fetch_add(1, Ordering::Relaxed),
                natoms,
                waters,
                bonds: flat_bonds,
                cluster_offsets,
            });
        }
    }

    fn add_molecule(
        &mut self,
        system: &System,
        bonds: &std::collections::HashSet<Bond>,
        angles: &std::collections::HashSet<Angle>,
        size: usize,
    ) {
        let mut light_bonds: Vec<Bond> = bonds
            .iter()
            .copied()
            .filter(|bond| light_atom(system, bond.i(), bond.j()).is_some())
            .collect();
        // HashSet iteration must not choose the SHAKE order or SETTLE hydrogen order.
        light_bonds.sort_unstable_by_key(|bond| (bond.i(), bond.j()));
        if size == 3 && bonds.len() == 2 && light_bonds.len() == 2 {
            if let Some(site) = three_site(system, angles, light_bonds[0], light_bonds[1]) {
                match site {
                    ThreeSite::Settle(water) => self.waters.push(water),
                    ThreeSite::Shake(constraints) => self.bonds.extend(constraints),
                }
                return;
            }
        }
        for bond in light_bonds {
            self.bonds.push(distance_constraint(system, bond.i(), bond.j()));
        }
    }

    fn frozen(&self) -> usize {
        self.waters.len() * 3 + self.bonds.len()
    }

    fn is_empty(&self) -> bool {
        self.waters.is_empty() && self.bonds.is_empty()
    }

    /// Parallel zero-allocation fast path for `projection_moment` using the precomputed
    /// disjoint rigid-water triangles and connected bond clusters (`self.desc.is_some()`).
    /// Preserves every validation check and deterministic summation order.
    fn projection_moment_fast(
        &self,
        cell: &UnitCell,
        positions: &[Vector3D],
        masses: &[f64],
        corrections: &[Vector3D],
        constrained_mask: &[bool],
    ) -> Result<Matrix3, String> {
        let count = positions.len();
        if self.desc.is_none() || constrained_mask.len() != count {
            return self.projection_moment(cell, positions, masses, corrections);
        }
        if cell.shape() != CellShape::Orthorhombic {
            return Err("constraint impulse diagnostic requires an orthorhombic cell".into());
        }
        let lengths = cell.lengths();
        if (0..3).any(|axis| !lengths[axis].is_finite() || lengths[axis] <= 0.0) {
            return Err(
                "constraint impulse diagnostic requires finite positive cell lengths".into()
            );
        }
        if masses.len() != count || corrections.len() != count {
            return Err("constraint impulse diagnostic particle counts differ".into());
        }

        // Verify no unconstrained atom moved during projection.
        if let Some(bad) = (0..count)
            .into_par_iter()
            .find_first(|&i| !constrained_mask[i] && (0..3).any(|axis| corrections[i][axis] != 0.0))
        {
            return Err(format!("unconstrained atom {bad} changed during constraint projection"));
        }

        let check_atom = |i: usize| -> Result<(), String> {
            if !masses[i].is_finite()
                || masses[i] <= 0.0
                || (0..3).any(|axis| {
                    !positions[i][axis].is_finite() || !corrections[i][axis].is_finite()
                })
            {
                return Err(format!("invalid constraint impulse data at atom {i}"));
            }
            Ok(())
        };
        let check_ambiguous = |delta: Vector3D| -> Result<(), String> {
            if (0..3).any(|axis| (delta[axis].abs() - lengths[axis] * 0.5).abs() <= 1e-8) {
                return Err("constraint image is ambiguous at half the cell length".into());
            }
            Ok(())
        };

        // 1. Disjoint 3-site rigid water triangles evaluated in parallel chunks, summed deterministically.
        let water_chunks: Vec<Matrix3> = self
            .waters
            .par_chunks(512)
            .map(|chunk| -> Result<Matrix3, String> {
                let mut local = Matrix3::zero();
                for w in chunk {
                    let o = w.oxygen;
                    let h1 = w.hydrogen_a;
                    let h2 = w.hydrogen_b;
                    check_atom(o)?;
                    check_atom(h1)?;
                    check_atom(h2)?;

                    let d_oh1 = wrapped(cell, positions[h1] - positions[o]);
                    let d_oh2 = wrapped(cell, positions[h2] - positions[o]);
                    let d_h1h2 = wrapped(cell, positions[h2] - positions[h1]);
                    check_ambiguous(d_oh1)?;
                    check_ambiguous(d_oh2)?;
                    check_ambiguous(d_h1h2)?;
                    if ((d_oh1 + d_h1h2) - d_oh2).norm() > 1e-8 {
                        return Err("constraint image cycle is inconsistent".into());
                    }

                    let imp_o = corrections[o] * masses[o];
                    let imp_h1 = corrections[h1] * masses[h1];
                    let imp_h2 = corrections[h2] * masses[h2];
                    let net = imp_o + imp_h1 + imp_h2;
                    let total = imp_o.norm() + imp_h1.norm() + imp_h2.norm();
                    if net.norm() > 1e-10 * (1.0 + total) {
                        return Err(
                            "constraint projection does not conserve component momentum".into()
                        );
                    }
                    // `img_o = 0`, `img_h1 = d_oh1`, `img_h2 = d_oh2`.
                    local += imp_h1.tensorial(&d_oh1) + imp_h2.tensorial(&d_oh2);
                }
                Ok(local)
            })
            .collect::<Result<Vec<_>, _>>()?;

        // 2. Disjoint non-water bond clusters evaluated in parallel across span groups.
        let group_results: Vec<Matrix3> = self
            .span_groups
            .par_iter()
            .map(|group| -> Result<Matrix3, String> {
                let mut local = Matrix3::zero();
                let mut edges: Vec<Vec<usize>> = vec![Vec::new(); group.len];
                for cluster in &group.clusters {
                    for b in cluster {
                        edges[b.i].push(b.j);
                        edges[b.j].push(b.i);
                    }
                }
                let mut visited = vec![false; group.len];
                let mut images = vec![Vector3D::zero(); group.len];
                let mut stack = Vec::new();
                for start in 0..group.len {
                    if visited[start] || edges[start].is_empty() {
                        continue;
                    }
                    visited[start] = true;
                    images[start] = Vector3D::zero();
                    stack.clear();
                    stack.push(start);
                    let mut net = Vector3D::zero();
                    let mut total = 0.0;
                    while let Some(u) = stack.pop() {
                        let gi = group.base + u;
                        check_atom(gi)?;
                        let impulse = corrections[gi] * masses[gi];
                        net += impulse;
                        total += impulse.norm();
                        local += impulse.tensorial(&images[u]);
                        for &v in &edges[u] {
                            let gj = group.base + v;
                            let delta = wrapped(cell, positions[gj] - positions[gi]);
                            check_ambiguous(delta)?;
                            let candidate = images[u] + delta;
                            if visited[v] {
                                if (candidate - images[v]).norm() > 1e-8 {
                                    return Err("constraint image cycle is inconsistent".into());
                                }
                            } else {
                                images[v] = candidate;
                                visited[v] = true;
                                stack.push(v);
                            }
                        }
                    }
                    if net.norm() > 1e-10 * (1.0 + total) {
                        return Err(
                            "constraint projection does not conserve component momentum".into()
                        );
                    }
                }
                Ok(local)
            })
            .collect::<Result<Vec<_>, _>>()?;

        let mut result = Matrix3::zero();
        for m in water_chunks {
            result += m;
        }
        for m in group_results {
            result += m;
        }
        Ok(result)
    }

    /// Form a translation-invariant moment of mass-weighted projection
    /// displacements, unwrapping each connected constraint component.
    fn projection_moment(
        &self,
        cell: &UnitCell,
        positions: &[Vector3D],
        masses: &[f64],
        corrections: &[Vector3D],
    ) -> Result<Matrix3, String> {
        if cell.shape() != CellShape::Orthorhombic {
            return Err("constraint impulse diagnostic requires an orthorhombic cell".into());
        }
        let lengths = cell.lengths();
        if (0..3).any(|axis| !lengths[axis].is_finite() || lengths[axis] <= 0.0) {
            return Err(
                "constraint impulse diagnostic requires finite positive cell lengths".into()
            );
        }
        let count = positions.len();
        if masses.len() != count || corrections.len() != count {
            return Err("constraint impulse diagnostic particle counts differ".into());
        }
        let mut edges = vec![Vec::new(); count];
        let mut add = |constraint: DistanceConstraint| {
            edges[constraint.i].push(constraint.j);
            edges[constraint.j].push(constraint.i);
        };
        for water in &self.waters {
            for constraint in water_distances(water) {
                add(constraint);
            }
        }
        for &constraint in &self.bonds {
            add(constraint);
        }
        for i in 0..count {
            if edges[i].is_empty() && (0..3).any(|axis| corrections[i][axis] != 0.0) {
                return Err(format!("unconstrained atom {i} changed during constraint projection"));
            }
        }
        let mut visited = vec![false; count];
        let mut images = vec![Vector3D::zero(); count];
        let mut result = Matrix3::zero();
        for start in 0..count {
            if visited[start] || edges[start].is_empty() {
                continue;
            }
            visited[start] = true;
            let mut stack = vec![start];
            let mut net = Vector3D::zero();
            let mut total = 0.0;
            while let Some(i) = stack.pop() {
                if !masses[i].is_finite()
                    || masses[i] <= 0.0
                    || (0..3).any(|axis| {
                        !positions[i][axis].is_finite() || !corrections[i][axis].is_finite()
                    })
                {
                    return Err(format!("invalid constraint impulse data at atom {i}"));
                }
                let impulse = corrections[i] * masses[i];
                net += impulse;
                total += impulse.norm();
                result += impulse.tensorial(&images[i]);
                for &j in &edges[i] {
                    let delta = wrapped(cell, positions[j] - positions[i]);
                    if (0..3).any(|axis| (delta[axis].abs() - lengths[axis] * 0.5).abs() <= 1e-8) {
                        return Err("constraint image is ambiguous at half the cell length".into());
                    }
                    let candidate = images[i] + delta;
                    if visited[j] {
                        if (candidate - images[j]).norm() > 1e-8 {
                            return Err("constraint image cycle is inconsistent".into());
                        }
                    } else {
                        images[j] = candidate;
                        visited[j] = true;
                        stack.push(j);
                    }
                }
            }
            if net.norm() > 1e-10 * (1.0 + total) {
                return Err("constraint projection does not conserve component momentum".into());
            }
        }
        Ok(result)
    }

    /// Check every active distance after all position projections complete.
    fn monitor_positions(&self, cell: &UnitCell, positions: &[Vector3D]) -> Result<f64, String> {
        let pbc = FastPbc::from_cell(cell);
        let check = |constraint: DistanceConstraint| -> Result<f64, String> {
            let target = constraint.distance;
            if !target.is_finite() || target <= 0.0 {
                return Err(format!(
                    "constraint {}-{} has invalid target {target}",
                    constraint.i, constraint.j
                ));
            }
            let displacement = pbc.wrap(positions[constraint.i] - positions[constraint.j]);
            let distance = displacement.norm();
            let relative_error = (distance - target).abs() / target;
            if !distance.is_finite() || !relative_error.is_finite() {
                return Err(format!(
                    "constraint {}-{} has a non-finite distance",
                    constraint.i, constraint.j
                ));
            }
            if relative_error > POSITION_MONITOR_TOLERANCE {
                return Err(format!(
                    "constraint {}-{} relative distance error {relative_error} exceeds {POSITION_MONITOR_TOLERANCE}",
                    constraint.i, constraint.j
                ));
            }
            Ok(relative_error)
        };

        let water_worst = if self.waters.len() >= 64 {
            self.waters
                .par_iter()
                .try_fold(
                    || 0.0_f64,
                    |mut acc, water| -> Result<f64, String> {
                        for constraint in water_distances(water) {
                            acc = acc.max(check(constraint)?);
                        }
                        Ok(acc)
                    },
                )
                .try_reduce(|| 0.0_f64, |a, b| Ok(a.max(b)))?
        } else {
            let mut worst = 0.0_f64;
            for water in &self.waters {
                for constraint in water_distances(water) {
                    worst = worst.max(check(constraint)?);
                }
            }
            worst
        };

        let bond_worst = if self.bonds.len() >= 256 {
            self.bonds
                .par_iter()
                .try_fold(
                    || 0.0_f64,
                    |acc, &constraint| -> Result<f64, String> { Ok(acc.max(check(constraint)?)) },
                )
                .try_reduce(|| 0.0_f64, |a, b| Ok(a.max(b)))?
        } else {
            let mut worst = 0.0_f64;
            for &constraint in &self.bonds {
                worst = worst.max(check(constraint)?);
            }
            worst
        };

        Ok(water_worst.max(bond_worst))
    }

    #[cfg(test)]
    fn apply_positions(
        &self,
        cell: &UnitCell,
        previous_cell: &UnitCell,
        masses: &[f64],
        old: &[Vector3D],
        positions: &mut [Vector3D],
    ) {
        self.try_apply_positions(cell, previous_cell, masses, old, positions)
            .unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_apply_positions(
        &self,
        cell: &UnitCell,
        previous_cell: &UnitCell,
        masses: &[f64],
        old: &[Vector3D],
        positions: &mut [Vector3D],
    ) -> Result<(), String> {
        let pbc = FastPbc::from_cell(cell);
        let prev_pbc = FastPbc::from_cell(previous_cell);
        let mut fallback = Vec::new();
        if let Some(start) = self.contiguous_water_start {
            let end = start + 3 * self.waters.len();
            let failed_indices: Vec<usize> = positions[start..end]
                .par_chunks_exact_mut(3)
                .zip(self.waters.par_iter().enumerate())
                .filter_map(|(water_pos, (idx, water))| {
                    let local_water = SettledWater {
                        oxygen: 0,
                        hydrogen_a: 1,
                        hydrogen_b: 2,
                        ..*water
                    };
                    let old_slice = &old[water.oxygen..water.oxygen + 3];
                    (!settle_water_fast(&local_water, pbc, prev_pbc, old_slice, water_pos))
                        .then_some(idx)
                })
                .collect();
            if !failed_indices.is_empty() {
                warn_once!("SETTLE did not converge; that water was constrained with SHAKE");
                for idx in failed_indices {
                    fallback.extend(water_distances(&self.waters[idx]));
                }
            }
        } else {
            for water in &self.waters {
                if !settle_water_fast(water, pbc, prev_pbc, old, positions) {
                    warn_once!("SETTLE did not converge; that water was constrained with SHAKE");
                    fallback.extend(water_distances(water));
                }
            }
        }
        if self.span_groups.is_empty() {
            shake_distances_fast(&self.bonds, pbc, prev_pbc, masses, old, positions)?;
        } else if self.span_groups.len() >= 4 {
            let mut tasks: Vec<(&SpanBondGroup, &mut [Vector3D])> =
                Vec::with_capacity(self.span_groups.len());
            let mut rest = &mut *positions;
            let mut cursor = 0usize;
            for group in &self.span_groups {
                let (_, tail) = rest.split_at_mut(group.base - cursor);
                let (slice, next) = tail.split_at_mut(group.len);
                tasks.push((group, slice));
                rest = next;
                cursor = group.base + group.len;
            }
            tasks.into_par_iter().try_for_each(|(group, pos_slice)| -> Result<(), String> {
                let end = group.base + group.len;
                let mass_slice = &masses[group.base..end];
                let old_slice = &old[group.base..end];
                for cluster in &group.clusters {
                    shake_distances_fast(cluster, pbc, prev_pbc, mass_slice, old_slice, pos_slice)?;
                }
                Ok(())
            })?;
        } else {
            for group in &self.span_groups {
                let end = group.base + group.len;
                let pos_slice = &mut positions[group.base..end];
                let mass_slice = &masses[group.base..end];
                let old_slice = &old[group.base..end];
                for cluster in &group.clusters {
                    shake_distances_fast(cluster, pbc, prev_pbc, mass_slice, old_slice, pos_slice)?;
                }
            }
        }
        shake_distances_fast(&fallback, pbc, prev_pbc, masses, old, positions)
    }

    #[cfg(test)]
    fn apply_velocities(
        &self,
        cell: &UnitCell,
        masses: &[f64],
        positions: &[Vector3D],
        velocities: &mut [Vector3D],
    ) {
        self.try_apply_velocities(cell, masses, positions, velocities)
            .unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_apply_velocities(
        &self,
        cell: &UnitCell,
        masses: &[f64],
        positions: &[Vector3D],
        velocities: &mut [Vector3D],
    ) -> Result<(), String> {
        let pbc = FastPbc::from_cell(cell);
        // Solve each contiguous three-site water independently to convergence in a single
        // parallel pass instead of synchronizing globally across Rayon on every iteration.
        if let Some(start) = self.contiguous_water_start {
            let end = start + 3 * self.waters.len();
            let water_err = velocities[start..end]
                .par_chunks_exact_mut(3)
                .zip(self.waters.par_iter())
                .try_for_each(|(water_vel, water)| -> Result<(), f64> {
                    let base = water.oxygen;
                    let pos_slice = &positions[base..base + 3];
                    let mass_slice = &masses[base..base + 3];
                    let local_water = SettledWater {
                        oxygen: 0,
                        hydrogen_a: 1,
                        hydrogen_b: 2,
                        ..*water
                    };
                    let constraints = water_distances(&local_water);
                    rattle_cluster_fast(&constraints, pbc, mass_slice, pos_slice, water_vel)
                });
            if let Err(worst) = water_err {
                return Err(format!(
                    "RATTLE did not converge after {SHAKE_MAX_ITERATIONS} iterations; worst radial velocity {worst} A/fs"
                ));
            }
        } else if !self.waters.is_empty() {
            for water in &self.waters {
                let constraints = water_distances(water);
                if let Err(worst) =
                    rattle_cluster_fast(&constraints, pbc, masses, positions, velocities)
                {
                    return Err(format!(
                        "RATTLE did not converge after {SHAKE_MAX_ITERATIONS} iterations; worst radial velocity {worst} A/fs"
                    ));
                }
            }
        }

        if self.span_groups.is_empty() && !self.bonds.is_empty() {
            if let Err(worst) = rattle_cluster_fast(&self.bonds, pbc, masses, positions, velocities)
            {
                return Err(format!(
                    "RATTLE did not converge after {SHAKE_MAX_ITERATIONS} iterations; worst radial velocity {worst} A/fs"
                ));
            }
        } else if self.span_groups.len() >= 4 {
            let mut tasks: Vec<(&SpanBondGroup, &mut [Vector3D])> =
                Vec::with_capacity(self.span_groups.len());
            let mut rest = velocities;
            let mut cursor = 0usize;
            for group in &self.span_groups {
                let (_, tail) = rest.split_at_mut(group.base - cursor);
                let (slice, next) = tail.split_at_mut(group.len);
                tasks.push((group, slice));
                rest = next;
                cursor = group.base + group.len;
            }
            let bond_err =
                tasks.into_par_iter().try_for_each(|(group, vel_slice)| -> Result<(), f64> {
                    let end = group.base + group.len;
                    let pos_slice = &positions[group.base..end];
                    let mass_slice = &masses[group.base..end];
                    for cluster in &group.clusters {
                        rattle_cluster_fast(cluster, pbc, mass_slice, pos_slice, vel_slice)?;
                    }
                    Ok(())
                });
            if let Err(worst) = bond_err {
                return Err(format!(
                    "RATTLE did not converge after {SHAKE_MAX_ITERATIONS} iterations; worst radial velocity {worst} A/fs"
                ));
            }
        } else {
            for group in &self.span_groups {
                let end = group.base + group.len;
                let vel_slice = &mut velocities[group.base..end];
                let pos_slice = &positions[group.base..end];
                let mass_slice = &masses[group.base..end];
                for cluster in &group.clusters {
                    if let Err(worst) =
                        rattle_cluster_fast(cluster, pbc, mass_slice, pos_slice, vel_slice)
                    {
                        return Err(format!(
                            "RATTLE did not converge after {SHAKE_MAX_ITERATIONS} iterations; worst radial velocity {worst} A/fs"
                        ));
                    }
                }
            }
        }
        Ok(())
    }
}

pub(crate) struct StepConstraints {
    policy: ConstraintPolicy,
    model: Option<ConstraintModel>,
    previous: Vec<Vector3D>,
    previous_cell: Option<UnitCell>,
    masses: Vec<f64>,
    /// Constraint displacement of the latest position projection.
    correction: Vec<Vector3D>,
    diagnostic: Option<ProjectionMoments>,
}

impl StepConstraints {
    pub(crate) fn none() -> StepConstraints {
        StepConstraints::new(ConstraintPolicy::None)
    }

    pub(crate) fn new(policy: ConstraintPolicy) -> StepConstraints {
        StepConstraints {
            policy,
            model: None,
            previous: Vec::new(),
            previous_cell: None,
            masses: Vec::new(),
            correction: Vec::new(),
            diagnostic: None,
        }
    }

    pub(crate) fn frozen_degrees(&self, system: &System) -> usize {
        match self.policy {
            ConstraintPolicy::None => 0,
            ConstraintPolicy::HydrogenBonds => ConstraintModel::hydrogen_bonds(system).frozen(),
        }
    }

    fn ensure(&mut self, system: &System) {
        if self.policy != ConstraintPolicy::HydrogenBonds {
            return;
        }
        if self.model.is_none() || self.masses.len() != system.size() {
            self.model = Some(ConstraintModel::hydrogen_bonds(system));
            self.masses = collect_masses(system);
        }
    }

    fn idle(&self) -> bool {
        self.policy == ConstraintPolicy::None
            || self.model.as_ref().is_none_or(ConstraintModel::is_empty)
    }

    pub(crate) fn requested(&self) -> bool {
        self.policy == ConstraintPolicy::HydrogenBonds
    }

    /// Check the current state, including any cell scaling after projection.
    pub(crate) fn monitor_saved_positions(&mut self, system: &System) -> Result<f64, String> {
        self.ensure(system);
        match self.model.as_ref() {
            Some(model) => model.monitor_positions(&system.cell, system.particles().position),
            None => Ok(0.0),
        }
    }

    pub(crate) fn enable_impulse_diagnostic(&mut self) {
        self.diagnostic = Some(ProjectionMoments::default());
    }

    pub(crate) fn enable_scaled_impulse_diagnostic(&mut self) {
        self.diagnostic = Some(ProjectionMoments {
            scaled_cell: true,
            ..ProjectionMoments::default()
        });
    }

    pub(crate) fn reset_impulse_diagnostic(&mut self) {
        if let Some(diagnostic) = self.diagnostic.as_mut() {
            let scaled_cell = diagnostic.scaled_cell;
            *diagnostic = ProjectionMoments::default();
            diagnostic.scaled_cell = scaled_cell;
            self.model = None;
            self.masses.clear();
        }
    }

    pub(crate) fn impulse_diagnostic_enabled(&self) -> bool {
        self.diagnostic.is_some()
    }

    /// Position-only moment for an explicitly timed experimental calculation.
    pub(crate) fn position_impulse_virial(&self, timestep: f64) -> Result<Matrix3, String> {
        if !timestep.is_finite() || timestep <= 0.0 {
            return Err("constraint impulse diagnostic requires a positive finite timestep".into());
        }
        let diagnostic = self.diagnostic.as_ref().ok_or("constraint diagnostic is disabled")?;
        if let Some(error) = &diagnostic.error {
            return Err(error.clone());
        }
        if self.idle() {
            return Err("position impulse requires active constraints".into());
        }
        let moment = diagnostic
            .position
            .as_ref()
            .ok_or("position projection diagnostic is unavailable")?
            .as_ref()
            .map_err(Clone::clone)?;
        let virial = *moment / (timestep * timestep);
        if (0..3).any(|i| (0..3).any(|j| !virial[i][j].is_finite())) {
            return Err("position impulse virial is non-finite".into());
        }
        Ok(virial)
    }

    pub(crate) fn impulse_diagnostic(
        &self,
        timestep: f64,
    ) -> Result<Option<ConstraintImpulseDiagnostic>, String> {
        let Some(diagnostic) = &self.diagnostic else {
            return Ok(None);
        };
        if let Some(error) = &diagnostic.error {
            return Err(error.clone());
        }
        if self.idle() {
            return Ok(None);
        }
        if !timestep.is_finite() || timestep <= 0.0 {
            return Err("constraint impulse diagnostic requires a positive finite timestep".into());
        }
        let position = diagnostic
            .position
            .as_ref()
            .ok_or("position projection diagnostic is unavailable")?
            .as_ref()
            .map_err(Clone::clone)?;
        let velocity = diagnostic
            .velocity
            .as_ref()
            .ok_or("velocity projection diagnostic is unavailable")?
            .as_ref()
            .map_err(Clone::clone)?;
        let position_virial = *position / (timestep * timestep);
        let velocity_virial = *velocity / timestep;
        if (0..3).any(|i| {
            (0..3).any(|j| {
                !position_virial[i][j].is_finite()
                    || !velocity_virial[i][j].is_finite()
                    || !(position_virial[i][j] + velocity_virial[i][j]).is_finite()
            })
        }) {
            return Err("constraint impulse diagnostic is non-finite".into());
        }
        Ok(Some(ConstraintImpulseDiagnostic {
            timestep_fs: timestep,
            position_virial,
            velocity_virial,
            step_average_virial: position_virial + velocity_virial,
        }))
    }

    pub(crate) fn gpu_resident_spec(&mut self, system: &System) -> GpuConstraintSpec<'_> {
        if !self.requested() {
            return GpuConstraintSpec::Unconstrained;
        }
        if self.diagnostic.is_some() {
            return GpuConstraintSpec::Unsupported;
        }
        self.ensure(system);
        if self.idle() {
            return GpuConstraintSpec::Unconstrained;
        }
        match self.model.as_ref().and_then(|m| m.desc.as_ref()) {
            Some(desc) => GpuConstraintSpec::Device(
                desc,
                SHAKE_TOLERANCE,
                POSITION_MONITOR_TOLERANCE,
                RADIAL_VELOCITY_TOLERANCE,
            ),
            None => GpuConstraintSpec::Unsupported,
        }
    }

    pub(crate) fn prepare(&mut self, system: &mut System) {
        self.ensure(system);
        if self.idle() {
            return;
        }
        self.save_positions(system);
        self.constrain_positions(system);
        self.constrain_velocities(system);
        system.update_neighbor_list();
    }

    pub(crate) fn save_positions(&mut self, system: &System) {
        let _timer = gumol_core::profiling::span("constraint_solver");
        if self.policy != ConstraintPolicy::HydrogenBonds {
            return;
        }
        if let Some(diagnostic) = self.diagnostic.as_mut() {
            if let Some(reference) = diagnostic.reference_cell {
                if !diagnostic.scaled_cell && reference != system.cell {
                    diagnostic.error =
                        Some("constraint impulse diagnostic cell changed after setup".into());
                }
            } else {
                diagnostic.reference_cell = Some(system.cell);
            }
            let current_rev = system.topology_revision();
            if diagnostic.verified_revision != Some(current_rev) {
                diagnostic.mask_ready = false;
                match crate::recovery::structural_fingerprint(system) {
                    Ok(current) => {
                        if let Some(reference) = &diagnostic.reference_structure {
                            if reference != &current {
                                diagnostic.error = Some(
                                    "constraint impulse diagnostic structure changed after setup"
                                        .into(),
                                );
                            } else {
                                diagnostic.verified_revision = Some(current_rev);
                            }
                        } else {
                            diagnostic.reference_structure = Some(current);
                            diagnostic.verified_revision = Some(current_rev);
                        }
                    }
                    Err(error) => {
                        diagnostic.error = Some(format!(
                            "constraint impulse diagnostic structure is invalid: {error}"
                        ));
                    }
                }
            }
            diagnostic.position = None;
            diagnostic.velocity = None;
        }
        self.previous.clear();
        self.previous_cell = Some(system.cell);
        self.previous.extend_from_slice(system.particles().position);
    }

    pub(crate) fn constrain_positions(&mut self, system: &mut System) {
        self.try_constrain_positions(system).unwrap_or_else(|error| panic!("{error}"));
    }

    pub(crate) fn try_constrain_positions(
        &mut self,
        system: &mut System,
    ) -> Result<(), SimulationError> {
        let _timer = gumol_core::profiling::span("constraint_solver");
        self.ensure(system);
        if self.idle() {
            return Ok(());
        }
        if self.previous.len() != system.size() {
            self.save_positions(system);
        }
        // Snapshot unconstrained positions into self.correction before projecting in place.
        self.correction.clear();
        self.correction.extend_from_slice(system.particles().position);
        let cell = system.cell;
        let previous_cell = self.previous_cell.unwrap_or(cell);
        let provider = system.force_provider().cloned();
        {
            let positions = system.positions_mut();
            if let Some(model) = self.model.as_ref() {
                let mut handled_on_device = false;
                if let (Some(fp), Some(desc)) = (provider.as_ref(), model.desc.as_ref()) {
                    if let Ok(Some(_max_rel_err)) = fp.constrain_positions(
                        desc,
                        &cell,
                        &previous_cell,
                        &self.previous,
                        positions,
                        SHAKE_TOLERANCE,
                        POSITION_MONITOR_TOLERANCE,
                    ) {
                        handled_on_device = true;
                    }
                }
                if !handled_on_device {
                    model
                        .try_apply_positions(
                            &cell,
                            &previous_cell,
                            &self.masses,
                            &self.previous,
                            positions,
                        )
                        .map_err(SimulationError::Integration)?;
                    let _ = model.monitor_positions(&cell, positions).map_err(|error| {
                        SimulationError::Integration(format!(
                            "constraint position monitor failed: {error}"
                        ))
                    })?;
                }
            }
            if positions.len() >= PARALLEL_VECTOR_THRESHOLD {
                self.correction
                    .par_chunks_mut(PARALLEL_VECTOR_THRESHOLD)
                    .zip(positions.par_chunks(PARALLEL_VECTOR_THRESHOLD))
                    .for_each(|(corrs, pos)| {
                        for (corr, p) in corrs.iter_mut().zip(pos.iter()) {
                            *corr = *p - *corr;
                        }
                    });
            } else {
                for (corr, pos) in self.correction.iter_mut().zip(positions.iter()) {
                    *corr = *pos - *corr;
                }
            }
        }
        if let (Some(model), Some(diagnostic)) = (self.model.as_ref(), self.diagnostic.as_mut()) {
            let mask = diagnostic.ensure_constrained_mask(model, self.previous.len());
            diagnostic.position = Some(model.projection_moment_fast(
                &previous_cell,
                &self.previous,
                &self.masses,
                &self.correction,
                mask,
            ));
        }
        Ok(())
    }

    /// The position projection changes the half-step velocity. Without this
    /// update the final RATTLE step removes a radial component that the
    /// constraint displacement already accounted for, and the kinetic energy
    /// drifts.
    pub(crate) fn correct_half_step_velocity(&self, system: &mut System, timestep: f64) {
        let _timer = gumol_core::profiling::span("constraint_solver");
        if self.idle() || self.correction.len() != system.size() || timestep == 0.0 {
            return;
        }
        let inv_dt = 1.0 / timestep;
        let velocities = system.velocities_mut();
        if velocities.len() >= PARALLEL_VECTOR_THRESHOLD {
            velocities
                .par_chunks_mut(PARALLEL_VECTOR_THRESHOLD)
                .zip(self.correction.par_chunks(PARALLEL_VECTOR_THRESHOLD))
                .for_each(|(vels, corrs)| {
                    for (v, c) in vels.iter_mut().zip(corrs.iter()) {
                        *v += *c * inv_dt;
                    }
                });
        } else {
            for (velocity, correction) in velocities.iter_mut().zip(&self.correction) {
                *velocity += *correction * inv_dt;
            }
        }
    }

    pub(crate) fn constrain_velocities(&mut self, system: &mut System) {
        self.try_constrain_velocities(system).unwrap_or_else(|error| panic!("{error}"));
    }

    pub(crate) fn try_constrain_velocities(
        &mut self,
        system: &mut System,
    ) -> Result<(), SimulationError> {
        let _timer = gumol_core::profiling::span("constraint_solver");
        self.ensure(system);
        if self.idle() {
            return Ok(());
        }
        let before = self.diagnostic.as_ref().map(|_| system.particles().velocity.to_vec());
        let cell = system.cell;
        let provider = system.force_provider().cloned();
        {
            let (positions, velocities) = system.positions_and_velocities_mut();
            if let Some(model) = self.model.as_ref() {
                let mut handled_on_device = false;
                if let (Some(fp), Some(desc)) = (provider.as_ref(), model.desc.as_ref()) {
                    if let Ok(Some(())) = fp.constrain_velocities(
                        desc,
                        &cell,
                        positions,
                        velocities,
                        RADIAL_VELOCITY_TOLERANCE,
                    ) {
                        handled_on_device = true;
                    }
                }
                if !handled_on_device {
                    model
                        .try_apply_velocities(&cell, &self.masses, positions, velocities)
                        .map_err(SimulationError::Integration)?;
                }
            }
        }
        if let (Some(model), Some(diagnostic), Some(before)) =
            (self.model.as_ref(), self.diagnostic.as_mut(), before)
        {
            let velocities = system.particles().velocity;
            let count = velocities.len();
            diagnostic.vel_correction.clear();
            diagnostic
                .vel_correction
                .extend(velocities.iter().zip(before).map(|(after, before)| *after - before));
            let _ = diagnostic.ensure_constrained_mask(model, count);
            diagnostic.velocity = Some(model.projection_moment_fast(
                &cell,
                system.particles().position,
                &self.masses,
                &diagnostic.vel_correction,
                &diagnostic.constrained_mask,
            ));
        }
        Ok(())
    }
}

fn collect_masses(system: &System) -> Vec<f64> {
    system.particles().mass.to_vec()
}

#[cfg(test)]
fn collect_positions(system: &System) -> Vec<Vector3D> {
    system.particles().position.to_vec()
}

#[cfg(test)]
fn collect_velocities(system: &System) -> Vec<Vector3D> {
    system.particles().velocity.to_vec()
}

fn light_atom(system: &System, i: usize, j: usize) -> Option<usize> {
    let mass_i = system.particles().mass[i];
    let mass_j = system.particles().mass[j];
    let (light, mass) = if mass_i <= mass_j {
        (i, mass_i)
    } else {
        (j, mass_j)
    };
    if mass > 0.0 && mass <= HYDROGEN_MASS_LIMIT {
        Some(light)
    } else {
        None
    }
}

fn positive_mass(mass: f64, index: usize) -> f64 {
    assert!(
        mass.is_finite() && mass > 0.0,
        "constraint atom {index} has non-positive mass {mass}"
    );
    mass
}

fn target_distance(system: &System, i: usize, j: usize) -> f64 {
    if let Some(potential) = system.bond_potential(i, j) {
        if let Some(equilibrium) = potential.equilibrium() {
            if equilibrium.is_finite() && equilibrium > 0.0 {
                return equilibrium;
            }
        }
    }
    let mut delta = system.particles().position[i] - system.particles().position[j];
    system.cell.vector_image(&mut delta);
    let distance = delta.norm();
    assert!(distance > 0.0, "constraint atoms {i} and {j} overlap");
    distance
}

fn distance_constraint(system: &System, i: usize, j: usize) -> DistanceConstraint {
    let _ = positive_mass(system.particles().mass[i], i);
    let _ = positive_mass(system.particles().mass[j], j);
    DistanceConstraint {
        i,
        j,
        distance: target_distance(system, i, j),
    }
}

fn nearly_equal(left: f64, right: f64) -> bool {
    let scale = left.abs().max(right.abs()).max(1e-12);
    (left - right).abs() <= SETTLE_MATCH * scale
}

fn common_atom(first: Bond, second: Bond) -> Option<usize> {
    if first.i() == second.i() || first.i() == second.j() {
        Some(first.i())
    } else if first.j() == second.i() || first.j() == second.j() {
        Some(first.j())
    } else {
        None
    }
}

fn other_atom(bond: Bond, atom: usize) -> usize {
    if bond.i() == atom {
        bond.j()
    } else {
        bond.i()
    }
}

fn hydrogen_separation(
    system: &System,
    angles: &std::collections::HashSet<Angle>,
    oxygen: usize,
    hydrogen_a: usize,
    hydrogen_b: usize,
    length_a: f64,
    length_b: f64,
) -> f64 {
    for angle in angles {
        let ends_match = (angle.i() == hydrogen_a && angle.k() == hydrogen_b)
            || (angle.i() == hydrogen_b && angle.k() == hydrogen_a);
        if angle.j() != oxygen || !ends_match {
            continue;
        }
        if let Some(potential) = system.angle_potential(angle.i(), angle.j(), angle.k()) {
            if let Some(theta) = potential.equilibrium() {
                if theta > 0.0 && theta < PI {
                    let separation_sq = length_a * length_a + length_b * length_b
                        - 2.0 * length_a * length_b * theta.cos();
                    if separation_sq > 0.0 {
                        return separation_sq.sqrt();
                    }
                }
            }
        }
    }
    let mut delta =
        system.particles().position[hydrogen_a] - system.particles().position[hydrogen_b];
    system.cell.vector_image(&mut delta);
    delta.norm()
}

fn three_site(
    system: &System,
    angles: &std::collections::HashSet<Angle>,
    first: Bond,
    second: Bond,
) -> Option<ThreeSite> {
    let oxygen = common_atom(first, second)?;
    let hydrogen_a = other_atom(first, oxygen);
    let hydrogen_b = other_atom(second, oxygen);
    let mass_oxygen = positive_mass(system.particles().mass[oxygen], oxygen);
    let mass_a = positive_mass(system.particles().mass[hydrogen_a], hydrogen_a);
    let mass_b = positive_mass(system.particles().mass[hydrogen_b], hydrogen_b);
    if mass_oxygen <= HYDROGEN_MASS_LIMIT
        || mass_a > HYDROGEN_MASS_LIMIT
        || mass_b > HYDROGEN_MASS_LIMIT
    {
        return None;
    }
    let length_a = target_distance(system, oxygen, hydrogen_a);
    let length_b = target_distance(system, oxygen, hydrogen_b);
    let separation =
        hydrogen_separation(system, angles, oxygen, hydrogen_a, hydrogen_b, length_a, length_b);
    assert!(
        separation > (length_a - length_b).abs() && separation < length_a + length_b,
        "water constraint distances {length_a}, {length_b}, and {separation} A cannot form a triangle"
    );
    if nearly_equal(length_a, length_b) && nearly_equal(mass_a, mass_b) {
        let oxygen_hydrogen = 0.5 * (length_a + length_b);
        let mass_hydrogen = 0.5 * (mass_a + mass_b);
        settle_geometry(oxygen_hydrogen, separation, mass_oxygen, mass_hydrogen);
        return Some(ThreeSite::Settle(SettledWater {
            oxygen,
            hydrogen_a,
            hydrogen_b,
            oxygen_hydrogen,
            hydrogen_hydrogen: separation,
            mass_oxygen,
            mass_hydrogen,
        }));
    }
    Some(ThreeSite::Shake([
        DistanceConstraint {
            i: oxygen,
            j: hydrogen_a,
            distance: length_a,
        },
        DistanceConstraint {
            i: oxygen,
            j: hydrogen_b,
            distance: length_b,
        },
        DistanceConstraint {
            i: hydrogen_a,
            j: hydrogen_b,
            distance: separation,
        },
    ]))
}

fn settle_geometry(
    oxygen_hydrogen: f64,
    hydrogen_hydrogen: f64,
    mass_oxygen: f64,
    mass_hydrogen: f64,
) {
    let rc = 0.5 * hydrogen_hydrogen;
    let height_sq = oxygen_hydrogen * oxygen_hydrogen - rc * rc;
    assert!(
        height_sq > 0.0 && mass_oxygen > 0.0 && mass_hydrogen > 0.0,
        "SETTLE lengths {oxygen_hydrogen} and {hydrogen_hydrogen} A are not a triangle"
    );
}

fn water_distances(water: &SettledWater) -> [DistanceConstraint; 3] {
    [
        DistanceConstraint {
            i: water.oxygen,
            j: water.hydrogen_a,
            distance: water.oxygen_hydrogen,
        },
        DistanceConstraint {
            i: water.oxygen,
            j: water.hydrogen_b,
            distance: water.oxygen_hydrogen,
        },
        DistanceConstraint {
            i: water.hydrogen_a,
            j: water.hydrogen_b,
            distance: water.hydrogen_hydrogen,
        },
    ]
}

fn wrapped(cell: &UnitCell, mut delta: Vector3D) -> Vector3D {
    cell.vector_image(&mut delta);
    delta
}

#[cfg(test)]
fn shake_distances(
    constraints: &[DistanceConstraint],
    cell: &UnitCell,
    previous_cell: &UnitCell,
    masses: &[f64],
    old: &[Vector3D],
    positions: &mut [Vector3D],
) {
    shake_distances_fast(
        constraints,
        FastPbc::from_cell(cell),
        FastPbc::from_cell(previous_cell),
        masses,
        old,
        positions,
    )
    .unwrap_or_else(|error| panic!("{error}"));
}

fn shake_distances_fast(
    constraints: &[DistanceConstraint],
    pbc: FastPbc,
    prev_pbc: FastPbc,
    masses: &[f64],
    old: &[Vector3D],
    positions: &mut [Vector3D],
) -> Result<(), String> {
    if constraints.is_empty() {
        return Ok(());
    }
    let mut worst = f64::MAX;
    for _ in 0..SHAKE_MAX_ITERATIONS {
        for constraint in constraints {
            shake_one_fast(pbc, prev_pbc, masses, old, positions, *constraint)?;
        }
        worst = worst_distance_error_fast(constraints, pbc, positions);
        if worst < SHAKE_TOLERANCE {
            return Ok(());
        }
    }
    Err(format!(
        "SHAKE did not converge after {SHAKE_MAX_ITERATIONS} iterations; worst relative distance error {worst}"
    ))
}

#[inline]
fn shake_one_fast(
    pbc: FastPbc,
    prev_pbc: FastPbc,
    masses: &[f64],
    old: &[Vector3D],
    positions: &mut [Vector3D],
    constraint: DistanceConstraint,
) -> Result<(), String> {
    let i = constraint.i;
    let j = constraint.j;
    let direction = prev_pbc.wrap(old[i] - old[j]);
    let separation = pbc.wrap(positions[i] - positions[j]);
    let inv_mi = 1.0 / masses[i];
    let inv_mj = 1.0 / masses[j];
    let reduced = inv_mi + inv_mj;
    let denominator = 2.0 * reduced * (direction * separation);
    if !(denominator.abs() > 1e-18) {
        return Err(format!("SHAKE direction vanished for atoms {i} and {j}"));
    }
    let lambda = (constraint.distance * constraint.distance - separation.norm2()) / denominator;
    positions[i] += direction * (lambda * inv_mi);
    positions[j] -= direction * (lambda * inv_mj);
    Ok(())
}

#[inline]
fn worst_distance_error_fast(
    constraints: &[DistanceConstraint],
    pbc: FastPbc,
    positions: &[Vector3D],
) -> f64 {
    let mut worst = 0.0_f64;
    for constraint in constraints {
        let separation = pbc.wrap(positions[constraint.i] - positions[constraint.j]).norm();
        worst = worst.max((separation - constraint.distance).abs() / constraint.distance);
    }
    worst
}

fn rattle_cluster_fast(
    constraints: &[DistanceConstraint],
    pbc: FastPbc,
    masses: &[f64],
    positions: &[Vector3D],
    velocities: &mut [Vector3D],
) -> Result<(), f64> {
    if constraints.is_empty() {
        return Ok(());
    }
    let mut worst = f64::MAX;
    for _ in 0..SHAKE_MAX_ITERATIONS {
        for &constraint in constraints {
            rattle_one_fast(pbc, masses, positions, velocities, constraint);
        }
        worst = 0.0_f64;
        for &constraint in constraints {
            worst = worst.max(radial_velocity_fast(pbc, positions, velocities, constraint));
        }
        if worst < RADIAL_VELOCITY_TOLERANCE {
            return Ok(());
        }
    }
    Err(worst)
}

#[inline]
fn rattle_one_fast(
    pbc: FastPbc,
    masses: &[f64],
    positions: &[Vector3D],
    velocities: &mut [Vector3D],
    constraint: DistanceConstraint,
) {
    let i = constraint.i;
    let j = constraint.j;
    let direction = pbc.wrap(positions[i] - positions[j]);
    let relative = velocities[i] - velocities[j];
    let inv_mi = 1.0 / masses[i];
    let inv_mj = 1.0 / masses[j];
    let reduced = inv_mi + inv_mj;
    let denominator = reduced * direction.norm2();
    assert!(denominator > 1e-18, "RATTLE direction vanished for atoms {i} and {j}");
    let kappa = -(relative * direction) / denominator;
    velocities[i] += direction * (kappa * inv_mi);
    velocities[j] -= direction * (kappa * inv_mj);
}

#[inline]
fn radial_velocity_fast(
    pbc: FastPbc,
    positions: &[Vector3D],
    velocities: &[Vector3D],
    constraint: DistanceConstraint,
) -> f64 {
    let direction = pbc.wrap(positions[constraint.i] - positions[constraint.j]);
    let norm = direction.norm();
    if norm < 1e-14 {
        return f64::MAX;
    }
    ((velocities[constraint.i] - velocities[constraint.j]) * direction).abs() / norm
}

fn solve3(matrix: [[f64; 3]; 3], mut rhs: [f64; 3]) -> Option<[f64; 3]> {
    let mut rows = matrix;
    for column in 0..3 {
        let mut pivot = column;
        for row in (column + 1)..3 {
            if rows[row][column].abs() > rows[pivot][column].abs() {
                pivot = row;
            }
        }
        if rows[pivot][column].abs() < 1e-14 {
            return None;
        }
        rows.swap(column, pivot);
        rhs.swap(column, pivot);
        let scale = rows[column][column];
        for entry in &mut rows[column][column..] {
            *entry /= scale;
        }
        rhs[column] /= scale;
        for row in 0..3 {
            if row == column {
                continue;
            }
            let factor = rows[row][column];
            for entry in column..3 {
                rows[row][entry] -= factor * rows[column][entry];
            }
            rhs[row] -= factor * rhs[column];
        }
    }
    Some(rhs)
}

#[cfg(test)]
fn settle_water(
    water: &SettledWater,
    cell: &UnitCell,
    previous_cell: &UnitCell,
    old: &[Vector3D],
    positions: &mut [Vector3D],
) -> bool {
    settle_water_fast(
        water,
        FastPbc::from_cell(cell),
        FastPbc::from_cell(previous_cell),
        old,
        positions,
    )
}

fn settle_water_fast(
    water: &SettledWater,
    pbc: FastPbc,
    prev_pbc: FastPbc,
    old: &[Vector3D],
    positions: &mut [Vector3D],
) -> bool {
    // The correction is a linear combination of the three bond directions at
    // the start of the step. Newton solves the three target distances. The
    // root nearest zero multipliers is the physical one; the other exchanges
    // the hydrogens.
    let oxygen = water.oxygen;
    let hydrogen_a = water.hydrogen_a;
    let hydrogen_b = water.hydrogen_b;
    let free = [
        positions[oxygen],
        positions[oxygen] + pbc.wrap(positions[hydrogen_a] - positions[oxygen]),
        positions[oxygen] + pbc.wrap(positions[hydrogen_b] - positions[oxygen]),
    ];
    let old_oxygen = old[oxygen];
    let old_a = old_oxygen + prev_pbc.wrap(old[hydrogen_a] - old_oxygen);
    let old_b = old_oxygen + prev_pbc.wrap(old[hydrogen_b] - old_oxygen);
    let bond_a = old_a - old_oxygen;
    let bond_b = old_b - old_oxygen;
    let bond_h = old_a - old_b;
    if bond_a.norm2() < 1.0e-16 || bond_b.norm2() < 1.0e-16 || bond_h.norm2() < 1.0e-16 {
        return false;
    }
    let inv_oxygen = 1.0 / water.mass_oxygen;
    let inv_hydrogen = 1.0 / water.mass_hydrogen;
    let columns = [
        [
            -bond_a * inv_oxygen,
            bond_a * inv_hydrogen,
            Vector3D::zero(),
        ],
        [
            -bond_b * inv_oxygen,
            Vector3D::zero(),
            bond_b * inv_hydrogen,
        ],
        [
            Vector3D::zero(),
            bond_h * inv_hydrogen,
            -bond_h * inv_hydrogen,
        ],
    ];
    let targets = [
        water.oxygen_hydrogen * water.oxygen_hydrogen,
        water.oxygen_hydrogen * water.oxygen_hydrogen,
        water.hydrogen_hydrogen * water.hydrogen_hydrogen,
    ];
    let pairs = [(0, 1), (0, 2), (1, 2)];
    let lengths = [
        water.oxygen_hydrogen,
        water.oxygen_hydrogen,
        water.hydrogen_hydrogen,
    ];
    let mut lambda = [0.0; 3];
    for _ in 0..16 {
        let trial = displaced(&free, &columns, lambda);
        let mut residual = [0.0; 3];
        let mut jacobian = [[0.0; 3]; 3];
        let mut worst = 0.0_f64;
        for (row, &(left, right)) in pairs.iter().enumerate() {
            let separation = trial[left] - trial[right];
            let distance = separation.norm();
            worst = worst.max((distance - lengths[row]).abs() / lengths[row]);
            residual[row] = separation.norm2() - targets[row];
            for mode in 0..3 {
                let derivative = columns[mode][left] - columns[mode][right];
                jacobian[row][mode] = 2.0 * (separation * derivative);
            }
        }
        if worst < SHAKE_TOLERANCE {
            lambda_apply(water, &free, &columns, lambda, positions);
            return true;
        }
        let Some(step) = solve3(jacobian, residual) else {
            return false;
        };
        for mode in 0..3 {
            lambda[mode] -= step[mode];
        }
    }
    false
}

fn displaced(
    free: &[Vector3D; 3],
    columns: &[[Vector3D; 3]; 3],
    lambda: [f64; 3],
) -> [Vector3D; 3] {
    let mut trial = *free;
    for mode in 0..3 {
        for atom in 0..3 {
            trial[atom] += columns[mode][atom] * lambda[mode];
        }
    }
    trial
}

fn lambda_apply(
    water: &SettledWater,
    free: &[Vector3D; 3],
    columns: &[[Vector3D; 3]; 3],
    lambda: [f64; 3],
    positions: &mut [Vector3D],
) {
    let settled = displaced(free, columns, lambda);
    positions[water.oxygen] += settled[0] - free[0];
    positions[water.hydrogen_a] += settled[1] - free[1];
    positions[water.hydrogen_b] += settled[2] - free[2];
}

#[cfg(test)]
mod tests {
    use super::super::{
        AnisoBerendsenBarostat, BerendsenBarostat, Integrator, MolecularDynamics, VelocityVerlet,
    };
    use super::{
        collect_masses, collect_positions, settle_water, shake_distances, water_distances,
        ConstraintModel, ConstraintPolicy, HYDROGEN_MASS_LIMIT,
    };
    use crate::velocities::BoltzmannVelocities;
    use crate::{InitVelocities, Propagator};
    use gumol_core::energy::{
        Ewald, Harmonic, LennardJones, NullPotential, PairInteraction, PairRestriction, SharedEwald,
    };
    use gumol_core::units;
    use gumol_core::{DegreesOfFreedom, Matrix3, Molecule, Particle, System, UnitCell, Vector3D};

    const TIP3P_OH: f64 = 0.9572;
    const TIP3P_ANGLE_DEG: f64 = 104.52;
    /// A broken constraint moves a bond by far more than this.
    const GEOMETRY_TOLERANCE: f64 = 1.0e-6;
    /// Measured fluctuation of this four-water Ewald box at 2 fs is 6e-4.
    /// Halving the step reduces it, and a broken constraint moves the energy
    /// by a large fraction, so the gate sits one decade above the measurement.
    const RELATIVE_ENERGY_DRIFT: f64 = 1.0e-3;
    /// 500 steps of 2 fs is 1 ps. Gate B for a manuscript remains 1 ns of this
    /// same integrator.
    const DRIFT_STEPS: usize = 500;

    fn tip3p_angle() -> f64 {
        TIP3P_ANGLE_DEG.to_radians()
    }

    fn tip3p_hh() -> f64 {
        TIP3P_OH * (2.0 * (1.0 - tip3p_angle().cos())).sqrt()
    }

    fn add_water(system: &mut System, origin: Vector3D) {
        let mut oxygen = Particle::with_position("O", origin);
        oxygen.mass = 15.9994;
        oxygen.charge = -0.834;
        let mut hydrogen_a =
            Particle::with_position("H", origin + Vector3D::new(TIP3P_OH, 0.0, 0.0));
        hydrogen_a.mass = 1.008;
        hydrogen_a.charge = 0.417;
        let mut hydrogen_b = Particle::with_position(
            "H",
            origin
                + Vector3D::new(
                    TIP3P_OH * tip3p_angle().cos(),
                    TIP3P_OH * tip3p_angle().sin(),
                    0.0,
                ),
        );
        hydrogen_b.mass = 1.008;
        hydrogen_b.charge = 0.417;
        let mut molecule = Molecule::new(oxygen);
        molecule.add_particle_bonded_to(0, hydrogen_a);
        molecule.add_particle_bonded_to(0, hydrogen_b);
        system.add_molecule(molecule);
    }

    fn bond_targets(system: &mut System) {
        system.set_bond_potential(
            ("O", "H"),
            Box::new(Harmonic {
                k: 1.0,
                x0: TIP3P_OH,
            }),
        );
        system.set_angle_potential(
            ("H", "O", "H"),
            Box::new(Harmonic {
                k: 1.0,
                x0: tip3p_angle(),
            }),
        );
    }

    fn one_water() -> System {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        add_water(&mut system, Vector3D::new(10.0, 10.0, 10.0));
        bond_targets(&mut system);
        system
    }

    #[test]
    fn water_constraint_order_is_stable() {
        for _ in 0..128 {
            let mut system = one_water();
            let model = ConstraintModel::hydrogen_bonds(&system);
            assert_eq!(model.waters.len(), 1);
            assert_eq!((model.waters[0].hydrogen_a, model.waters[0].hydrogen_b), (1, 2));

            system.set_indexed_bond_potential(0, 1, Box::new(Harmonic { k: 1.0, x0: 0.95 }));
            system.set_indexed_bond_potential(0, 2, Box::new(Harmonic { k: 1.0, x0: 1.05 }));
            let model = ConstraintModel::hydrogen_bonds(&system);
            let pairs: Vec<(usize, usize)> = model.bonds.iter().map(|b| (b.i, b.j)).collect();
            assert_eq!(pairs, vec![(0, 1), (0, 2), (1, 2)]);
        }
    }

    #[test]
    fn branched_constraint_order_is_stable_across_bond_insertions() {
        let permutations = [
            [1, 2, 3],
            [1, 3, 2],
            [2, 1, 3],
            [2, 3, 1],
            [3, 1, 2],
            [3, 2, 1],
        ];
        for order in permutations {
            for _ in 0..32 {
                let mut center = Particle::with_position("C", Vector3D::new(5.0, 5.0, 5.0));
                center.mass = 12.0;
                let mut molecule = Molecule::new(center);
                for position in [
                    Vector3D::new(6.09, 5.0, 5.0),
                    Vector3D::new(5.0, 6.09, 5.0),
                    Vector3D::new(5.0, 5.0, 6.09),
                ] {
                    let mut hydrogen = Particle::with_position("H", position);
                    hydrogen.mass = 1.0;
                    molecule.push_unbonded(hydrogen);
                }
                for hydrogen in order {
                    molecule.add_bond(0, hydrogen);
                }
                let mut system = System::with_cell(UnitCell::cubic(20.0));
                system.add_molecule(molecule);
                system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 1.09 }));
                let model = ConstraintModel::hydrogen_bonds(&system);
                let pairs: Vec<(usize, usize)> = model.bonds.iter().map(|b| (b.i, b.j)).collect();
                assert_eq!(pairs, vec![(0, 1), (0, 2), (0, 3)]);
            }
        }
    }

    #[test]
    fn position_monitor_checks_bond_tolerance_periodicity_and_finiteness() {
        use super::DistanceConstraint;

        let cell = UnitCell::cubic(20.0);
        let mut model = ConstraintModel {
            waters: Vec::new(),
            bonds: vec![DistanceConstraint {
                i: 0,
                j: 1,
                distance: 1.0,
            }],
            span_groups: Vec::new(),
            contiguous_water_start: None,
            desc: None,
        };
        let mut positions = vec![
            Vector3D::new(9.5, 0.0, 0.0),
            Vector3D::new(-9.49991, 0.0, 0.0),
        ];
        let measured = model.monitor_positions(&cell, &positions).unwrap();
        assert!((measured - 0.00009).abs() < 1e-12);
        positions[1][0] = -9.49989;
        assert!(model
            .monitor_positions(&cell, &positions)
            .unwrap_err()
            .contains("relative distance error"));
        positions[1][0] = f64::NAN;
        assert!(model.monitor_positions(&cell, &positions).unwrap_err().contains("non-finite"));
        positions[1][0] = -9.5;
        for target in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            model.bonds[0].distance = target;
            assert!(model
                .monitor_positions(&cell, &positions)
                .unwrap_err()
                .contains("invalid target"));
        }
    }

    #[test]
    fn position_monitor_checks_all_three_water_distances() {
        let system = one_water();
        let model = ConstraintModel::hydrogen_bonds(&system);
        assert_eq!(model.waters.len(), 1);
        let mut positions = collect_positions(&system);
        let water = &model.waters[0];
        positions[water.hydrogen_a][0] += 0.00005;
        let pairs = [
            (water.oxygen, water.hydrogen_a, TIP3P_OH),
            (water.oxygen, water.hydrogen_b, TIP3P_OH),
            (water.hydrogen_a, water.hydrogen_b, tip3p_hh()),
        ];
        let expected = pairs
            .iter()
            .map(|&(i, j, target)| ((positions[i] - positions[j]).norm() - target).abs() / target)
            .fold(0.0_f64, f64::max);
        assert!(
            (model.monitor_positions(&system.cell, &positions).unwrap() - expected).abs() < 1e-12
        );
        positions[water.hydrogen_a][0] += 0.001;
        assert!(model.monitor_positions(&system.cell, &positions).is_err());
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "keep the complete independent reference comparison together"
    )]
    fn actual_constraint_impulses_match_independent_dense_reference() {
        use super::super::Integrator;
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/constraint_impulses/constraint-impulse-fixture.json"
        ))
        .unwrap();
        let reference: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/constraint_impulses/constraint-impulse-reference.json"
        ))
        .unwrap();
        let mut max_position_error = 0.0_f64;
        let mut max_velocity_error = 0.0_f64;
        let mut max_position_virial_error = 0.0_f64;
        let mut max_velocity_virial_error = 0.0_f64;
        let mut max_total_virial_error = 0.0_f64;
        for name in ["dimer", "water"] {
            let case = &fixture["cases"][name];
            for (step_index, dt) in [1.0, 2.0].into_iter().enumerate() {
                for periodic in [false, true] {
                    let mut system = System::with_cell(UnitCell::cubic(40.0));
                    let atom_count = case["masses_u"].as_array().unwrap().len();
                    let atom = |i: usize| {
                        let name = if i == 0 {
                            if name == "water" {
                                "O"
                            } else {
                                "C"
                            }
                        } else {
                            "H"
                        };
                        let xyz = &case["positions_nm"][i];
                        let vel = &case["velocities_nm_ps"][i];
                        let mut p = Particle::new(name);
                        p.mass = case["masses_u"][i].as_f64().unwrap();
                        p.position = Vector3D::new(
                            xyz[0].as_f64().unwrap() * 10.0
                                + if i == 0 && periodic { 40.0 } else { 0.0 },
                            xyz[1].as_f64().unwrap() * 10.0,
                            xyz[2].as_f64().unwrap() * 10.0,
                        );
                        p.velocity = Vector3D::new(
                            vel[0].as_f64().unwrap() * 0.01,
                            vel[1].as_f64().unwrap() * 0.01,
                            vel[2].as_f64().unwrap() * 0.01,
                        );
                        p
                    };
                    let mut molecule = Molecule::new(atom(0));
                    for i in 1..atom_count {
                        molecule.add_particle_bonded_to(0, atom(i));
                    }
                    system.add_molecule(molecule);
                    system.set_bond_potential(
                        (if name == "water" { "O" } else { "C" }, "H"),
                        Box::new(Harmonic { k: 0.0, x0: 1.0 }),
                    );
                    if name == "water" {
                        system.set_angle_potential(
                            ("H", "O", "H"),
                            Box::new(Harmonic {
                                k: 0.0,
                                x0: std::f64::consts::FRAC_PI_2,
                            }),
                        );
                    }
                    let mut plain_system = system.clone();
                    let mut diagnostic = VelocityVerlet::new(dt)
                        .with_constraint_impulse_diagnostics()
                        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
                    let mut plain = VelocityVerlet::new(dt)
                        .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
                    assert!(diagnostic.constraint_impulse_diagnostic().unwrap().is_none());
                    diagnostic.setup(&mut system);
                    plain.setup(&mut plain_system);
                    assert!(diagnostic.constraint_impulse_diagnostic().unwrap().is_none());
                    diagnostic.integrate(&mut system);
                    plain.integrate(&mut plain_system);
                    let output = diagnostic.constraint_impulse_diagnostic().unwrap().unwrap();
                    assert_eq!(output.timestep_fs, dt);
                    let expected = &reference["results"][name][step_index];
                    for i in 0..atom_count {
                        for axis in 0..3 {
                            let shifted = if i == 0 && periodic && axis == 0 {
                                40.0
                            } else {
                                0.0
                            };
                            let expected_position =
                                expected["positions_nm"][i][axis].as_f64().unwrap() * 10.0;
                            let expected_velocity =
                                expected["velocities_nm_ps"][i][axis].as_f64().unwrap() * 0.01;
                            max_position_error = max_position_error.max(
                                (system.particles().position[i][axis]
                                    - shifted
                                    - expected_position)
                                    .abs(),
                            );
                            max_velocity_error = max_velocity_error.max(
                                (system.particles().velocity[i][axis] - expected_velocity).abs(),
                            );
                            assert!(
                                (system.particles().position[i][axis]
                                    - shifted
                                    - expected_position)
                                    .abs()
                                    < 1e-8,
                                "{name} dt={dt} position {i}:{axis}"
                            );
                            assert!(
                                (system.particles().velocity[i][axis] - expected_velocity).abs()
                                    < 1e-8,
                                "{name} dt={dt} velocity {i}:{axis}"
                            );
                            assert!(
                                (system.particles().position[i][axis]
                                    - plain_system.particles().position[i][axis])
                                    .abs()
                                    < 1e-14
                            );
                            assert!(
                                (system.particles().velocity[i][axis]
                                    - plain_system.particles().velocity[i][axis])
                                    .abs()
                                    < 1e-14
                            );
                        }
                    }
                    for (field, tensor) in [
                        ("position_projection_virial_kj_mol", output.position_virial),
                        ("velocity_projection_virial_kj_mol", output.velocity_virial),
                        ("candidate_step_average_virial_kj_mol", output.step_average_virial),
                    ] {
                        for i in 0..3 {
                            for j in 0..3 {
                                let actual = units::to(tensor[i][j], "kJ/mol").unwrap();
                                let want = expected[field][i][j].as_f64().unwrap();
                                match field {
                                    "position_projection_virial_kj_mol" => {
                                        max_position_virial_error =
                                            max_position_virial_error.max((actual - want).abs());
                                    }
                                    "velocity_projection_virial_kj_mol" => {
                                        max_velocity_virial_error =
                                            max_velocity_virial_error.max((actual - want).abs());
                                    }
                                    _ => {
                                        max_total_virial_error =
                                            max_total_virial_error.max((actual - want).abs());
                                    }
                                }
                                assert!((actual - want).abs() < 0.002, "{name} dt={dt} periodic={periodic} {field} {i}:{j}: {actual} vs {want}");
                            }
                        }
                    }
                }
            }
        }
        eprintln!("constraint impulse max errors: positions_A={max_position_error:e} velocities_A_fs={max_velocity_error:e} position_virial_kj_mol={max_position_virial_error:e} velocity_virial_kj_mol={max_velocity_virial_error:e} total_virial_kj_mol={max_total_virial_error:e}");
    }

    #[test]
    fn constraint_impulse_diagnostic_is_invalidated_on_a_failed_step() {
        use super::super::Integrator;
        let mut system = carbon_hydrogen();
        let mut integrator = VelocityVerlet::new(1.0)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
            .with_constraint_impulse_diagnostics();
        integrator.setup(&mut system);
        integrator.integrate(&mut system);
        assert!(integrator.constraint_impulse_diagnostic().unwrap().is_some());
        integrator = integrator.with_constraint_impulse_diagnostics();
        assert!(integrator.constraint_impulse_diagnostic().unwrap().is_none());
        integrator.integrate(&mut system);
        assert!(integrator.constraint_impulse_diagnostic().unwrap().is_some());
        system.particles_mut().position[1][0] = f64::NAN;
        let failed = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            integrator.integrate(&mut system);
        }));
        assert!(failed.is_err());
        assert!(integrator.constraint_impulse_diagnostic().unwrap().is_none());
    }

    #[test]
    fn impulse_diagnostic_does_not_invent_an_unconstrained_result() {
        use super::super::Integrator;
        let mut system = carbon_hydrogen();
        let mut integrator = VelocityVerlet::new(1.0).with_constraint_impulse_diagnostics();
        integrator.setup(&mut system);
        integrator.integrate(&mut system);
        assert!(integrator.constraint_impulse_diagnostic().unwrap().is_none());
    }

    #[test]
    fn constraint_impulse_diagnostic_rejects_changed_cell() {
        use super::super::Integrator;
        let mut system = carbon_hydrogen();
        let mut integrator = VelocityVerlet::new(1.0)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
            .with_constraint_impulse_diagnostics();
        integrator.setup(&mut system);
        integrator.integrate(&mut system);
        assert!(integrator.constraint_impulse_diagnostic().unwrap().is_some());
        system.cell.scale_mut(1.01 * Matrix3::one());
        integrator.integrate(&mut system);
        assert!(integrator.constraint_impulse_diagnostic().unwrap_err().contains("cell changed"));
        system.cell.scale_mut((1.0 / 1.01) * Matrix3::one());
        integrator.integrate(&mut system);
        assert!(integrator.constraint_impulse_diagnostic().unwrap_err().contains("cell changed"));
    }

    #[test]
    fn constraint_impulse_diagnostic_rejects_changed_structure() {
        use super::super::Integrator;
        let mut system = carbon_hydrogen();
        let mut integrator = VelocityVerlet::new(1.0)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
            .with_constraint_impulse_diagnostics();
        integrator.setup(&mut system);
        integrator.integrate(&mut system);
        assert!(integrator.constraint_impulse_diagnostic().unwrap().is_some());
        system.particles_mut().mass[1] += 0.01;
        integrator.integrate(&mut system);
        assert!(integrator
            .constraint_impulse_diagnostic()
            .unwrap_err()
            .contains("structure changed"));
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "keep the complete independent reference comparison together"
    )]
    fn force_driven_constraint_impulses_match_independent_reference() {
        use super::super::Integrator;
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/constraint_impulses/constraint-impulse-force-fixture.json"
        ))
        .unwrap();
        let reference: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/constraint_impulses/constraint-impulse-force-reference.json"
        ))
        .unwrap();
        let mut max_position = 0.0_f64;
        let mut max_velocity = 0.0_f64;
        let mut max_force = 0.0_f64;
        let mut max_virial = 0.0_f64;
        for (index, dt) in [1.0, 2.0].into_iter().enumerate() {
            for periodic in [false, true] {
                let mut system = System::with_cell(UnitCell::cubic(40.0));
                let atom = |i: usize| {
                    let xyz = &fixture["positions_nm"][i];
                    let vel = &fixture["velocities_nm_ps"][i];
                    let mut p = Particle::new(["C", "H", "X"][i]);
                    p.mass = fixture["masses_u"][i].as_f64().unwrap();
                    p.position = Vector3D::new(
                        xyz[0].as_f64().unwrap() * 10.0
                            + if i == 0 && periodic { 40.0 } else { 0.0 },
                        xyz[1].as_f64().unwrap() * 10.0,
                        xyz[2].as_f64().unwrap() * 10.0,
                    );
                    p.velocity = Vector3D::new(
                        vel[0].as_f64().unwrap() * 0.01,
                        vel[1].as_f64().unwrap() * 0.01,
                        vel[2].as_f64().unwrap() * 0.01,
                    );
                    p
                };
                let mut molecule = Molecule::new(atom(0));
                molecule.add_particle_bonded_to(0, atom(1));
                molecule.add_particle_bonded_to(0, atom(2));
                system.add_molecule(molecule);
                system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
                system.set_bond_potential(
                    ("C", "X"),
                    Box::new(Harmonic {
                        k: units::from(1000.0, "kJ/mol/nm^2").unwrap(),
                        x0: 2.0,
                    }),
                );
                let expected = &reference["results"][index];
                let check_forces = |system: &System, key: &str| {
                    let mut largest = 0.0_f64;
                    for (i, force) in system.forces().iter().enumerate() {
                        for axis in 0..3 {
                            let actual = units::to(force[axis], "kJ/mol/nm").unwrap();
                            let want = expected[key][i][axis].as_f64().unwrap();
                            largest = largest.max((actual - want).abs());
                            assert!(
                                (actual - want).abs() < 1e-6,
                                "{key} {i}:{axis}: {actual} vs {want}"
                            );
                        }
                    }
                    largest
                };
                max_force = max_force.max(check_forces(&system, "initial_forces_kj_mol_nm"));
                let mut plain_system = system.clone();
                let mut diagnostic = VelocityVerlet::new(dt)
                    .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
                    .with_constraint_impulse_diagnostics();
                let mut plain =
                    VelocityVerlet::new(dt).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
                diagnostic.setup(&mut system);
                plain.setup(&mut plain_system);
                diagnostic.integrate(&mut system);
                plain.integrate(&mut plain_system);
                max_force = max_force.max(check_forces(&system, "final_forces_kj_mol_nm"));
                let output = diagnostic.constraint_impulse_diagnostic().unwrap().unwrap();
                assert_eq!(output.timestep_fs, dt);
                for i in 0..3 {
                    for axis in 0..3 {
                        let shift = if i == 0 && periodic && axis == 0 {
                            40.0
                        } else {
                            0.0
                        };
                        let pos = expected["positions_nm"][i][axis].as_f64().unwrap() * 10.0;
                        let vel = expected["velocities_nm_ps"][i][axis].as_f64().unwrap() * 0.01;
                        max_position = max_position
                            .max((system.particles().position[i][axis] - shift - pos).abs());
                        max_velocity =
                            max_velocity.max((system.particles().velocity[i][axis] - vel).abs());
                        assert!((system.particles().position[i][axis] - shift - pos).abs() < 1e-8);
                        assert!((system.particles().velocity[i][axis] - vel).abs() < 1e-8);
                        assert!(
                            (system.particles().position[i][axis]
                                - plain_system.particles().position[i][axis])
                                .abs()
                                < 1e-14
                        );
                        assert!(
                            (system.particles().velocity[i][axis]
                                - plain_system.particles().velocity[i][axis])
                                .abs()
                                < 1e-14
                        );
                    }
                }
                for (field, tensor) in [
                    ("position_projection_virial_kj_mol", output.position_virial),
                    ("velocity_projection_virial_kj_mol", output.velocity_virial),
                    ("candidate_step_average_virial_kj_mol", output.step_average_virial),
                ] {
                    for i in 0..3 {
                        for j in 0..3 {
                            let actual = units::to(tensor[i][j], "kJ/mol").unwrap();
                            let want = expected[field][i][j].as_f64().unwrap();
                            max_virial = max_virial.max((actual - want).abs());
                            assert!(
                                (actual - want).abs() < 0.002,
                                "dt={dt} periodic={periodic} {field} {i}:{j}: {actual} vs {want}"
                            );
                        }
                    }
                }
            }
        }
        eprintln!("force-driven constraint impulse max errors: positions_A={max_position:e} velocities_A_fs={max_velocity:e} forces_kj_mol_nm={max_force:e} virial_kj_mol={max_virial:e}");
    }

    #[test]
    fn constraint_impulse_diagnostic_rejects_ambiguous_or_invalid_images() {
        use super::DistanceConstraint;
        let model = ConstraintModel {
            waters: Vec::new(),
            bonds: vec![DistanceConstraint {
                i: 0,
                j: 1,
                distance: 20.0,
            }],
            span_groups: Vec::new(),
            contiguous_water_start: None,
            desc: None,
        };
        let positions = [Vector3D::zero(), Vector3D::new(20.0, 0.0, 0.0)];
        let masses = [1.0, 1.0];
        let corrections = [Vector3D::zero(), Vector3D::zero()];
        assert!(model
            .projection_moment(&UnitCell::cubic(40.0), &positions, &masses, &corrections)
            .unwrap_err()
            .contains("ambiguous"));
        assert!(model
            .projection_moment(
                &UnitCell::triclinic(40.0, 40.0, 40.0, 80.0, 90.0, 90.0),
                &positions,
                &masses,
                &corrections
            )
            .unwrap_err()
            .contains("orthorhombic"));
        assert!(model
            .projection_moment(&UnitCell::cubic(f64::INFINITY), &positions, &masses, &corrections)
            .unwrap_err()
            .contains("finite positive"));
        let invalid = [Vector3D::new(0.1, 0.0, 0.0), Vector3D::zero()];
        let safe = [Vector3D::zero(), Vector3D::new(1.0, 0.0, 0.0)];
        assert!(model
            .projection_moment(&UnitCell::cubic(40.0), &safe, &masses, &invalid)
            .unwrap_err()
            .contains("momentum"));
        let ring = ConstraintModel {
            waters: Vec::new(),
            bonds: vec![
                DistanceConstraint {
                    i: 0,
                    j: 1,
                    distance: 15.0,
                },
                DistanceConstraint {
                    i: 1,
                    j: 2,
                    distance: 15.0,
                },
                DistanceConstraint {
                    i: 2,
                    j: 0,
                    distance: 10.0,
                },
            ],
            span_groups: Vec::new(),
            contiguous_water_start: None,
            desc: None,
        };
        let ring_positions = [
            Vector3D::zero(),
            Vector3D::new(15.0, 0.0, 0.0),
            Vector3D::new(30.0, 0.0, 0.0),
        ];
        let ring_masses = [1.0; 3];
        let ring_corrections = [Vector3D::zero(); 3];
        assert!(ring
            .projection_moment(
                &UnitCell::cubic(40.0),
                &ring_positions,
                &ring_masses,
                &ring_corrections
            )
            .unwrap_err()
            .contains("cycle"));
    }

    #[test]
    fn constraint_impulse_components_are_additive_and_image_invariant() {
        use super::DistanceConstraint;
        let model = ConstraintModel {
            waters: Vec::new(),
            bonds: vec![
                DistanceConstraint {
                    i: 0,
                    j: 1,
                    distance: 2.0,
                },
                DistanceConstraint {
                    i: 2,
                    j: 3,
                    distance: 1.0,
                },
            ],
            span_groups: Vec::new(),
            contiguous_water_start: None,
            desc: None,
        };
        let cell = UnitCell::cubic(40.0);
        let mut positions = [
            Vector3D::new(39.0, 0.0, 0.0),
            Vector3D::new(1.0, 0.0, 0.0),
            Vector3D::new(10.0, 0.0, 0.0),
            Vector3D::new(11.0, 0.0, 0.0),
            Vector3D::zero(),
        ];
        let masses = [1.0; 5];
        let mut corrections = [
            Vector3D::new(0.2, 0.0, 0.0),
            Vector3D::new(-0.2, 0.0, 0.0),
            Vector3D::new(0.3, 0.0, 0.0),
            Vector3D::new(-0.3, 0.0, 0.0),
            Vector3D::zero(),
        ];
        let moment = model.projection_moment(&cell, &positions, &masses, &corrections).unwrap();
        assert!((moment[0][0] + 0.7).abs() < 1e-12);
        positions[1][0] += 40.0;
        assert_eq!(
            moment,
            model.projection_moment(&cell, &positions, &masses, &corrections).unwrap()
        );
        corrections[4][0] = 0.1;
        assert!(model
            .projection_moment(&cell, &positions, &masses, &corrections)
            .unwrap_err()
            .contains("unconstrained"));
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "keep the complete independent reference comparison together"
    )]
    fn scaled_settle_projection_matches_independent_old_cell_reference() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/constraint_impulses/cell-scale-settle-fixture.json"
        ))
        .unwrap();
        let reference: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/constraint_impulses/cell-scale-settle-reference.json"
        ))
        .unwrap();
        let scale: [f64; 3] = std::array::from_fn(|i| fixture["scale"][i].as_f64().unwrap());
        let mut max_position = 0.0_f64;
        let mut max_velocity = 0.0_f64;
        let mut max_virial = 0.0_f64;
        for translated in [false, true] {
            let old_cell = UnitCell::cubic(40.0);
            let new_cell = UnitCell::ortho(40.0 * scale[0], 40.0 * scale[1], 40.0 * scale[2]);
            let mut system = System::with_cell(old_cell);
            let atom = |i: usize| {
                let xyz = &fixture["positions_nm"][i];
                let mut p = Particle::new(if i == 0 { "O" } else { "H" });
                p.mass = fixture["masses_u"][i].as_f64().unwrap();
                p.position = Vector3D::new(
                    xyz[0].as_f64().unwrap() * 10.0 + if i == 1 && translated { 40.0 } else { 0.0 },
                    xyz[1].as_f64().unwrap() * 10.0,
                    xyz[2].as_f64().unwrap() * 10.0,
                );
                p
            };
            let mut molecule = Molecule::new(atom(0));
            molecule.add_particle_bonded_to(0, atom(1));
            molecule.add_particle_bonded_to(0, atom(2));
            system.add_molecule(molecule);
            system.set_bond_potential(("O", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
            system.set_angle_potential(
                ("H", "O", "H"),
                Box::new(Harmonic {
                    k: 0.0,
                    x0: std::f64::consts::FRAC_PI_2,
                }),
            );
            let model = ConstraintModel::hydrogen_bonds(&system);
            assert_eq!(model.waters.len(), 1);
            let old = collect_positions(&system);
            let masses = collect_masses(&system);
            let free: Vec<_> = old
                .iter()
                .map(|p| Vector3D::new(p[0] * scale[0], p[1] * scale[1], p[2] * scale[2]))
                .collect();
            let mut positions = free.clone();
            model.apply_positions(&new_cell, &old_cell, &masses, &old, &mut positions);
            let _ = model.monitor_positions(&new_cell, &positions).unwrap();
            let correction: Vec<_> = positions.iter().zip(&free).map(|(a, b)| *a - *b).collect();
            let position_virial =
                model.projection_moment(&old_cell, &old, &masses, &correction).unwrap();
            // The notional timestep is exactly one femtosecond.
            let half_velocity = correction.clone();
            let mut velocities = half_velocity.clone();
            model.apply_velocities(&new_cell, &masses, &positions, &mut velocities);
            let velocity_correction: Vec<_> =
                velocities.iter().zip(&half_velocity).map(|(a, b)| *a - *b).collect();
            let velocity_virial = model
                .projection_moment(&new_cell, &positions, &masses, &velocity_correction)
                .unwrap();
            let expected = &reference["reference"][if translated { "true" } else { "false" }];
            for atom in 0..3 {
                for axis in 0..3 {
                    let want_pos = expected["positions_nm"][atom][axis].as_f64().unwrap() * 10.0;
                    let want_vel =
                        expected["velocities_nm_ps"][atom][axis].as_f64().unwrap() * 0.01;
                    max_position = max_position.max((positions[atom][axis] - want_pos).abs());
                    max_velocity = max_velocity.max((velocities[atom][axis] - want_vel).abs());
                    assert!((positions[atom][axis] - want_pos).abs() < 1e-8);
                    assert!((velocities[atom][axis] - want_vel).abs() < 1e-8);
                }
            }
            for (field, tensor) in [
                ("position_projection_virial_kj_mol", position_virial),
                ("velocity_projection_virial_kj_mol", velocity_virial),
                ("candidate_step_average_virial_kj_mol", position_virial + velocity_virial),
            ] {
                for i in 0..3 {
                    for j in 0..3 {
                        let actual = units::to(tensor[i][j], "kJ/mol").unwrap();
                        let want = expected[field][i][j].as_f64().unwrap();
                        max_virial = max_virial.max((actual - want).abs());
                        assert!(
                            (actual - want).abs() < 0.002,
                            "{field} {i}:{j} translated={translated}: {actual} vs {want}"
                        );
                    }
                }
            }
            if !translated {
                let mut legacy = free.clone();
                model.apply_positions(&new_cell, &new_cell, &masses, &old, &mut legacy);
                let max_legacy = legacy
                    .iter()
                    .zip(&positions)
                    .flat_map(|(a, b)| (0..3).map(move |axis| (a[axis] - b[axis]).abs()))
                    .fold(0.0_f64, f64::max);
                assert!(max_legacy > 1e-8, "legacy-cell control did not detect the defect");
            }
        }
        eprintln!("scaled SETTLE max errors: positions_A={max_position:e} velocities_A_fs={max_velocity:e} virial_kj_mol={max_virial:e}");
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "keep the complete independent reference comparison together"
    )]
    fn anisotropic_barostat_trace_matches_prescribed_scaled_settle_reference() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/constraint_impulses/cell-scale-settle-fixture.json"
        ))
        .unwrap();
        let reference: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/constraint_impulses/cell-scale-settle-reference.json"
        ))
        .unwrap();
        let scale: [f64; 3] = std::array::from_fn(|i| fixture["scale"][i].as_f64().unwrap());
        let target = Matrix3::new([[0.2, 0.0, 0.0], [0.0, -0.1, 0.0], [0.0, 0.0, -0.05]]);
        let mut max_position = 0.0_f64;
        let mut max_velocity = 0.0_f64;
        let mut max_virial = 0.0_f64;
        for translated in [false, true] {
            let mut system = System::with_cell(UnitCell::cubic(40.0));
            let atom = |i: usize| {
                let xyz = &fixture["positions_nm"][i];
                let mut p = Particle::new(if i == 0 { "O" } else { "H" });
                p.mass = fixture["masses_u"][i].as_f64().unwrap();
                p.position = Vector3D::new(
                    xyz[0].as_f64().unwrap() * 10.0 + if i == 1 && translated { 40.0 } else { 0.0 },
                    xyz[1].as_f64().unwrap() * 10.0,
                    xyz[2].as_f64().unwrap() * 10.0,
                );
                p
            };
            let mut molecule = Molecule::new(atom(0));
            molecule.add_particle_bonded_to(0, atom(1));
            molecule.add_particle_bonded_to(0, atom(2));
            system.add_molecule(molecule);
            system.set_bond_potential(("O", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
            system.set_angle_potential(
                ("H", "O", "H"),
                Box::new(Harmonic {
                    k: 0.0,
                    x0: std::f64::consts::FRAC_PI_2,
                }),
            );
            system.simulated_temperature(Some(0.0));
            let mut plain_system = system.clone();
            let mut barostat =
                AnisoBerendsenBarostat::with_compressibility(1.0, target, 10.0, 0.01)
                    .with_step_diagnostics()
                    .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
            let mut plain = AnisoBerendsenBarostat::with_compressibility(1.0, target, 10.0, 0.01)
                .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
            assert!(barostat.step_diagnostic().unwrap().is_none());
            barostat.setup(&mut system);
            plain.setup(&mut plain_system);
            assert!(barostat.step_diagnostic().unwrap().is_none());
            barostat.integrate(&mut system);
            plain.integrate(&mut plain_system);
            let first = barostat.step_diagnostic().unwrap().unwrap();
            for i in 0..3 {
                for j in 0..3 {
                    assert!(
                        (first.applied_scale[i][j] - if i == j { 1.0 } else { 0.0 }).abs() < 1e-12
                    );
                    assert!(
                        (first.next_scale[i][j] - if i == j { scale[i] } else { 0.0 }).abs()
                            < 1e-12
                    );
                    assert!(first.feedback_tensor[i][j].abs() < 1e-12);
                }
            }
            let old_positions = collect_positions(&system);
            let old_velocities = super::collect_velocities(&system);
            barostat.integrate(&mut system);
            plain.integrate(&mut plain_system);
            let second = barostat.step_diagnostic().unwrap().unwrap();
            assert_eq!(second.timestep_fs, 1.0);
            let old_lengths = second.previous_cell.lengths();
            let new_lengths = second.current_cell.lengths();
            for axis in 0..3 {
                assert!((old_lengths[axis] - 40.0).abs() < 1e-12);
                assert!((new_lengths[axis] - 40.0 * scale[axis]).abs() < 1e-12);
                for other in 0..3 {
                    assert!(
                        (second.applied_scale[axis][other]
                            - if axis == other { scale[axis] } else { 0.0 })
                        .abs()
                            < 1e-12
                    );
                    assert!(
                        (second.next_scale[axis][other]
                            - if axis == other { scale[axis] } else { 0.0 })
                        .abs()
                            < 1e-12
                    );
                    assert!(second.feedback_tensor[axis][other].abs() < 1e-12);
                }
            }
            let expected = &reference["reference"][if translated { "true" } else { "false" }];
            let impulse = second.constraint_impulse.unwrap();
            for atom in 0..3 {
                for axis in 0..3 {
                    let pos = expected["positions_nm"][atom][axis].as_f64().unwrap() * 10.0;
                    let vel = expected["velocities_nm_ps"][atom][axis].as_f64().unwrap() * 0.01;
                    let actual = system.particles().position[atom][axis];
                    let velocity = system.particles().velocity[atom][axis];
                    max_position = max_position.max((actual - pos).abs());
                    max_velocity = max_velocity.max((velocity - vel).abs());
                    assert!((actual - pos).abs() < 1e-8);
                    assert!((velocity - vel).abs() < 1e-8);
                    assert!((actual - plain_system.particles().position[atom][axis]).abs() < 1e-14);
                    assert!(
                        (velocity - plain_system.particles().velocity[atom][axis]).abs() < 1e-14
                    );
                    assert!((second.feedback_positions[atom][axis] - actual).abs() < 1e-14);
                    let free = old_positions[atom][axis] * scale[axis] + old_velocities[atom][axis];
                    let expected_half = old_velocities[atom][axis] + (actual - free);
                    assert!((second.feedback_velocities[atom][axis] - expected_half).abs() < 1e-12);
                }
            }
            for (field, tensor) in [
                ("position_projection_virial_kj_mol", impulse.position_virial),
                ("velocity_projection_virial_kj_mol", impulse.velocity_virial),
                ("candidate_step_average_virial_kj_mol", impulse.step_average_virial),
            ] {
                for i in 0..3 {
                    for j in 0..3 {
                        let actual = units::to(tensor[i][j], "kJ/mol").unwrap();
                        let want = expected[field][i][j].as_f64().unwrap();
                        max_virial = max_virial.max((actual - want).abs());
                        assert!(
                            (actual - want).abs() < 0.002,
                            "{field} {i}:{j}: {actual} vs {want}"
                        );
                    }
                }
            }
        }
        eprintln!("scaled barostat trace max errors: positions_A={max_position:e} velocities_A_fs={max_velocity:e} virial_kj_mol={max_virial:e}");
    }

    #[test]
    fn isotropic_barostat_trace_records_timing_and_invalidates_on_failure() {
        let mut system = carbon_hydrogen();
        system.simulated_temperature(Some(0.0));
        let mut plain_system = system.clone();
        let mut diagnostic = BerendsenBarostat::with_compressibility(1.0, 1.0, 10.0, 0.6)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
            .with_step_diagnostics();
        let mut plain = BerendsenBarostat::with_compressibility(1.0, 1.0, 10.0, 0.6)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        assert!(diagnostic.step_diagnostic().unwrap().is_none());
        diagnostic.setup(&mut system);
        plain.setup(&mut plain_system);
        assert!(diagnostic.step_diagnostic().unwrap().is_none());
        diagnostic.integrate(&mut system);
        plain.integrate(&mut plain_system);
        let first = diagnostic.step_diagnostic().unwrap().unwrap();
        let scale = (0.94_f64).cbrt();
        for i in 0..3 {
            for j in 0..3 {
                assert!((first.applied_scale[i][j] - if i == j { 1.0 } else { 0.0 }).abs() < 1e-12);
                assert!((first.next_scale[i][j] - if i == j { scale } else { 0.0 }).abs() < 1e-12);
                assert!(first.feedback_tensor[i][j].abs() < 1e-12);
            }
        }
        let old_positions = collect_positions(&system);
        let old_velocities = super::collect_velocities(&system);
        diagnostic.integrate(&mut system);
        plain.integrate(&mut plain_system);
        let second = diagnostic.step_diagnostic().unwrap().unwrap();
        assert!(second.constraint_impulse.is_some());
        for axis in 0..3 {
            assert!((second.previous_cell.lengths()[axis] - 20.0).abs() < 1e-12);
            assert!((second.current_cell.lengths()[axis] - 20.0 * scale).abs() < 1e-12);
            assert!((second.applied_scale[axis][axis] - scale).abs() < 1e-12);
            assert!(second.feedback_tensor[axis][axis].abs() < 1e-12);
            for atom in 0..2 {
                let position = system.particles().position[atom][axis];
                let velocity = system.particles().velocity[atom][axis];
                assert!((position - plain_system.particles().position[atom][axis]).abs() < 1e-14);
                assert!((velocity - plain_system.particles().velocity[atom][axis]).abs() < 1e-14);
                assert!((second.feedback_positions[atom][axis] - position).abs() < 1e-14);
                let free = old_positions[atom][axis] * scale + old_velocities[atom][axis];
                let expected_half = old_velocities[atom][axis] + (position - free);
                assert!((second.feedback_velocities[atom][axis] - expected_half).abs() < 1e-12);
            }
        }
        system.particles_mut().position[1][0] = f64::NAN;
        let failed = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            diagnostic.integrate(&mut system);
        }));
        assert!(failed.is_err());
        assert!(diagnostic.step_diagnostic().unwrap().is_none());
    }

    #[test]
    fn barostat_trace_rejects_ambiguous_images_and_changed_structure() {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let mut carbon = Particle::new("C");
        carbon.mass = 12.0;
        let mut hydrogen = Particle::new("H");
        hydrogen.mass = 1.0;
        hydrogen.position = Vector3D::new(10.0, 0.0, 0.0);
        let mut molecule = Molecule::new(carbon);
        molecule.add_particle_bonded_to(0, hydrogen);
        system.add_molecule(molecule);
        system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 10.0 }));
        system.simulated_temperature(Some(0.0));
        let mut barostat = BerendsenBarostat::with_compressibility(1.0, 0.0, 10.0, 0.01)
            .with_step_diagnostics()
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        barostat.setup(&mut system);
        barostat.integrate(&mut system);
        assert!(barostat.step_diagnostic().unwrap_err().contains("ambiguous"));

        let mut system = carbon_hydrogen();
        system.simulated_temperature(Some(0.0));
        let mut barostat = BerendsenBarostat::with_compressibility(1.0, 0.0, 10.0, 0.01)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
            .with_step_diagnostics();
        barostat.setup(&mut system);
        barostat.integrate(&mut system);
        assert!(barostat.step_diagnostic().unwrap().is_some());
        system.particles_mut().mass[1] += 0.01;
        barostat.integrate(&mut system);
        assert!(barostat.step_diagnostic().unwrap_err().contains("structure changed"));
    }

    fn pair_distance(system: &System, i: usize, j: usize) -> f64 {
        let mut delta = system.particles().position[i] - system.particles().position[j];
        system.cell.vector_image(&mut delta);
        delta.norm()
    }

    fn assert_tip3p_geometry(system: &System) {
        let hh = tip3p_hh();
        for molecule in system.molecules() {
            let start = molecule.start();
            let oh_a = pair_distance(system, start, start + 1);
            let oh_b = pair_distance(system, start, start + 2);
            let separation = pair_distance(system, start + 1, start + 2);
            assert!((oh_a - TIP3P_OH).abs() < GEOMETRY_TOLERANCE, "O-H {oh_a} A");
            assert!((oh_b - TIP3P_OH).abs() < GEOMETRY_TOLERANCE, "O-H {oh_b} A");
            assert!(
                (separation - hh).abs() < GEOMETRY_TOLERANCE,
                "H-H {separation} A, target {hh}"
            );
        }
    }

    #[test]
    fn settle_matches_shake_and_restores_tip3p() {
        let system = one_water();
        let model = ConstraintModel::hydrogen_bonds(&system);
        assert_eq!(model.waters.len(), 1);
        assert!(model.bonds.is_empty());
        assert_eq!(model.frozen(), 3);
        let old = collect_positions(&system);
        let masses = collect_masses(&system);
        let mut settled = old.clone();
        assert!(settle_water(&model.waters[0], &system.cell, &system.cell, &old, &mut settled));
        for index in 0..3 {
            assert!(
                (settled[index] - old[index]).norm() < 1.0e-10,
                "already constrained water moved by {}",
                (settled[index] - old[index]).norm()
            );
        }

        let mut perturbed = old.clone();
        perturbed[0] += Vector3D::new(0.004, -0.002, 0.003);
        perturbed[1] += Vector3D::new(0.02, -0.01, 0.008);
        perturbed[2] += Vector3D::new(-0.015, 0.012, -0.006);
        let mut by_settle = perturbed.clone();
        assert!(
            settle_water(&model.waters[0], &system.cell, &system.cell, &old, &mut by_settle),
            "SETTLE did not recover the target distances"
        );
        let mut by_shake = perturbed.clone();
        let distances = water_distances(&model.waters[0]);
        shake_distances(&distances, &system.cell, &system.cell, &masses, &old, &mut by_shake);
        for index in 0..3 {
            let gap = (by_settle[index] - by_shake[index]).norm();
            assert!(gap < GEOMETRY_TOLERANCE, "SETTLE and SHAKE differ by {gap} A");
        }
        let mut weight = 0.0;
        let mut center_shift = Vector3D::zero();
        for index in 0..3 {
            weight += masses[index];
            center_shift += (by_settle[index] - perturbed[index]) * masses[index];
        }
        assert!((center_shift / weight).norm() < 1.0e-10);
        assert!((pair_distance_of(&by_settle, 0, 1) - TIP3P_OH).abs() < GEOMETRY_TOLERANCE);
        assert!((pair_distance_of(&by_settle, 0, 2) - TIP3P_OH).abs() < GEOMETRY_TOLERANCE);
        assert!((pair_distance_of(&by_settle, 1, 2) - tip3p_hh()).abs() < GEOMETRY_TOLERANCE);
    }

    fn pair_distance_of(positions: &[Vector3D], i: usize, j: usize) -> f64 {
        (positions[i] - positions[j]).norm()
    }

    #[test]
    fn asymmetric_water_uses_shake_and_heavy_bonds_stay_free() {
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        add_water(&mut system, Vector3D::new(5.0, 5.0, 5.0));
        system.set_indexed_bond_potential(0, 1, Box::new(Harmonic { k: 1.0, x0: 0.95 }));
        system.set_indexed_bond_potential(0, 2, Box::new(Harmonic { k: 1.0, x0: 1.05 }));
        system.set_angle_potential(
            ("H", "O", "H"),
            Box::new(Harmonic {
                k: 1.0,
                x0: tip3p_angle(),
            }),
        );
        let mut carbon = Molecule::new(Particle::with_position("C", Vector3D::new(15.0, 5.0, 5.0)));
        carbon
            .add_particle_bonded_to(0, Particle::with_position("C", Vector3D::new(16.5, 5.0, 5.0)));
        system.add_molecule(carbon);
        system.set_bond_potential(("C", "C"), Box::new(Harmonic { k: 1.0, x0: 1.4 }));
        let model = ConstraintModel::hydrogen_bonds(&system);
        assert!(model.waters.is_empty());
        assert_eq!(model.bonds.len(), 3);
        assert_eq!(model.frozen(), 3);
        assert!(model.bonds.iter().all(|bond| bond.i < 3 && bond.j < 3));
    }

    #[test]
    fn hydrogen_mass_limit_excludes_helium_and_includes_deuterium() {
        const {
            assert!(1.008 <= HYDROGEN_MASS_LIMIT);
            assert!(2.014 <= HYDROGEN_MASS_LIMIT);
            assert!(4.0026 > HYDROGEN_MASS_LIMIT);
        }
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let mut molecule =
            Molecule::new(Particle::with_position("C", Vector3D::new(0.0, 0.0, 0.0)));
        let mut hydrogen = Particle::with_position("H", Vector3D::new(1.2, 0.0, 0.0));
        hydrogen.mass = 1.008;
        molecule.add_particle_bonded_to(0, hydrogen);
        system.add_molecule(molecule);
        system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 1.0, x0: 1.09 }));
        let model = ConstraintModel::hydrogen_bonds(&system);
        assert_eq!(model.frozen(), 1);
        assert!((model.bonds[0].distance - 1.09).abs() < 1.0e-12);
    }

    #[test]
    fn unconstrained_motion_is_the_default_and_constraints_hold_the_bond() {
        let mut flexible = carbon_hydrogen();
        flexible.particles_mut().velocity[1] = Vector3D::new(0.01, 0.0, 0.0);
        let mut integrator = VelocityVerlet::new(2.0);
        integrator.setup(&mut flexible);
        integrator.integrate(&mut flexible);
        assert!(pair_distance(&flexible, 0, 1) > 1.10);

        let mut constrained = carbon_hydrogen();
        constrained.particles_mut().velocity[1] = Vector3D::new(0.01, 0.0, 0.0);
        let mut integrator =
            VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        integrator.setup(&mut constrained);
        let direction = constrained.particles().position[1] - constrained.particles().position[0];
        let relative = constrained.particles().velocity[1] - constrained.particles().velocity[0];
        assert!((relative * direction).abs() / direction.norm() < 1.0e-12);
        integrator.integrate(&mut constrained);
        assert!((pair_distance(&constrained, 0, 1) - 1.09).abs() < GEOMETRY_TOLERANCE);

        let md = MolecularDynamics::new(2.0);
        assert_eq!(md.degrees_of_freedom(&constrained), DegreesOfFreedom::Particles);
        let constrained_md = MolecularDynamics::from_integrator(Box::new(
            VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
        ));
        assert_eq!(constrained_md.degrees_of_freedom(&constrained), DegreesOfFreedom::Frozen(1));
    }

    fn carbon_hydrogen() -> System {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let mut molecule =
            Molecule::new(Particle::with_position("C", Vector3D::new(5.0, 5.0, 5.0)));
        molecule
            .add_particle_bonded_to(0, Particle::with_position("H", Vector3D::new(6.09, 5.0, 5.0)));
        system.add_molecule(molecule);
        system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 1.0, x0: 1.09 }));
        system
    }

    #[test]
    fn barostats_keep_constrained_water_geometry() {
        let mut isotropic = one_water();
        isotropic.particles_mut().velocity[0] = Vector3D::new(0.01, 0.0, 0.0);
        let mut barostat = BerendsenBarostat::with_compressibility(2.0, 0.0, 1.0, 1.0e7)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        barostat.setup(&mut isotropic);
        let length = isotropic.cell.a();
        barostat.integrate(&mut isotropic);
        barostat.integrate(&mut isotropic);
        assert!((isotropic.cell.a() - length).abs() > 1.0e-6);
        assert_tip3p_geometry(&isotropic);

        let mut anisotropic = one_water();
        anisotropic.particles_mut().velocity[0] = Vector3D::new(0.01, 0.0, 0.0);
        let mut barostat =
            AnisoBerendsenBarostat::hydrostatic_with_compressibility(2.0, 0.0, 1.0, 1.0e7)
                .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        barostat.setup(&mut anisotropic);
        barostat.integrate(&mut anisotropic);
        barostat.integrate(&mut anisotropic);
        assert_tip3p_geometry(&anisotropic);
    }

    #[test]
    fn isolated_constrained_water_holds_kinetic_energy() {
        let mut system = one_water();
        let mut velocities = BoltzmannVelocities::new(310.15);
        velocities.init(&mut system);
        let mut dynamics = MolecularDynamics::from_integrator(Box::new(
            VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
        ));
        dynamics.setup(&mut system);
        let kinetic = system.kinetic_energy();
        assert!(kinetic > 0.0);
        for _ in 0..200 {
            dynamics.propagate(&mut system);
        }
        let relative = (system.kinetic_energy() - kinetic).abs() / kinetic;
        assert!(relative < 1.0e-8, "relative kinetic change {relative}");
        assert_tip3p_geometry(&system);
    }

    fn tip3p_box() -> System {
        // Jorgensen et al., J. Chem. Phys. 79, 926 (1983): r(OH) = 0.9572 Å,
        // angle = 104.52°, q(O) = -0.834, q(H) = 0.417, σ = 3.15061 Å,
        // ε = 0.1521 kcal/mol. The spring constants only expose a broken
        // constraint in the energy; SETTLE holds the published geometry.
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        for ix in 0..2 {
            for iy in 0..2 {
                add_water(
                    &mut system,
                    Vector3D::new(5.0 + f64::from(ix) * 6.0, 5.0 + f64::from(iy) * 6.0, 8.0),
                );
            }
        }
        let epsilon = units::from(0.1521, "kcal/mol").expect("TIP3P epsilon");
        system.set_pair_potential(
            ("O", "O"),
            PairInteraction::force_shifted(
                Box::new(LennardJones {
                    sigma: 3.15061,
                    epsilon,
                }),
                8.0,
            ),
        );
        system.set_pair_potential(("O", "H"), PairInteraction::new(Box::new(NullPotential), 8.0));
        system.set_pair_potential(("H", "H"), PairInteraction::new(Box::new(NullPotential), 8.0));
        system.set_bond_potential(
            ("O", "H"),
            Box::new(Harmonic {
                k: units::from(450.0, "kcal/mol/A^2").expect("bond k"),
                x0: TIP3P_OH,
            }),
        );
        system.set_angle_potential(
            ("H", "O", "H"),
            Box::new(Harmonic {
                k: units::from(55.0, "kcal/mol/rad^2").expect("angle k"),
                x0: tip3p_angle(),
            }),
        );
        let mut ewald = Ewald::new(8.0, 6, None);
        ewald.set_restriction(PairRestriction::Exclude13);
        system.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));
        system
    }

    fn relative_drift(system: &mut System, steps: usize) -> f64 {
        let mut velocities = BoltzmannVelocities::new(310.15);
        velocities.init(system);
        let mut dynamics = MolecularDynamics::from_integrator(Box::new(
            VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
        ));
        assert_eq!(dynamics.degrees_of_freedom(system), DegreesOfFreedom::Frozen(12));
        dynamics.setup(system);
        assert_tip3p_geometry(system);
        let energy = system.total_energy();
        let kinetic = system.kinetic_energy();
        assert!(energy.is_finite() && kinetic.is_finite());
        let scale = energy.abs().max(kinetic.abs()).max(1.0e-6);
        let mut worst = 0.0_f64;
        for _ in 0..steps {
            dynamics.propagate(system);
            assert_tip3p_geometry(system);
            let relative = (system.total_energy() - energy).abs() / scale;
            assert!(relative.is_finite());
            worst = worst.max(relative);
        }
        worst
    }

    #[test]
    fn tip3p_nve_drift_stays_inside_the_bound() {
        let mut system = tip3p_box();
        let worst = relative_drift(&mut system, DRIFT_STEPS);
        assert!(
            worst < RELATIVE_ENERGY_DRIFT,
            "relative energy drift {worst} over 1 ps exceeded {RELATIVE_ENERGY_DRIFT}"
        );
    }

    /// Manuscript Gate B: the 1 ps box for 1 ns. Ignored so CI stays at 1 ps.
    /// The relative bound was fixed from the 1 ps measurement before this run.
    #[test]
    #[ignore = "one-nanosecond run exceeds the CI 1 ps check"]
    fn tip3p_nve_drift_over_one_nanosecond() {
        const NANOSECOND_STEPS: usize = 500_000;
        let mut system = tip3p_box();
        let mut velocities = BoltzmannVelocities::new(310.15);
        velocities.init(&mut system);
        let mut dynamics = MolecularDynamics::from_integrator(Box::new(
            VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
        ));
        assert_eq!(dynamics.degrees_of_freedom(&system), DegreesOfFreedom::Frozen(12));
        dynamics.setup(&mut system);
        assert_tip3p_geometry(&system);
        let energy = system.total_energy();
        let kinetic = system.kinetic_energy();
        assert!(energy.is_finite() && kinetic.is_finite());
        let scale = energy.abs().max(kinetic.abs()).max(1.0e-6);
        eprintln!("gate B initial total {energy} kinetic {kinetic} scale {scale}");
        let started = std::time::Instant::now();
        let mut worst = 0.0_f64;
        let mut worst_step = 0_usize;
        for step in 1..=NANOSECOND_STEPS {
            dynamics.propagate(&mut system);
            assert_tip3p_geometry(&system);
            let relative = (system.total_energy() - energy).abs() / scale;
            assert!(relative.is_finite());
            if relative > worst {
                worst = relative;
                worst_step = step;
            }
            if step == 500 || step == 5_000 || step == 50_000 || step == NANOSECOND_STEPS {
                let elapsed_ps = step as f64 * 2.0 / 1_000.0;
                eprintln!(
                    "gate B {elapsed_ps} ps current {relative} worst {worst} at step {worst_step}"
                );
            }
        }
        eprintln!(
            "gate B finished in {:.1} s, bound {RELATIVE_ENERGY_DRIFT}",
            started.elapsed().as_secs_f64()
        );
        assert!(
            worst < RELATIVE_ENERGY_DRIFT,
            "relative energy drift {worst} over 1 ns exceeded {RELATIVE_ENERGY_DRIFT}"
        );
    }

    #[test]
    fn monitor_caches_verified_revision_and_detects_real_mutation() {
        use super::ConstraintMonitor;
        use std::sync::atomic::Ordering;

        let mut system = one_water();
        let monitor = ConstraintMonitor::hydrogen_bonds(&system).unwrap();
        let r0 = system.topology_revision();
        assert_eq!(monitor.verified_revision.load(Ordering::Relaxed), r0);

        // Non-structural particles_mut() bumps topology_revision, but inspect re-verifies
        // once and caches the new revision instead of re-fingerprinting every step.
        let _ = system.particles_mut();
        let r1 = system.topology_revision();
        assert_ne!(r1, r0);
        assert!(monitor.inspect(&system).is_ok());
        assert_eq!(monitor.verified_revision.load(Ordering::Relaxed), r1);

        // Real structural mutation must still be rejected.
        system.particles_mut().mass[0] += 1.0;
        assert!(monitor.inspect(&system).is_err());
    }

    #[test]
    fn connected_clusters_split_single_molecule_and_match_serial_shake() {
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        let mut c0 = Particle::with_position("C", Vector3D::new(2.0, 2.0, 2.0));
        c0.mass = 12.011;
        let mut mol = Molecule::new(c0);
        let add_h = |m: &mut Molecule, heavy: usize, offset: Vector3D| {
            let base = m.particles().position[heavy];
            let mut h = Particle::with_position("H", base + offset);
            h.mass = 1.008;
            m.add_particle_bonded_to(heavy, h);
        };
        let add_c = |m: &mut Molecule, prev: usize, pos: Vector3D| -> usize {
            let mut c = Particle::with_position("C", pos);
            c.mass = 12.011;
            let idx = m.size();
            m.add_particle_bonded_to(prev, c);
            idx
        };
        // Cluster 0: CH (1 bond)
        add_h(&mut mol, 0, Vector3D::new(1.09, 0.0, 0.0));
        // Cluster 1: CH2 (2 bonds)
        let c1 = add_c(&mut mol, 0, Vector3D::new(3.5, 2.0, 2.0));
        add_h(&mut mol, c1, Vector3D::new(0.0, 1.09, 0.0));
        add_h(&mut mol, c1, Vector3D::new(0.0, -1.09, 0.0));
        // Cluster 2: CH3 (3 bonds)
        let c2 = add_c(&mut mol, c1, Vector3D::new(5.0, 2.0, 2.0));
        add_h(&mut mol, c2, Vector3D::new(0.6, 0.8, 0.42));
        add_h(&mut mol, c2, Vector3D::new(0.6, -0.8, 0.42));
        add_h(&mut mol, c2, Vector3D::new(-0.5, 0.0, -0.968));
        // Cluster 3: CH2 (2 bonds)
        let c3 = add_c(&mut mol, c2, Vector3D::new(6.5, 2.0, 2.0));
        add_h(&mut mol, c3, Vector3D::new(0.0, 0.77, 0.77));
        add_h(&mut mol, c3, Vector3D::new(0.0, -0.77, 0.77));

        system.add_molecule(mol);
        system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 1.0, x0: 1.09 }));
        system.set_bond_potential(("C", "C"), Box::new(Harmonic { k: 1.0, x0: 1.54 }));

        let model = ConstraintModel::hydrogen_bonds(&system);
        assert_eq!(
            model.span_groups.len(),
            4,
            "single molecule should split into 4 disjoint clusters"
        );
        let desc = model.desc.as_ref().expect("topology descriptor");
        assert_eq!(desc.cluster_offsets, vec![0, 1, 3, 6, 8]);

        let old = collect_positions(&system);
        let masses = collect_masses(&system);
        let mut perturbed = old.clone();
        for (idx, p) in perturbed.iter_mut().enumerate() {
            p[0] += 0.015 * ((idx % 3) as f64 - 1.0);
            p[1] -= 0.012 * ((idx % 5) as f64 - 2.0);
            p[2] += 0.008 * ((idx % 2) as f64 - 0.5);
        }
        let mut by_clusters = perturbed.clone();
        let mut by_serial = perturbed.clone();
        model.apply_positions(&system.cell, &system.cell, &masses, &old, &mut by_clusters);
        shake_distances(&model.bonds, &system.cell, &system.cell, &masses, &old, &mut by_serial);
        for (a, b) in by_clusters.iter().zip(&by_serial) {
            assert!((*a - *b).norm() < 1e-9, "cluster vs serial SHAKE diff = {}", (*a - *b).norm());
        }
    }

    #[test]
    fn force_provider_constraint_hooks_dispatch_and_fallback_cleanly() {
        use super::{ConstraintMonitor, StepConstraints};
        use gumol_core::sys::{ConstraintTopologyDesc, ForceError, ForceProvider};
        use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
        use std::sync::Arc;

        struct MockConstraintProvider {
            handle: AtomicBool,
            pos_calls: AtomicUsize,
            vel_calls: AtomicUsize,
            mon_calls: AtomicUsize,
        }

        impl ForceProvider for MockConstraintProvider {
            fn forces(&self, system: &System) -> Vec<Vector3D> {
                vec![Vector3D::zero(); system.size()]
            }

            fn constrain_positions(
                &self,
                _topology: &ConstraintTopologyDesc,
                _cell: &UnitCell,
                _previous_cell: &UnitCell,
                _previous_positions: &[Vector3D],
                _positions: &mut [Vector3D],
                _shake_tol: f64,
                _monitor_tol: f64,
            ) -> Result<Option<f64>, ForceError> {
                let _ = self.pos_calls.fetch_add(1, Ordering::Relaxed);
                Ok(self.handle.load(Ordering::Relaxed).then_some(0.0))
            }

            fn constrain_velocities(
                &self,
                _topology: &ConstraintTopologyDesc,
                _cell: &UnitCell,
                _positions: &[Vector3D],
                _velocities: &mut [Vector3D],
                _radial_tol: f64,
            ) -> Result<Option<()>, ForceError> {
                let _ = self.vel_calls.fetch_add(1, Ordering::Relaxed);
                Ok(self.handle.load(Ordering::Relaxed).then_some(()))
            }

            fn monitor_constraints(
                &self,
                _topology: &ConstraintTopologyDesc,
                _cell: &UnitCell,
                _positions: &[Vector3D],
                _monitor_tol: f64,
            ) -> Result<Option<f64>, ForceError> {
                let _ = self.mon_calls.fetch_add(1, Ordering::Relaxed);
                Ok(self.handle.load(Ordering::Relaxed).then_some(1e-12))
            }
        }

        let mut system = one_water();
        let mock = Arc::new(MockConstraintProvider {
            handle: AtomicBool::new(true),
            pos_calls: AtomicUsize::new(0),
            vel_calls: AtomicUsize::new(0),
            mon_calls: AtomicUsize::new(0),
        });
        let fp: Arc<dyn ForceProvider> = mock.clone();
        system.set_force_provider(fp);

        let monitor = ConstraintMonitor::hydrogen_bonds(&system).unwrap();
        let geom = monitor.inspect(&system).unwrap();
        assert_eq!(geom.maximum_relative_error, 1e-12);
        assert_eq!(mock.mon_calls.load(Ordering::Relaxed), 1);

        let mut step_c = StepConstraints::new(ConstraintPolicy::HydrogenBonds);
        step_c.prepare(&mut system);
        assert_eq!(mock.pos_calls.load(Ordering::Relaxed), 1);
        assert_eq!(mock.vel_calls.load(Ordering::Relaxed), 1);

        // Returning Ok(None) must seamlessly fall back to CPU projection & monitor.
        mock.handle.store(false, Ordering::Relaxed);
        system.positions_mut()[1][0] += 0.02;
        step_c.constrain_positions(&mut system);
        step_c.constrain_velocities(&mut system);
        assert_tip3p_geometry(&system);
        assert!(monitor.inspect(&system).unwrap().maximum_relative_error < 1e-9);
        assert_eq!(mock.pos_calls.load(Ordering::Relaxed), 2);
        assert_eq!(mock.vel_calls.load(Ordering::Relaxed), 2);
        assert_eq!(mock.mon_calls.load(Ordering::Relaxed), 2);
    }
}
