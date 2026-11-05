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

use std::f64::consts::PI;

use log_once::warn_once;

use gumol_core::{Angle, Bond, System, UnitCell, Vector3D};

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
    HydrogenBonds,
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

struct ConstraintModel {
    waters: Vec<SettledWater>,
    bonds: Vec<DistanceConstraint>,
}

impl ConstraintModel {
    fn hydrogen_bonds(system: &System) -> ConstraintModel {
        let mut model = ConstraintModel {
            waters: Vec::new(),
            bonds: Vec::new(),
        };
        for molecule in system.molecules() {
            model.add_molecule(system, molecule.bonds(), molecule.angles(), molecule.size());
        }
        model
    }

    fn add_molecule(
        &mut self,
        system: &System,
        bonds: &std::collections::HashSet<Bond>,
        angles: &std::collections::HashSet<Angle>,
        size: usize,
    ) {
        let light_bonds: Vec<Bond> = bonds
            .iter()
            .copied()
            .filter(|bond| light_atom(system, bond.i(), bond.j()).is_some())
            .collect();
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

    fn apply_positions(
        &self,
        cell: &UnitCell,
        masses: &[f64],
        old: &[Vector3D],
        positions: &mut [Vector3D],
    ) {
        let mut fallback = Vec::new();
        for water in &self.waters {
            if !settle_water(water, cell, old, positions) {
                warn_once!("SETTLE did not converge; that water was constrained with SHAKE");
                fallback.extend(water_distances(water));
            }
        }
        shake_distances(&self.bonds, cell, masses, old, positions);
        shake_distances(&fallback, cell, masses, old, positions);
    }

    fn apply_velocities(
        &self,
        cell: &UnitCell,
        masses: &[f64],
        positions: &[Vector3D],
        velocities: &mut [Vector3D],
    ) {
        for _ in 0..SHAKE_MAX_ITERATIONS {
            for water in &self.waters {
                for constraint in water_distances(water) {
                    rattle_one(cell, masses, positions, velocities, constraint);
                }
            }
            for constraint in &self.bonds {
                rattle_one(cell, masses, positions, velocities, *constraint);
            }
            if self.worst_radial_velocity(cell, positions, velocities) < RADIAL_VELOCITY_TOLERANCE {
                return;
            }
        }
        panic!(
            "RATTLE did not converge after {SHAKE_MAX_ITERATIONS} iterations; worst radial velocity {} A/fs",
            self.worst_radial_velocity(cell, positions, velocities)
        );
    }

    fn worst_radial_velocity(
        &self,
        cell: &UnitCell,
        positions: &[Vector3D],
        velocities: &[Vector3D],
    ) -> f64 {
        let mut worst = 0.0_f64;
        for water in &self.waters {
            for constraint in water_distances(water) {
                worst = worst.max(radial_velocity(cell, positions, velocities, constraint));
            }
        }
        for constraint in &self.bonds {
            worst = worst.max(radial_velocity(cell, positions, velocities, *constraint));
        }
        worst
    }
}

pub(crate) struct StepConstraints {
    policy: ConstraintPolicy,
    model: Option<ConstraintModel>,
    previous: Vec<Vector3D>,
    masses: Vec<f64>,
    /// Constraint displacement of the latest position projection.
    correction: Vec<Vector3D>,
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
            masses: Vec::new(),
            correction: Vec::new(),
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
        if self.policy != ConstraintPolicy::HydrogenBonds {
            return;
        }
        self.previous.clear();
        for index in 0..system.size() {
            self.previous.push(system.particles().position[index]);
        }
    }

    pub(crate) fn constrain_positions(&mut self, system: &mut System) {
        self.ensure(system);
        if self.idle() {
            return;
        }
        if self.previous.len() != system.size() {
            self.save_positions(system);
        }
        let unconstrained = collect_positions(system);
        let mut positions = unconstrained.clone();
        if let Some(model) = self.model.as_ref() {
            model.apply_positions(&system.cell, &self.masses, &self.previous, &mut positions);
        }
        self.correction.clear();
        self.correction.extend(
            positions
                .iter()
                .zip(&unconstrained)
                .map(|(constrained, free)| *constrained - *free),
        );
        store_positions(system, &positions);
    }

    /// The position projection changes the half-step velocity. Without this
    /// update the final RATTLE step removes a radial component that the
    /// constraint displacement already accounted for, and the kinetic energy
    /// drifts.
    pub(crate) fn correct_half_step_velocity(&self, system: &mut System, timestep: f64) {
        if self.idle() || self.correction.len() != system.size() || timestep == 0.0 {
            return;
        }
        let inv_dt = 1.0 / timestep;
        let particles = system.particles_mut();
        for (velocity, correction) in particles.velocity.iter_mut().zip(&self.correction) {
            *velocity += *correction * inv_dt;
        }
    }

    pub(crate) fn constrain_velocities(&mut self, system: &mut System) {
        self.ensure(system);
        if self.idle() {
            return;
        }
        let positions = collect_positions(system);
        let mut velocities = collect_velocities(system);
        if let Some(model) = self.model.as_ref() {
            model.apply_velocities(&system.cell, &self.masses, &positions, &mut velocities);
        }
        store_velocities(system, &velocities);
    }
}

fn collect_masses(system: &System) -> Vec<f64> {
    let mut masses = Vec::with_capacity(system.size());
    for index in 0..system.size() {
        masses.push(system.particles().mass[index]);
    }
    masses
}

fn collect_positions(system: &System) -> Vec<Vector3D> {
    let mut positions = Vec::with_capacity(system.size());
    for index in 0..system.size() {
        positions.push(system.particles().position[index]);
    }
    positions
}

fn collect_velocities(system: &System) -> Vec<Vector3D> {
    let mut velocities = Vec::with_capacity(system.size());
    for index in 0..system.size() {
        velocities.push(system.particles().velocity[index]);
    }
    velocities
}

fn store_positions(system: &mut System, positions: &[Vector3D]) {
    let particles = system.particles_mut();
    for (index, position) in positions.iter().enumerate() {
        particles.position[index] = *position;
    }
}

fn store_velocities(system: &mut System, velocities: &[Vector3D]) {
    let particles = system.particles_mut();
    for (index, velocity) in velocities.iter().enumerate() {
        particles.velocity[index] = *velocity;
    }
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

fn shake_distances(
    constraints: &[DistanceConstraint],
    cell: &UnitCell,
    masses: &[f64],
    old: &[Vector3D],
    positions: &mut [Vector3D],
) {
    if constraints.is_empty() {
        return;
    }
    let mut worst = f64::MAX;
    for _ in 0..SHAKE_MAX_ITERATIONS {
        for constraint in constraints {
            shake_one(cell, masses, old, positions, *constraint);
        }
        worst = worst_distance_error(constraints, cell, positions);
        if worst < SHAKE_TOLERANCE {
            return;
        }
    }
    panic!(
        "SHAKE did not converge after {SHAKE_MAX_ITERATIONS} iterations; worst relative distance error {worst}"
    );
}

fn shake_one(
    cell: &UnitCell,
    masses: &[f64],
    old: &[Vector3D],
    positions: &mut [Vector3D],
    constraint: DistanceConstraint,
) {
    let i = constraint.i;
    let j = constraint.j;
    let direction = wrapped(cell, old[i] - old[j]);
    let separation = wrapped(cell, positions[i] - positions[j]);
    let reduced = 1.0 / masses[i] + 1.0 / masses[j];
    let denominator = 2.0 * reduced * (direction * separation);
    assert!(denominator.abs() > 1e-18, "SHAKE direction vanished for atoms {i} and {j}");
    let lambda = (constraint.distance * constraint.distance - separation.norm2()) / denominator;
    positions[i] += direction * (lambda / masses[i]);
    positions[j] -= direction * (lambda / masses[j]);
}

fn worst_distance_error(
    constraints: &[DistanceConstraint],
    cell: &UnitCell,
    positions: &[Vector3D],
) -> f64 {
    let mut worst = 0.0_f64;
    for constraint in constraints {
        let separation = wrapped(cell, positions[constraint.i] - positions[constraint.j]).norm();
        worst = worst.max((separation - constraint.distance).abs() / constraint.distance);
    }
    worst
}

fn rattle_one(
    cell: &UnitCell,
    masses: &[f64],
    positions: &[Vector3D],
    velocities: &mut [Vector3D],
    constraint: DistanceConstraint,
) {
    let i = constraint.i;
    let j = constraint.j;
    let direction = wrapped(cell, positions[i] - positions[j]);
    let relative = velocities[i] - velocities[j];
    let reduced = 1.0 / masses[i] + 1.0 / masses[j];
    let denominator = reduced * direction.norm2();
    assert!(denominator > 1e-18, "RATTLE direction vanished for atoms {i} and {j}");
    let kappa = -(relative * direction) / denominator;
    velocities[i] += direction * (kappa / masses[i]);
    velocities[j] -= direction * (kappa / masses[j]);
}

fn radial_velocity(
    cell: &UnitCell,
    positions: &[Vector3D],
    velocities: &[Vector3D],
    constraint: DistanceConstraint,
) -> f64 {
    let direction = wrapped(cell, positions[constraint.i] - positions[constraint.j]);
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

fn settle_water(
    water: &SettledWater,
    cell: &UnitCell,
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
        positions[oxygen] + wrapped(cell, positions[hydrogen_a] - positions[oxygen]),
        positions[oxygen] + wrapped(cell, positions[hydrogen_b] - positions[oxygen]),
    ];
    let old_oxygen = old[oxygen];
    let old_a = old_oxygen + wrapped(cell, old[hydrogen_a] - old_oxygen);
    let old_b = old_oxygen + wrapped(cell, old[hydrogen_b] - old_oxygen);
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
    use gumol_core::{DegreesOfFreedom, Molecule, Particle, System, UnitCell, Vector3D};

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
        assert!(settle_water(&model.waters[0], &system.cell, &old, &mut settled));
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
            settle_water(&model.waters[0], &system.cell, &old, &mut by_settle),
            "SETTLE did not recover the target distances"
        );
        let mut by_shake = perturbed.clone();
        let distances = water_distances(&model.waters[0]);
        shake_distances(&distances, &system.cell, &masses, &old, &mut by_shake);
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
        assert!(1.008 <= HYDROGEN_MASS_LIMIT);
        assert!(2.014 <= HYDROGEN_MASS_LIMIT);
        assert!(4.0026 > HYDROGEN_MASS_LIMIT);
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
    #[ignore]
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
}
