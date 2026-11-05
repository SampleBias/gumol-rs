// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Geometric hydrogen bonds.
//!
//! A hydrogen bond is counted when the donor and the acceptor are both in the
//! selection, the donor–acceptor distance is at most 3.5 Å, and the
//! donor–hydrogen–acceptor angle is at least 120°. The donor is N, O, or S
//! bonded to a hydrogen. Pairs separated by one or two bonds are covalent and
//! are not counted. Distances and angles use the minimum image.

use gumol_core::{BondDistances, System};

use super::element::atomic_number;
use super::AnalysisError;

/// Donor–acceptor cutoff, in Å.
pub const MAX_DISTANCE: f64 = 3.5;
/// Minimum donor–hydrogen–acceptor angle, in degrees.
pub const MIN_ANGLE_DEGREES: f64 = 120.0;

/// Number of hydrogen bonds inside `indices`.
pub fn count(system: &System, indices: &[usize]) -> Result<usize, AnalysisError> {
    if indices.is_empty() {
        return Err(AnalysisError::new("hydrogen-bond selection is empty"));
    }
    let selected = membership(system.size(), indices)?;
    let molecule_of = molecule_index(system);
    let minimum_cos = MIN_ANGLE_DEGREES.to_radians().cos();
    let mut found = 0;
    for molecule in system.molecules() {
        for bond in molecule.bonds() {
            let Some((donor, hydrogen)) = donor_pair(system, bond.i(), bond.j()) else {
                continue;
            };
            if !selected[donor] {
                continue;
            }
            let donor_position = system.particles().position[donor];
            let hydrogen_position = system.particles().position[hydrogen];
            for &acceptor in indices {
                if acceptor == donor || acceptor == hydrogen || !is_acceptor(system, acceptor) {
                    continue;
                }
                if covalently_close(system, &molecule_of, donor, acceptor) {
                    continue;
                }
                let separation = system.distance(donor, acceptor);
                if separation > MAX_DISTANCE {
                    continue;
                }
                let mut to_donor = donor_position - hydrogen_position;
                let mut to_acceptor = system.particles().position[acceptor] - hydrogen_position;
                system.cell.vector_image(&mut to_donor);
                system.cell.vector_image(&mut to_acceptor);
                let denom = to_donor.norm() * to_acceptor.norm();
                if denom < 1.0e-12 {
                    continue;
                }
                let cosine = (to_donor * to_acceptor) / denom;
                if cosine <= minimum_cos {
                    found += 1;
                }
            }
        }
    }
    Ok(found)
}

fn donor_pair(system: &System, i: usize, j: usize) -> Option<(usize, usize)> {
    if is_hydrogen(system, i) && is_acceptor(system, j) {
        Some((j, i))
    } else if is_hydrogen(system, j) && is_acceptor(system, i) {
        Some((i, j))
    } else {
        None
    }
}

/// Validate an explicitly named donor–hydrogen–acceptor triplet.
/// Chemical donor and acceptor suitability still requires model-specific review.
pub(super) fn validate_triplet(
    system: &System,
    donor: usize,
    hydrogen: usize,
    acceptor: usize,
) -> Result<(), AnalysisError> {
    if [donor, hydrogen, acceptor].iter().any(|&i| i >= system.size()) {
        return Err(AnalysisError::new("hydrogen-bond atom index is outside the system"));
    }
    if donor == hydrogen || donor == acceptor || hydrogen == acceptor {
        return Err(AnalysisError::new("hydrogen-bond triplet requires three distinct atoms"));
    }
    if !is_acceptor(system, donor)
        || !is_hydrogen(system, hydrogen)
        || !is_acceptor(system, acceptor)
    {
        return Err(AnalysisError::new(
            "hydrogen-bond triplet requires an N/O/S donor, H, and N/O/S acceptor",
        ));
    }
    let owner = molecule_index(system);
    if owner[donor] != owner[hydrogen]
        || !owner[donor].is_some_and(|molecule| {
            system
                .molecule(molecule)
                .bond_distances(donor, hydrogen)
                .contains(BondDistances::ONE)
        })
    {
        return Err(AnalysisError::new("hydrogen-bond donor and hydrogen must be bonded"));
    }
    if covalently_close(system, &owner, donor, acceptor) {
        return Err(AnalysisError::new("hydrogen-bond donor and acceptor are covalently close"));
    }
    Ok(())
}

/// Evaluate the geometric criterion for a validated triplet in one frame.
pub(super) fn triplet_present(
    system: &System,
    donor: usize,
    hydrogen: usize,
    acceptor: usize,
) -> Result<bool, AnalysisError> {
    if [donor, hydrogen, acceptor].iter().any(|&i| i >= system.size()) {
        return Err(AnalysisError::new("hydrogen-bond atom index is outside the system"));
    }
    let positions = system.particles().position;
    if [donor, hydrogen, acceptor]
        .iter()
        .any(|&i| !positions[i].iter().all(|value| value.is_finite()))
    {
        return Err(AnalysisError::new("hydrogen-bond positions must be finite"));
    }
    let separation = system.distance(donor, acceptor);
    let mut to_donor = positions[donor] - positions[hydrogen];
    let mut to_acceptor = positions[acceptor] - positions[hydrogen];
    system.cell.vector_image(&mut to_donor);
    system.cell.vector_image(&mut to_acceptor);
    let denom = to_donor.norm() * to_acceptor.norm();
    if denom < 1.0e-12 || !denom.is_finite() || !separation.is_finite() {
        return Err(AnalysisError::new("hydrogen-bond geometry is degenerate"));
    }
    let cosine = (to_donor * to_acceptor) / denom;
    if !cosine.is_finite() {
        return Err(AnalysisError::new("hydrogen-bond angle is not finite"));
    }
    Ok(separation <= MAX_DISTANCE && cosine <= MIN_ANGLE_DEGREES.to_radians().cos())
}

fn is_hydrogen(system: &System, index: usize) -> bool {
    atomic_number(system, index) == 1
}

fn is_acceptor(system: &System, index: usize) -> bool {
    matches!(atomic_number(system, index), 7 | 8 | 16)
}

fn covalently_close(
    system: &System,
    molecule_of: &[Option<usize>],
    donor: usize,
    acceptor: usize,
) -> bool {
    let (Some(left), Some(right)) = (molecule_of[donor], molecule_of[acceptor]) else {
        return false;
    };
    if left != right {
        return false;
    }
    let distance = system.molecule(left).bond_distances(donor, acceptor);
    distance.contains(BondDistances::ONE) || distance.contains(BondDistances::TWO)
}

fn membership(size: usize, indices: &[usize]) -> Result<Vec<bool>, AnalysisError> {
    let mut selected = vec![false; size];
    for &index in indices {
        if index >= size {
            return Err(AnalysisError::new(format!("atom index {index} is outside the system")));
        }
        selected[index] = true;
    }
    Ok(selected)
}

fn molecule_index(system: &System) -> Vec<Option<usize>> {
    let mut owner = vec![None; system.size()];
    for (index, molecule) in system.molecules().enumerate() {
        for atom in molecule.start()..molecule.end() {
            owner[atom] = Some(index);
        }
    }
    owner
}
