// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Explicit bounded, per-frame reconstruction of one bonded molecule.

use std::collections::VecDeque;

use gumol_core::{CellShape, System, Vector3D};

use super::AnalysisError;

/// A fixed-topology policy for making one molecule whole in an orthorhombic cell.
///
/// This reconstructs each frame independently and does not recover diffusion or
/// the relative images of disconnected molecules. The explicit maximum bond
/// length is an assumption supplied by the caller, not proof that the topology or
/// original physical bond images are correct. Triclinic cells are unsupported.
#[derive(Clone, Debug)]
pub struct WholeMolecule {
    molecule_id: usize,
    atoms: Vec<usize>,
    bonds: Vec<(usize, usize)>,
    adjacency: Vec<Vec<usize>>,
    cell_bits: [[u64; 3]; 3],
    lengths: [f64; 3],
    max_bond: f64,
    system_size: usize,
}

impl WholeMolecule {
    /// Validate a selected component and its explicit maximum bond length in Å.
    /// Every selected atom must belong to the same connected molecule.
    pub fn new(system: &System, selection: &[usize], max_bond: f64) -> Result<Self, AnalysisError> {
        if selection.is_empty() || selection.iter().any(|&index| index >= system.size()) {
            return Err(AnalysisError::new("reconstruction requires valid selected atoms"));
        }
        if system.cell.shape() != CellShape::Orthorhombic {
            return Err(AnalysisError::new(
                "whole-molecule reconstruction requires a fixed orthorhombic cell",
            ));
        }
        let matrix = system.cell.matrix();
        let mut lengths = [0.0; 3];
        let mut cell_bits = [[0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let value = matrix[i][j];
                if !value.is_finite() || (i != j && value != 0.0) {
                    return Err(AnalysisError::new(
                        "reconstruction requires a finite orthorhombic cell matrix",
                    ));
                }
                cell_bits[i][j] = value.to_bits();
            }
            lengths[i] = matrix[i][i];
            if lengths[i] <= 0.0 {
                return Err(AnalysisError::new("cell lengths must be positive"));
            }
        }
        let shortest = lengths.into_iter().fold(f64::INFINITY, f64::min);
        let margin = 128.0 * f64::EPSILON * shortest.max(1.0);
        if !max_bond.is_finite() || max_bond <= 0.0 || max_bond >= shortest / 2.0 - margin {
            return Err(AnalysisError::new("maximum bond length must be positive and strictly below half the shortest cell length"));
        }
        let molecule_id = system.molecule_id(selection[0]);
        if selection.iter().any(|&index| system.molecule_id(index) != molecule_id) {
            return Err(AnalysisError::new("reconstruction selections span multiple molecules"));
        }
        let molecule = system.molecule(molecule_id);
        let atoms: Vec<_> = molecule.indexes().collect();
        if atoms.len() < 2 || molecule.bonds().is_empty() {
            return Err(AnalysisError::new(
                "reconstruction requires a bonded molecule with at least two atoms",
            ));
        }
        let start = atoms[0];
        let mut bonds: Vec<_> = molecule.bonds().iter().map(|bond| (bond.i(), bond.j())).collect();
        bonds.sort_unstable();
        let mut adjacency = vec![Vec::new(); atoms.len()];
        for &(i, j) in &bonds {
            if i < start || j < start || i >= start + atoms.len() || j >= start + atoms.len() {
                return Err(AnalysisError::new("bond lies outside the selected molecule"));
            }
            adjacency[i - start].push(j - start);
            adjacency[j - start].push(i - start);
        }
        for neighbors in &mut adjacency {
            neighbors.sort_unstable();
        }
        let mut seen = vec![false; atoms.len()];
        let mut queue = VecDeque::from([0]);
        seen[0] = true;
        while let Some(i) = queue.pop_front() {
            for &j in &adjacency[i] {
                if !seen[j] {
                    seen[j] = true;
                    queue.push_back(j);
                }
            }
        }
        if seen.iter().any(|seen| !seen) {
            return Err(AnalysisError::new("molecule contains disconnected atoms"));
        }
        Ok(Self {
            molecule_id,
            atoms,
            bonds,
            adjacency,
            cell_bits,
            lengths,
            max_bond,
            system_size: system.size(),
        })
    }

    /// Index of the reconstructed molecule in the source topology.
    pub fn molecule_id(&self) -> usize {
        self.molecule_id
    }

    /// Ordered global atom indexes in the reconstructed molecule.
    pub fn atom_indices(&self) -> &[usize] {
        &self.atoms
    }

    /// Caller-supplied maximum bond length in Å.
    pub fn max_bond(&self) -> f64 {
        self.max_bond
    }

    /// Return a coordinate copy with only the chosen molecule reconstructed.
    /// The source system is not modified. Each frame is reconstructed anew.
    pub fn coordinates(&self, system: &System) -> Result<Vec<Vector3D>, AnalysisError> {
        if system.size() != self.system_size || system.cell.shape() != CellShape::Orthorhombic {
            return Err(AnalysisError::new(
                "reconstruction system or cell differs from the policy",
            ));
        }
        let matrix = system.cell.matrix();
        for i in 0..3 {
            for j in 0..3 {
                if matrix[i][j].to_bits() != self.cell_bits[i][j] {
                    return Err(AnalysisError::new("reconstruction cell changed"));
                }
            }
        }
        let start = self.atoms[0];
        if system.molecule_id(start) != self.molecule_id {
            return Err(AnalysisError::new("reconstruction molecule changed"));
        }
        let molecule = system.molecule(self.molecule_id);
        let mut bonds: Vec<_> = molecule.bonds().iter().map(|bond| (bond.i(), bond.j())).collect();
        bonds.sort_unstable();
        if molecule.indexes().ne(self.atoms.iter().copied()) || bonds != self.bonds {
            return Err(AnalysisError::new("reconstruction topology changed"));
        }
        let raw = system.particles().position;
        let mut scale = self.lengths.iter().copied().fold(1.0_f64, f64::max);
        for &i in &self.atoms {
            for axis in 0..3 {
                let value = raw[i][axis];
                if !value.is_finite() || (value / self.lengths[axis]).abs() > 1.0e6 {
                    return Err(AnalysisError::new(
                        "reconstruction coordinate is non-finite or too large",
                    ));
                }
                scale = scale.max(value.abs());
            }
        }
        let margin = 128.0 * f64::EPSILON * scale * (self.atoms.len() as f64 + 1.0);
        if !margin.is_finite() || margin >= self.max_bond * 1e-6 {
            return Err(AnalysisError::new(
                "reconstruction cannot resolve the bond bound at this coordinate scale",
            ));
        }
        let mut rebuilt = vec![Vector3D::zero(); self.atoms.len()];
        let mut seen = vec![false; self.atoms.len()];
        let mut queue = VecDeque::from([0]);
        rebuilt[0] = raw[start];
        seen[0] = true;
        while let Some(i) = queue.pop_front() {
            for &j in &self.adjacency[i] {
                let mut delta = raw[start + j] - raw[start + i];
                for axis in 0..3 {
                    delta[axis] -= (delta[axis] / self.lengths[axis]).round() * self.lengths[axis];
                    if delta[axis].abs() >= self.lengths[axis] / 2.0 - margin {
                        return Err(AnalysisError::new(
                            "bond image is ambiguous at a half-cell boundary",
                        ));
                    }
                }
                let length = delta.norm();
                if !length.is_finite() || length <= margin || length >= self.max_bond - margin {
                    return Err(AnalysisError::new(
                        "bond is degenerate or exceeds the declared maximum",
                    ));
                }
                let candidate = rebuilt[i] + delta;
                if seen[j] {
                    if (candidate - rebuilt[j]).norm() > margin {
                        return Err(AnalysisError::new(
                            "bond cycle has inconsistent periodic images",
                        ));
                    }
                } else {
                    rebuilt[j] = candidate;
                    seen[j] = true;
                    queue.push_back(j);
                }
            }
        }
        let mut coordinates = raw.to_vec();
        for (local, &global) in self.atoms.iter().enumerate() {
            coordinates[global] = rebuilt[local];
        }
        Ok(coordinates)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle, UnitCell};

    fn chain(positions: [[f64; 3]; 3], ring: bool) -> System {
        let mut molecule = Molecule::new(Particle::with_position("C", positions[0].into()));
        molecule.add_particle_bonded_to(0, Particle::with_position("C", positions[1].into()));
        molecule.add_particle_bonded_to(1, Particle::with_position("C", positions[2].into()));
        if ring {
            molecule.add_bond(0, 2);
        }
        let mut system = System::with_cell(UnitCell::cubic(10.0));
        system.add_molecule(molecule);
        system
    }

    #[test]
    fn reconstructs_a_complete_component_without_mutating_source() {
        let system = chain([[9.4, 1.0, 1.0], [0.2, 1.0, 1.0], [0.4, 1.6, 1.0]], true);
        let before = system.particles().position.to_vec();
        let policy = WholeMolecule::new(&system, &[1, 2], 2.0).unwrap();
        assert_eq!(policy.atom_indices(), &[0, 1, 2]);
        let output = policy.coordinates(&system).unwrap();
        for (actual, expected) in
            output.iter().zip([[9.4, 1.0, 1.0], [10.2, 1.0, 1.0], [10.4, 1.6, 1.0]])
        {
            for axis in 0..3 {
                assert!((actual[axis] - expected[axis]).abs() < 1e-9);
            }
        }
        assert_eq!(system.particles().position, before);
    }

    #[test]
    fn reconstructed_rmsd_rmsf_and_rg_ignore_boundary_crossing() {
        use super::super::{
            fluctuation_frame, reference_frame, rmsf, scalars, ResolvedAnalysis,
            ResolvedFluctuation, ResolvedScalar,
        };
        let mut first = chain([[9.4, 1.0, 1.0], [0.2, 1.0, 1.0], [0.4, 1.6, 1.0]], false);
        let second = chain([[0.4, 1.0, 1.0], [1.2, 1.0, 1.0], [1.4, 1.6, 1.0]], false);
        let policy = WholeMolecule::new(&first, &[0, 1, 2], 2.0).unwrap();
        let first_whole = policy.coordinates(&first).unwrap();
        for (index, position) in first_whole.iter().enumerate() {
            first.particles_mut().position[index] = *position;
        }
        let reference = reference_frame(&first);
        let mut next = second.clone();
        let next_whole = policy.coordinates(&next).unwrap();
        for (index, position) in next_whole.iter().enumerate() {
            next.particles_mut().position[index] = *position;
        }
        let indices = vec![0, 1, 2];
        let fluctuation = ResolvedFluctuation {
            name: "rmsf".into(),
            selection: "all".into(),
            indices: indices.clone(),
        };
        let resolved = ResolvedAnalysis {
            selections: std::collections::BTreeMap::default(),
            scalars: vec![
                ResolvedScalar::Rmsd {
                    name: "rmsd".into(),
                    indices: indices.clone(),
                },
                ResolvedScalar::Rg {
                    name: "rg".into(),
                    indices,
                },
            ],
            fluctuations: vec![fluctuation.clone()],
        };
        let baseline = scalars(&first, &resolved, &reference).unwrap();
        let crossing = scalars(&next, &resolved, &reference).unwrap();
        assert!(baseline[0].abs() < 1e-8);
        assert!(crossing[0].abs() < 1e-8);
        assert!((baseline[1] - crossing[1]).abs() < 1e-8);
        let samples = vec![
            fluctuation_frame(&first, &fluctuation, &reference).unwrap(),
            fluctuation_frame(&next, &fluctuation, &reference).unwrap(),
        ];
        for value in rmsf(&samples).unwrap() {
            assert!(value.abs() < 1e-8);
        }
    }

    #[test]
    fn rejects_ambiguous_disconnected_or_changed_inputs() {
        let mut system = chain([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]], false);
        assert!(WholeMolecule::new(&system, &[0], 5.0).is_err());
        assert!(WholeMolecule::new(&system, &[0], f64::NAN).is_err());
        assert!(WholeMolecule::new(&system, &[], 2.0).is_err());
        let policy = WholeMolecule::new(&system, &[0], 2.0).unwrap();
        system.particles_mut().position[1][0] = 5.0;
        assert!(policy.coordinates(&system).is_err());
        system.particles_mut().position[1][0] = f64::NAN;
        assert!(policy.coordinates(&system).is_err());
        system.particles_mut().position[1][0] = 1.0e9;
        assert!(policy.coordinates(&system).is_err());
        system.particles_mut().position[1][0] = 1.0;
        system.cell = UnitCell::triclinic(10.0, 10.0, 10.0, 80.0, 90.0, 90.0);
        assert!(policy.coordinates(&system).is_err());
        assert!(WholeMolecule::new(&system, &[0], 2.0).is_err());
        system.cell = UnitCell::cubic(11.0);
        assert!(policy.coordinates(&system).is_err());
        system.cell = UnitCell::cubic(10.0);
        let _ = system.add_bond(0, 2);
        assert!(policy.coordinates(&system).is_err());
        let mut separate = chain([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]], false);
        separate.add_molecule(Molecule::new(Particle::new("C")));
        assert!(WholeMolecule::new(&separate, &[0, 3], 2.0).is_err());
        let mut disconnected = Molecule::new(Particle::new("C"));
        disconnected.push_unbonded(Particle::new("C"));
        let mut broken = System::with_cell(UnitCell::cubic(10.0));
        broken.add_molecule(disconnected);
        assert!(WholeMolecule::new(&broken, &[0], 2.0).is_err());
    }

    #[test]
    fn rejects_winding_cycles_and_bonds_over_the_bound() {
        let system = chain([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [8.0, 0.0, 0.0]], true);
        assert!(WholeMolecule::new(&system, &[0], 4.9).unwrap().coordinates(&system).is_err());
        let system = chain([[0.0, 0.0, 0.0], [1.9, 0.0, 0.0], [3.8, 0.0, 0.0]], false);
        assert!(WholeMolecule::new(&system, &[0], 1.5).unwrap().coordinates(&system).is_err());
    }
}
