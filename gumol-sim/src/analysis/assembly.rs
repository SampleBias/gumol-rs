// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Explicit, bounded relative imaging for disconnected bonded components.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use gumol_core::{System, Vector3D};

use super::{AnalysisError, WholeMolecule};

/// A caller-selected geometric link between atoms in different molecules.
///
/// This is an imaging assumption, not a bond or evidence of an interaction.
#[derive(Clone, Debug)]
pub struct AssemblyLink {
    /// Zero-based atom index in the first molecule.
    pub first_atom: usize,
    /// Zero-based atom index in the second molecule.
    pub second_atom: usize,
    /// Exclusive maximum image separation in Å, below half the shortest cell length.
    pub max_distance: f64,
}

#[derive(Clone, Debug)]
struct Link {
    nodes: [usize; 2],
    atoms: [usize; 2],
    max_distance: f64,
}

/// Per-frame relative imaging based on an explicit connected graph of links.
///
/// The caller is responsible for reviewing the components, root, atom pairs,
/// bounds and topology. This policy does not establish a physical assembly,
/// infer contacts or provide continuous no-jump tracking. Triclinic cells are
/// unsupported. The CLI separately records and verifies an explicit policy.
#[derive(Clone, Debug)]
pub struct AnchoredAssembly {
    components: Vec<WholeMolecule>,
    links: Vec<Link>,
    adjacency: Vec<Vec<usize>>,
    root: usize,
    lengths: [f64; 3],
}

impl AnchoredAssembly {
    /// Create the policy from one representative atom per component, a root
    /// atom in one of those components, explicit intercomponent links, and an
    /// exclusive maximum bond length in Å for each component's reconstruction.
    pub fn new(
        system: &System,
        root_atom: usize,
        members: &[usize],
        links: &[AssemblyLink],
        max_bond: f64,
    ) -> Result<Self, AnalysisError> {
        if members.len() < 2
            || root_atom >= system.size()
            || members.iter().any(|&i| i >= system.size())
        {
            return Err(AnalysisError::new(
                "assembly requires valid root and at least two members",
            ));
        }
        let mut by_molecule = BTreeMap::new();
        for &atom in members {
            let policy = WholeMolecule::new(system, &[atom], max_bond)?;
            if by_molecule.insert(policy.molecule_id(), policy).is_some() {
                return Err(AnalysisError::new("assembly contains duplicate molecules"));
            }
        }
        let root_id = system.molecule_id(root_atom);
        let components: Vec<_> = by_molecule.into_values().collect();
        let by_id: BTreeMap<_, _> =
            components.iter().enumerate().map(|(i, m)| (m.molecule_id(), i)).collect();
        let root = *by_id
            .get(&root_id)
            .ok_or_else(|| AnalysisError::new("assembly root is not a member"))?;
        let matrix = system.cell.matrix();
        let lengths = [matrix[0][0], matrix[1][1], matrix[2][2]];
        let shortest = lengths.into_iter().fold(f64::INFINITY, f64::min);
        let cell_margin = 128.0 * f64::EPSILON * shortest.max(1.0);
        let mut graph = Vec::new();
        let mut unique = BTreeSet::new();
        for link in links {
            if link.first_atom >= system.size() || link.second_atom >= system.size() {
                return Err(AnalysisError::new("assembly link atom is out of range"));
            }
            let left = *by_id.get(&system.molecule_id(link.first_atom)).ok_or_else(|| {
                AnalysisError::new("assembly link refers to an unlisted molecule")
            })?;
            let right = *by_id.get(&system.molecule_id(link.second_atom)).ok_or_else(|| {
                AnalysisError::new("assembly link refers to an unlisted molecule")
            })?;
            if left == right {
                return Err(AnalysisError::new("assembly link must connect different molecules"));
            }
            if !link.max_distance.is_finite()
                || link.max_distance <= 0.0
                || link.max_distance >= shortest / 2.0 - cell_margin
            {
                return Err(AnalysisError::new(
                    "assembly link bound must be positive and below half the shortest cell",
                ));
            }
            let (nodes, atoms) = if left < right {
                ([left, right], [link.first_atom, link.second_atom])
            } else {
                ([right, left], [link.second_atom, link.first_atom])
            };
            if !unique.insert((atoms[0], atoms[1])) {
                return Err(AnalysisError::new("assembly contains duplicate links"));
            }
            graph.push(Link {
                nodes,
                atoms,
                max_distance: link.max_distance,
            });
        }
        graph.sort_by_key(|link| (link.nodes, link.atoms));
        let mut adjacency = vec![Vec::new(); components.len()];
        for (index, link) in graph.iter().enumerate() {
            adjacency[link.nodes[0]].push(index);
            adjacency[link.nodes[1]].push(index);
        }
        let mut seen = vec![false; components.len()];
        let mut queue = VecDeque::from([root]);
        seen[root] = true;
        while let Some(node) = queue.pop_front() {
            for &edge in &adjacency[node] {
                let endpoints = graph[edge].nodes;
                let other = if node == endpoints[0] {
                    endpoints[1]
                } else {
                    endpoints[0]
                };
                if !seen[other] {
                    seen[other] = true;
                    queue.push_back(other);
                }
            }
        }
        if seen.iter().any(|&visited| !visited) {
            return Err(AnalysisError::new("assembly link graph is disconnected"));
        }
        Ok(Self {
            components,
            links: graph,
            adjacency,
            root,
            lengths,
        })
    }

    /// Return reconstructed coordinates with the linked components imaged
    /// relative to the root; no coordinates in `system` are changed.
    pub fn coordinates(&self, system: &System) -> Result<Vec<Vector3D>, AnalysisError> {
        let mut result = system.particles().position.to_vec();
        let mut count = 0usize;
        let mut scale = self.lengths.iter().copied().fold(1.0_f64, f64::max);
        for component in &self.components {
            let whole = component.coordinates(system)?;
            for &atom in component.atom_indices() {
                result[atom] = whole[atom];
                for axis in 0..3 {
                    scale = scale.max(whole[atom][axis].abs());
                }
                count += 1;
            }
        }
        let margin = 128.0 * f64::EPSILON * scale * (count as f64 + self.links.len() as f64 + 1.0);
        if !margin.is_finite() || self.links.iter().any(|link| margin >= link.max_distance * 1e-6) {
            return Err(AnalysisError::new(
                "assembly cannot resolve the link bounds at this coordinate scale",
            ));
        }
        let mut shifts = vec![None; self.components.len()];
        shifts[self.root] = Some(Vector3D::zero());
        let mut queue = VecDeque::from([self.root]);
        while let Some(node) = queue.pop_front() {
            let shift = shifts[node].expect("queued assembly node has a shift");
            for &edge in &self.adjacency[node] {
                let link = &self.links[edge];
                let direction = usize::from(node != link.nodes[0]);
                let other = link.nodes[1 - direction];
                let mut delta = result[link.atoms[1 - direction]] - result[link.atoms[direction]];
                let mut candidate = shift;
                for axis in 0..3 {
                    let image = (delta[axis] / self.lengths[axis]).round() * self.lengths[axis];
                    delta[axis] -= image;
                    candidate[axis] -= image;
                    if delta[axis].abs() >= self.lengths[axis] / 2.0 - margin {
                        return Err(AnalysisError::new(
                            "assembly link has an ambiguous half-cell image",
                        ));
                    }
                }
                let distance = delta.norm();
                if !distance.is_finite()
                    || distance <= margin
                    || distance >= link.max_distance - margin
                {
                    return Err(AnalysisError::new(
                        "assembly link is degenerate or exceeds its declared maximum",
                    ));
                }
                if let Some(previous) = shifts[other] {
                    if (candidate - previous).norm() > margin {
                        return Err(AnalysisError::new(
                            "assembly link cycle has inconsistent periodic images",
                        ));
                    }
                } else {
                    shifts[other] = Some(candidate);
                    queue.push_back(other);
                }
            }
        }
        for (component, shift) in self.components.iter().zip(shifts) {
            let shift =
                shift.ok_or_else(|| AnalysisError::new("assembly link graph is disconnected"))?;
            for &atom in component.atom_indices() {
                result[atom] += shift;
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
#[path = "assembly_tests.rs"]
mod tests;
