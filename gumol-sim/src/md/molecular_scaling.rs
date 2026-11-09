// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Image-aware molecular geometry and pressure for an experimental barostat.

use std::collections::VecDeque;

use gumol_core::{CellShape, Matrix3, System, Vector3D};

struct Image {
    atoms: Vec<usize>,
    whole: Vec<Vector3D>,
    centroid: Vector3D,
}

fn images(system: &System) -> Result<Vec<Image>, String> {
    if system.cell.shape() != CellShape::Orthorhombic {
        return Err("molecular scaling requires an orthorhombic cell".into());
    }
    let lengths = system.cell.lengths();
    if (0..3).any(|i| !lengths[i].is_finite() || lengths[i] <= 0.0) {
        return Err("molecular scaling requires finite positive cell lengths".into());
    }
    let particles = system.particles();
    let mut result = Vec::new();
    for molecule in system.molecules() {
        let atoms: Vec<_> = molecule.indexes().collect();
        if atoms.is_empty() {
            return Err("molecular scaling encountered an empty molecule".into());
        }
        let start = atoms[0];
        let mut adjacency = vec![Vec::new(); atoms.len()];
        for bond in molecule.bonds() {
            let (i, j) = (bond.i(), bond.j());
            if i < start || j < start || i >= start + atoms.len() || j >= start + atoms.len() {
                return Err("molecular scaling encountered a bond outside its molecule".into());
            }
            adjacency[i - start].push(j - start);
            adjacency[j - start].push(i - start);
        }
        for neighbors in &mut adjacency {
            neighbors.sort_unstable();
        }
        let mut scale = lengths[0].max(lengths[1]).max(lengths[2]).max(1.0);
        for &i in &atoms {
            let mass = particles.mass[i];
            if !mass.is_finite() || mass <= 0.0 {
                return Err("molecular scaling requires positive finite masses".into());
            }
            for axis in 0..3 {
                let value = particles.position[i][axis];
                if !value.is_finite() || (value / lengths[axis]).abs() > 1.0e6 {
                    return Err("molecular scaling position is non-finite or too large".into());
                }
                scale = scale.max(value.abs());
            }
        }
        let margin = 128.0 * f64::EPSILON * scale * (atoms.len() as f64 + 1.0);
        if !margin.is_finite() || margin >= lengths[0].min(lengths[1]).min(lengths[2]) * 1e-6 {
            return Err("molecular scaling cannot resolve periodic images".into());
        }
        let mut whole = vec![Vector3D::zero(); atoms.len()];
        let mut seen = vec![false; atoms.len()];
        let mut queue = VecDeque::from([0]);
        whole[0] = particles.position[start];
        seen[0] = true;
        while let Some(i) = queue.pop_front() {
            for &j in &adjacency[i] {
                let mut delta = particles.position[atoms[j]] - particles.position[atoms[i]];
                for axis in 0..3 {
                    delta[axis] -= (delta[axis] / lengths[axis]).round() * lengths[axis];
                    if delta[axis].abs() >= lengths[axis] * 0.5 - margin {
                        return Err("molecular scaling encountered an ambiguous bond image".into());
                    }
                }
                if !delta.norm().is_finite() || delta.norm() <= margin {
                    return Err("molecular scaling encountered a degenerate bond".into());
                }
                let candidate = whole[i] + delta;
                if seen[j] {
                    if (candidate - whole[j]).norm() > margin {
                        return Err(
                            "molecular scaling encountered an inconsistent image cycle".into()
                        );
                    }
                } else {
                    whole[j] = candidate;
                    seen[j] = true;
                    queue.push_back(j);
                }
            }
        }
        if seen.iter().any(|value| !value) {
            return Err("molecular scaling encountered a disconnected molecule".into());
        }
        let centroid = whole.iter().copied().fold(Vector3D::zero(), |sum, value| sum + value)
            / atoms.len() as f64;
        result.push(Image {
            atoms,
            whole,
            centroid,
        });
    }
    Ok(result)
}

/// Return molecular kinetic plus molecular virial, in internal energy units.
pub(super) fn molecular_stress(system: &System, forces: &[Vector3D]) -> Result<Matrix3, String> {
    if forces.len() != system.size() {
        return Err("molecular pressure force count differs from system".into());
    }
    let groups = images(system)?;
    let particles = system.particles();
    let mut stress = system.virial();
    for group in &groups {
        let mut mass = 0.0;
        let mut momentum = Vector3D::zero();
        for (&i, &position) in group.atoms.iter().zip(&group.whole) {
            let force = forces[i];
            let velocity = particles.velocity[i];
            if (0..3).any(|axis| !force[axis].is_finite() || !velocity[axis].is_finite()) {
                return Err("molecular pressure has non-finite force or velocity".into());
            }
            mass += particles.mass[i];
            momentum += velocity * particles.mass[i];
            stress -= force.tensorial(&(position - group.centroid));
        }
        if !mass.is_finite() || mass <= 0.0 {
            return Err("molecular pressure has invalid group mass".into());
        }
        stress += momentum.tensorial(&momentum) / mass;
    }
    if (0..3).any(|i| (0..3).any(|j| !stress[i][j].is_finite())) {
        return Err("molecular pressure is non-finite".into());
    }
    Ok(stress)
}

/// Construct all new coordinates before mutating either system or cell.
pub(super) fn scaled_positions(system: &System, scale: Matrix3) -> Result<Vec<Vector3D>, String> {
    for i in 0..3 {
        for j in 0..3 {
            if !scale[i][j].is_finite()
                || (i == j && scale[i][j] <= 0.0)
                || (i != j && scale[i][j] != 0.0)
            {
                return Err("molecular scaling requires a positive diagonal scale".into());
            }
        }
    }
    let groups = images(system)?;
    let mut result = vec![Vector3D::zero(); system.size()];
    for group in &groups {
        let shift = scale * group.centroid - group.centroid;
        for (&i, &position) in group.atoms.iter().zip(&group.whole) {
            let value = position + shift;
            if (0..3).any(|axis| !value[axis].is_finite()) {
                return Err("molecular scaling produced a non-finite position".into());
            }
            result[i] = value;
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::{images, molecular_stress, scaled_positions};
    use gumol_core::{Matrix3, Molecule, Particle, System, UnitCell, Vector3D};

    fn atom(name: &str, mass: f64, x: f64) -> Particle {
        let mut particle = Particle::new(name);
        particle.mass = mass;
        particle.position = Vector3D::new(x, 1.0, 1.0);
        particle
    }

    #[test]
    fn scaling_keeps_periodic_dimer_whole_and_scales_monatomic_group() {
        let mut molecule = Molecule::new(atom("C", 12.0, 9.6));
        molecule.add_particle_bonded_to(0, atom("H", 1.0, 0.6));
        let mut system = System::with_cell(UnitCell::cubic(10.0));
        system.add_molecule(molecule);
        system.add_molecule(Molecule::new(atom("X", 12.0, 3.0)));
        let scale = Matrix3::new([[1.01, 0.0, 0.0], [0.0, 0.99, 0.0], [0.0, 0.0, 1.02]]);
        let result = scaled_positions(&system, scale).unwrap();
        assert!((result[1][0] - result[0][0] - 1.0).abs() < 1e-12);
        assert!((0.5 * (result[0][0] + result[1][0]) - 10.1 * 1.01).abs() < 1e-12);
        assert!((result[2][0] - 3.03).abs() < 1e-12);
        assert!((result[0][1] - 0.99).abs() < 1e-12);
    }

    #[test]
    fn rejects_ambiguous_inconsistent_and_disconnected_molecules() {
        let mut system = System::with_cell(UnitCell::cubic(10.0));
        let mut ambiguous = Molecule::new(atom("C", 12.0, 0.0));
        ambiguous.add_particle_bonded_to(0, atom("H", 1.0, 5.0));
        system.add_molecule(ambiguous);
        assert!(images(&system).err().unwrap().contains("ambiguous"));

        let mut system = System::with_cell(UnitCell::cubic(10.0));
        let mut ring = Molecule::new(atom("C", 12.0, 0.0));
        ring.add_particle_bonded_to(0, atom("C", 12.0, 4.0));
        ring.add_particle_bonded_to(1, atom("C", 12.0, 8.0));
        ring.add_bond(0, 2);
        system.add_molecule(ring);
        assert!(images(&system).err().unwrap().contains("cycle"));

        let mut system = System::with_cell(UnitCell::cubic(10.0));
        let mut disconnected = Molecule::new(atom("C", 12.0, 0.0));
        disconnected.push_unbonded(atom("H", 1.0, 1.0));
        system.add_molecule(disconnected);
        assert!(images(&system).err().unwrap().contains("disconnected"));
    }

    #[test]
    fn molecular_kinetic_uses_total_momentum_per_group() {
        let mut first = atom("C", 12.0, 1.0);
        first.velocity = Vector3D::new(0.1, 0.0, 0.0);
        let mut second = atom("H", 1.0, 2.0);
        second.velocity = Vector3D::new(-0.2, 0.0, 0.0);
        let mut molecule = Molecule::new(first);
        molecule.add_particle_bonded_to(0, second);
        let mut system = System::with_cell(UnitCell::cubic(10.0));
        system.add_molecule(molecule);
        let stress = molecular_stress(&system, &[Vector3D::zero(); 2]).unwrap();
        assert!((stress[0][0] - 1.0 / 13.0).abs() < 1e-12);
        assert!(stress[1][1].abs() < 1e-12);
    }
}
