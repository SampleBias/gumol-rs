// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! An oriented lipid bilayer built from one lipid template.
//!
//! The template is replicated on a rectangular lattice. The upper leaflet
//! points its head group toward +z. The lower leaflet is the same lipid
//! rotated by 180° about x, which keeps the stereochemistry and points that
//! head group toward −z. The cell is orthorhombic. Water molecules are not
//! placed; `water_thickness` only reserves space outside each head plane.
//!
//! Lipid21 parameters are not included. A topology built elsewhere, including
//! an Amber prmtop, supplies the interactions. The POPC numbers below are the
//! Berendsen semi-isotropic validation in Dickson, Walker, and Gould,
//! *J. Chem. Theory Comput.* **2022**, *18*, 1726,
//! DOI 10.1021/acs.jctc.1c01217. They are the reference for that bilayer,
//! not a change to any engine default.

use std::error::Error;
use std::fmt;

use crate::{Molecule, System, UnitCell, Vector3D};

/// Lipid21 POPC validation temperature, K.
pub const LIPID21_POPC_TEMPERATURE_K: f64 = 303.0;
/// Lipids in the Lipid21 homogeneous POPC bilayer, both leaflets.
pub const LIPID21_POPC_LIPIDS: usize = 128;
/// TIP3P waters in that bilayer.
pub const LIPID21_POPC_WATERS: usize = 5120;
/// Area per lipid, Å², with the Berendsen barostat. The reported uncertainty is 0.09 Å².
pub const LIPID21_POPC_AREA_PER_LIPID: f64 = 63.92;
/// Head-to-head thickness DHH, Å. The reported uncertainty is 0.20 Å.
pub const LIPID21_POPC_THICKNESS_DHH: f64 = 38.50;
/// Pressure of that validation, atm.
pub const LIPID21_POPC_PRESSURE_ATM: f64 = 1.0;
/// Berendsen pressure-relaxation time of that validation, ps.
pub const LIPID21_BERENDSEN_TAU_PS: f64 = 1.0;

/// Lattice and thickness of one oriented bilayer.
#[derive(Clone, Copy, Debug)]
pub struct BilayerGrid {
    /// Lipids along x in one leaflet.
    pub nx: usize,
    /// Lipids along y in one leaflet.
    pub ny: usize,
    /// Area of one lipid, Å².
    pub area_per_lipid: f64,
    /// Distance between the two head-group planes, Å.
    pub head_separation: f64,
    /// Empty thickness reserved outside each head plane, Å.
    pub water_thickness: f64,
}

/// The bilayer could not be built.
#[derive(Debug)]
pub struct BilayerError {
    message: String,
}

impl BilayerError {
    fn new(message: impl Into<String>) -> BilayerError {
        BilayerError {
            message: message.into(),
        }
    }
}

impl fmt::Display for BilayerError {
    fn fmt(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(fmt, "{}", self.message)
    }
}

impl Error for BilayerError {}

/// Build two leaflets from `lipid`.
///
/// `head` and `tail` are atom indexes in `lipid`. The head–tail vector defines
/// the bilayer normal.
pub fn oriented_bilayer(
    lipid: &Molecule,
    head: usize,
    tail: usize,
    grid: BilayerGrid,
) -> Result<System, BilayerError> {
    check_grid(&grid)?;
    let oriented = orient_upper(lipid, head, tail, grid.head_separation)?;
    let spacing = grid.area_per_lipid.sqrt();
    let lx = grid.nx as f64 * spacing;
    let ly = grid.ny as f64 * spacing;
    let lz = grid.head_separation + 2.0 * grid.water_thickness;
    let mut system = System::with_cell(UnitCell::ortho(lx, ly, lz));
    for ix in 0..grid.nx {
        for iy in 0..grid.ny {
            let origin =
                Vector3D::new((ix as f64 + 0.5) * spacing, (iy as f64 + 0.5) * spacing, 0.0);
            system.add_molecule(place(lipid, &shift_into_cell(&oriented, origin, lz)));
            system.add_molecule(place(lipid, &shift_into_cell(&rotate_x(&oriented), origin, lz)));
        }
    }
    Ok(system)
}

/// Place `peptide` through the membrane center, with `top` toward +z.
pub fn place_transmembrane(
    system: &mut System,
    peptide: &Molecule,
    top: usize,
    bottom: usize,
) -> Result<(), BilayerError> {
    if system.cell.shape() != crate::CellShape::Orthorhombic {
        return Err(BilayerError::new(
            "a transmembrane peptide requires the orthorhombic bilayer cell",
        ));
    }
    let lengths = system.cell.lengths();
    let center = Vector3D::new(0.5 * lengths[0], 0.5 * lengths[1], 0.5 * lengths[2]);
    let oriented = orient_span(peptide, top, bottom)?;
    let midpoint = 0.5 * (oriented[top] + oriented[bottom]);
    let shift = center - midpoint;
    let mut positions = oriented;
    for position in &mut positions {
        *position += shift;
    }
    system.add_molecule(place(peptide, &positions));
    Ok(())
}

fn check_grid(grid: &BilayerGrid) -> Result<(), BilayerError> {
    if grid.nx == 0 || grid.ny == 0 {
        return Err(BilayerError::new("the bilayer grid needs lipids along x and y"));
    }
    if !grid.area_per_lipid.is_finite() || grid.area_per_lipid <= 0.0 {
        return Err(BilayerError::new("the area per lipid must be positive"));
    }
    if !grid.head_separation.is_finite() || grid.head_separation <= 0.0 {
        return Err(BilayerError::new("the head-group separation must be positive"));
    }
    if !grid.water_thickness.is_finite() || grid.water_thickness < 0.0 {
        return Err(BilayerError::new("the water thickness must be zero or positive"));
    }
    Ok(())
}

fn orient_upper(
    molecule: &Molecule,
    head: usize,
    tail: usize,
    head_separation: f64,
) -> Result<Vec<Vector3D>, BilayerError> {
    let mut positions = orient_span(molecule, head, tail)?;
    let head_position = positions[head];
    for position in &mut positions {
        *position += Vector3D::new(-head_position[0], -head_position[1], 0.0);
        position[2] += 0.5 * head_separation - head_position[2];
    }
    Ok(positions)
}

fn orient_span(
    molecule: &Molecule,
    top: usize,
    bottom: usize,
) -> Result<Vec<Vector3D>, BilayerError> {
    let count = molecule.particles().position.len();
    if top >= count || bottom >= count {
        return Err(BilayerError::new("an atom index is outside the molecule"));
    }
    if top == bottom {
        return Err(BilayerError::new("the two reference atoms must be different"));
    }
    let mut positions: Vec<Vector3D> = molecule.particles().position.to_vec();
    if positions[top][2] < positions[bottom][2] {
        let pivot_y = 0.5 * (positions[top][1] + positions[bottom][1]);
        let pivot_z = 0.5 * (positions[top][2] + positions[bottom][2]);
        for position in &mut positions {
            position[1] = 2.0 * pivot_y - position[1];
            position[2] = 2.0 * pivot_z - position[2];
        }
    }
    if positions[top][2] <= positions[bottom][2] {
        return Err(BilayerError::new("the reference atoms do not define a normal"));
    }
    Ok(positions)
}

fn rotate_x(positions: &[Vector3D]) -> Vec<Vector3D> {
    positions
        .iter()
        .map(|position| Vector3D::new(position[0], -position[1], -position[2]))
        .collect()
}

fn shift_into_cell(positions: &[Vector3D], origin: Vector3D, length_z: f64) -> Vec<Vector3D> {
    let vertical = Vector3D::new(0.0, 0.0, 0.5 * length_z);
    positions.iter().map(|position| *position + origin + vertical).collect()
}

fn place(template: &Molecule, positions: &[Vector3D]) -> Molecule {
    let mut molecule = template.clone();
    for (position, updated) in molecule.particles_mut().position.iter_mut().zip(positions) {
        *position = *updated;
    }
    molecule
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Particle;

    fn lipid() -> Molecule {
        let mut molecule =
            Molecule::new(Particle::with_position("N", Vector3D::new(1.0, 2.0, 0.0)));
        molecule
            .add_particle_bonded_to(0, Particle::with_position("C", Vector3D::new(1.0, 2.0, -1.0)));
        molecule
            .add_particle_bonded_to(0, Particle::with_position("C", Vector3D::new(1.4, 2.5, -0.2)));
        molecule
    }

    fn grid() -> BilayerGrid {
        BilayerGrid {
            nx: 2,
            ny: 2,
            area_per_lipid: LIPID21_POPC_AREA_PER_LIPID,
            head_separation: LIPID21_POPC_THICKNESS_DHH,
            water_thickness: 10.0,
        }
    }

    #[test]
    fn the_lipid21_popc_reference_is_the_published_berendsen_result() {
        assert_eq!(LIPID21_POPC_TEMPERATURE_K, 303.0);
        assert_eq!(LIPID21_POPC_LIPIDS, 128);
        assert_eq!(LIPID21_POPC_WATERS, 5120);
        assert_eq!(LIPID21_POPC_AREA_PER_LIPID, 63.92);
        assert_eq!(LIPID21_POPC_THICKNESS_DHH, 38.50);
        assert_eq!(LIPID21_POPC_PRESSURE_ATM, 1.0);
        assert_eq!(LIPID21_BERENDSEN_TAU_PS, 1.0);
    }

    #[test]
    fn both_leaflets_keep_the_requested_area_and_the_head_direction() {
        let system = oriented_bilayer(&lipid(), 0, 1, grid()).expect("bilayer");
        assert_eq!(system.molecules().count(), 8);
        let lengths = system.cell.lengths();
        let area = lengths[0] * lengths[1] / 4.0;
        assert!((area - LIPID21_POPC_AREA_PER_LIPID).abs() < 1e-10);

        let upper = system.molecule(0);
        let upper_head = upper.particles().position[0];
        let upper_tail = upper.particles().position[1];
        let upper_side = upper.particles().position[2];
        let lower = system.molecule(1);
        let lower_head = lower.particles().position[0];
        let lower_tail = lower.particles().position[1];
        let lower_side = lower.particles().position[2];
        assert!(upper_head[2] > upper_tail[2]);
        assert!(lower_head[2] < lower_tail[2]);
        assert!((upper_head[2] - lower_head[2] - LIPID21_POPC_THICKNESS_DHH).abs() < 1e-10);

        let upper_normal = (upper_tail - upper_head) ^ (upper_side - upper_head);
        let lower_normal = (lower_tail - lower_head) ^ (lower_side - lower_head);
        assert!((lower_normal[0] - upper_normal[0]).abs() < 1e-10);
        assert!((lower_normal[1] + upper_normal[1]).abs() < 1e-10);
        assert!((lower_normal[2] + upper_normal[2]).abs() < 1e-10);
    }

    #[test]
    fn a_transmembrane_peptide_points_along_the_bilayer_normal() {
        let mut system = oriented_bilayer(&lipid(), 0, 1, grid()).expect("bilayer");
        let mut peptide =
            Molecule::new(Particle::with_position("N", Vector3D::new(0.0, 0.0, -4.0)));
        peptide
            .add_particle_bonded_to(0, Particle::with_position("C", Vector3D::new(0.0, 0.0, 4.0)));
        place_transmembrane(&mut system, &peptide, 1, 0).expect("peptide");
        let last = system.molecules().count() - 1;
        let (bottom, top) = {
            let placed = system.molecule(last);
            (placed.particles().position[0][2], placed.particles().position[1][2])
        };
        let midplane = 0.5 * system.cell.lengths()[2];
        assert!(top > bottom);
        assert!((0.5 * (top + bottom) - midplane).abs() < 1e-10);
    }

    #[test]
    fn the_gate_record_names_walp23_before_cxcr4() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../examples/walp_popc_cxcr4.toml");
        let text = std::fs::read_to_string(path).expect("Gate F record");
        let sequence = "GWWLALALALALALALALALWWA";
        assert_eq!(sequence.len(), 23);
        assert!(text.contains(sequence));
        assert!(text.contains("63.92"));
        assert!(text.contains("38.50"));
        assert!(text.contains("semi-isotropic"));
        assert!(text.contains("303"));
        assert!(text.contains("1002-1161"));
        assert!(text.contains("IT1t"));
        assert!(text.contains("water-only"));
        assert!(text.contains("10.1021/acs.jctc.1c01217"));
        assert!(text.contains("10.1529/biophysj.103.035402"));
    }
}
