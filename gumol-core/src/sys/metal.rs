// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Bonded metal sites.
//!
//! Copper and zinc are not given a generic +2 nonbonded ion. A site is a set
//! of harmonic bonds and ligand–metal–ligand angles. One published set is
//! included: the reduced Cu(I)/Zn(II) superoxide-dismutase site of
//! Mera-Adasme, Sadeghian, Sundholm, and Ochsenfeld, *J. Phys. Chem. B*
//! **2014**, *118*, 13106, DOI 10.1021/jp5078906. Those constants are
//! AMBER-compatible, so the energy is `k (x - x0)^2` with no factor of one
//! half. Gumol's harmonic includes that factor, and installation stores
//! `2k`, the same conversion as the Amber reader.
//!
//! The published fit is one Cu–ND1 bond, two Cu–NE2 bonds, three Zn–ND1
//! bonds, and one Zn–OD1 bond. There is no Cu–Zn bond. Metal–histidine
//! improper torsions from that paper are not installed: its Table 5 shows
//! the metal–ligand distances unchanged when those torsions are omitted.
//! RESP charges from its supporting information are not assigned here.
//! Installation does not change charge or Lennard-Jones parameters.
//!
//! The three ND1–Zn–ND1 angles of 104.99° and the three ND1–Zn–OD1 angles of
//! 100.00° cannot be satisfied by one geometry at the same time. The bond
//! terms are what hold the metal–ligand distances.

use std::error::Error;
use std::f64::consts::PI;
use std::fmt;

use crate::energy::{AnglePotential, BondPotential, Harmonic};
use crate::units;
use crate::{Angle, System};

/// Name of the reduced Cu/Zn superoxide-dismutase parameter set.
pub const REDUCED_CU_ZN_SOD_MODEL: &str = "mera-adasme-2014-reduced";

/// AMBER force constant for Cu(I)–ND1, kcal mol⁻¹ Å⁻². Table 2 of the paper above.
pub const CU_ND1_AMBER_K: f64 = 104.7;
/// Equilibrium Cu(I)–ND1 distance, Å.
pub const CU_ND1_R0: f64 = 1.98;
/// AMBER force constant for Cu(I)–NE2, kcal mol⁻¹ Å⁻².
pub const CU_NE2_AMBER_K: f64 = 78.7;
/// Equilibrium Cu(I)–NE2 distance, Å.
pub const CU_NE2_R0: f64 = 2.06;
/// AMBER force constant for Zn(II)–ND1, kcal mol⁻¹ Å⁻².
pub const ZN_ND1_AMBER_K: f64 = 75.1;
/// Equilibrium Zn(II)–ND1 distance, Å.
pub const ZN_ND1_R0: f64 = 2.10;
/// AMBER force constant for Zn(II)–OD1, kcal mol⁻¹ Å⁻².
pub const ZN_OD1_AMBER_K: f64 = 109.7;
/// Equilibrium Zn(II)–OD1 distance, Å.
pub const ZN_OD1_R0: f64 = 2.04;

/// AMBER force constant for ND1–Zn–ND1, kcal mol⁻¹ rad⁻².
pub const ZN_ND1_ND1_AMBER_K: f64 = 50.6;
/// Equilibrium ND1–Zn–ND1 angle, degrees.
pub const ZN_ND1_ND1_DEGREES: f64 = 104.99;
/// AMBER force constant for ND1–Zn–OD1, kcal mol⁻¹ rad⁻².
pub const ZN_ND1_OD1_AMBER_K: f64 = 31.8;
/// Equilibrium ND1–Zn–OD1 angle, degrees.
pub const ZN_ND1_OD1_DEGREES: f64 = 100.00;
/// AMBER force constant for NE2–Cu–ND1, kcal mol⁻¹ rad⁻².
pub const CU_NE2_ND1_AMBER_K: f64 = 29.4;
/// Equilibrium NE2–Cu–ND1 angle, degrees.
pub const CU_NE2_ND1_DEGREES: f64 = 107.07;
/// AMBER force constant for NE2–Cu–NE2, kcal mol⁻¹ rad⁻².
pub const CU_NE2_NE2_AMBER_K: f64 = 36.0;
/// Equilibrium NE2–Cu–NE2 angle, degrees.
pub const CU_NE2_NE2_DEGREES: f64 = 122.27;

/// Atom indexes for the coordination counted in the reduced-site fit.
#[derive(Clone, Copy, Debug)]
pub struct ReducedCuZnLigands {
    /// Copper index.
    pub copper: usize,
    /// Zinc index.
    pub zinc: usize,
    /// The one Cu–ND1 ligand.
    pub copper_nd1: usize,
    /// The two Cu–NE2 ligands.
    pub copper_ne2: [usize; 2],
    /// The three Zn–ND1 ligands.
    pub zinc_nd1: [usize; 3],
    /// The one Zn–OD1 ligand.
    pub zinc_od1: usize,
}

/// A metal–ligand bond in the AMBER convention.
#[derive(Clone, Copy, Debug)]
pub struct MetalBond {
    /// Metal atom.
    pub metal: usize,
    /// Ligand atom.
    pub ligand: usize,
    /// Force constant of `k (r - r0)^2`, in kcal mol⁻¹ Å⁻².
    pub amber_k: f64,
    /// Equilibrium distance, Å.
    pub equilibrium: f64,
}

/// A ligand–metal–ligand angle in the AMBER convention.
#[derive(Clone, Copy, Debug)]
pub struct MetalAngle {
    /// One ligand.
    pub left: usize,
    /// Metal atom. This atom stays the central atom.
    pub metal: usize,
    /// The other ligand.
    pub right: usize,
    /// Force constant of `k (θ - θ0)^2`, in kcal mol⁻¹ rad⁻².
    pub amber_k: f64,
    /// Equilibrium angle, radians.
    pub equilibrium: f64,
}

/// Bonds and angles that define one metal site.
#[derive(Clone, Debug)]
pub struct BondedMetalSite {
    bonds: Vec<MetalBond>,
    angles: Vec<MetalAngle>,
}

/// The site could not be built or installed.
#[derive(Debug)]
pub struct MetalSiteError {
    message: String,
}

impl MetalSiteError {
    fn new(message: impl Into<String>) -> MetalSiteError {
        MetalSiteError {
            message: message.into(),
        }
    }
}

impl fmt::Display for MetalSiteError {
    fn fmt(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(fmt, "{}", self.message)
    }
}

impl Error for MetalSiteError {}

impl BondedMetalSite {
    /// Build a site from explicit terms. Every atom index in the site must be unique.
    pub fn new(
        bonds: Vec<MetalBond>,
        angles: Vec<MetalAngle>,
    ) -> Result<BondedMetalSite, MetalSiteError> {
        if bonds.is_empty() {
            return Err(MetalSiteError::new("a metal site needs at least one bond"));
        }
        let mut pairs = Vec::with_capacity(bonds.len());
        for bond in &bonds {
            check_bond(bond)?;
            let pair = if bond.metal < bond.ligand {
                (bond.metal, bond.ligand)
            } else {
                (bond.ligand, bond.metal)
            };
            if pairs.contains(&pair) {
                return Err(MetalSiteError::new(format!(
                    "the bond between atoms {} and {} is listed twice",
                    pair.0, pair.1
                )));
            }
            pairs.push(pair);
        }
        for angle in &angles {
            check_angle(angle)?;
            if !has_bond(&bonds, angle.metal, angle.left)
                || !has_bond(&bonds, angle.metal, angle.right)
            {
                return Err(MetalSiteError::new(format!(
                    "the angle {}, {}, {} is not between two ligands of the same metal",
                    angle.left, angle.metal, angle.right
                )));
            }
        }
        Ok(BondedMetalSite { bonds, angles })
    }

    /// The reduced Cu/Zn superoxide-dismutase site, at the published equilibria.
    pub fn reduced_cu_zn_sod(
        ligands: ReducedCuZnLigands,
    ) -> Result<BondedMetalSite, MetalSiteError> {
        let mut indexes = vec![
            ligands.copper,
            ligands.zinc,
            ligands.copper_nd1,
            ligands.zinc_od1,
        ];
        indexes.extend(ligands.copper_ne2);
        indexes.extend(ligands.zinc_nd1);
        unique(&indexes)?;

        let mut bonds = vec![
            MetalBond {
                metal: ligands.copper,
                ligand: ligands.copper_nd1,
                amber_k: CU_ND1_AMBER_K,
                equilibrium: CU_ND1_R0,
            },
            MetalBond {
                metal: ligands.zinc,
                ligand: ligands.zinc_od1,
                amber_k: ZN_OD1_AMBER_K,
                equilibrium: ZN_OD1_R0,
            },
        ];
        for ligand in ligands.copper_ne2 {
            bonds.push(MetalBond {
                metal: ligands.copper,
                ligand,
                amber_k: CU_NE2_AMBER_K,
                equilibrium: CU_NE2_R0,
            });
        }
        for ligand in ligands.zinc_nd1 {
            bonds.push(MetalBond {
                metal: ligands.zinc,
                ligand,
                amber_k: ZN_ND1_AMBER_K,
                equilibrium: ZN_ND1_R0,
            });
        }

        let mut angles = Vec::new();
        for ligand in ligands.copper_ne2 {
            angles.push(angle(
                ligand,
                ligands.copper,
                ligands.copper_nd1,
                CU_NE2_ND1_AMBER_K,
                CU_NE2_ND1_DEGREES,
            ));
        }
        angles.push(angle(
            ligands.copper_ne2[0],
            ligands.copper,
            ligands.copper_ne2[1],
            CU_NE2_NE2_AMBER_K,
            CU_NE2_NE2_DEGREES,
        ));
        for left in 0..ligands.zinc_nd1.len() {
            for right in (left + 1)..ligands.zinc_nd1.len() {
                angles.push(angle(
                    ligands.zinc_nd1[left],
                    ligands.zinc,
                    ligands.zinc_nd1[right],
                    ZN_ND1_ND1_AMBER_K,
                    ZN_ND1_ND1_DEGREES,
                ));
            }
        }
        for ligand in ligands.zinc_nd1 {
            angles.push(angle(
                ligand,
                ligands.zinc,
                ligands.zinc_od1,
                ZN_ND1_OD1_AMBER_K,
                ZN_ND1_OD1_DEGREES,
            ));
        }
        BondedMetalSite::new(bonds, angles)
    }

    /// Replace the equilibrium of the one bond to `ligand`.
    ///
    /// The force constant is unchanged. This is how a crystal distance is
    /// used with the published constant.
    pub fn set_bond_equilibrium(
        &mut self,
        ligand: usize,
        distance_angstrom: f64,
    ) -> Result<(), MetalSiteError> {
        if !distance_angstrom.is_finite() || distance_angstrom <= 0.0 {
            return Err(MetalSiteError::new(
                "a metal–ligand equilibrium must be a positive distance",
            ));
        }
        let mut found = 0;
        for bond in &mut self.bonds {
            if bond.ligand == ligand {
                bond.equilibrium = distance_angstrom;
                found += 1;
            }
        }
        if found == 0 {
            return Err(MetalSiteError::new(format!(
                "atom {ligand} is not a ligand of this metal site"
            )));
        }
        if found > 1 {
            return Err(MetalSiteError::new(format!(
                "atom {ligand} is a ligand of more than one metal bond"
            )));
        }
        Ok(())
    }

    /// Bonds in installation order.
    pub fn bonds(&self) -> &[MetalBond] {
        &self.bonds
    }

    /// Angles in installation order.
    pub fn angles(&self) -> &[MetalAngle] {
        &self.angles
    }

    /// Add the bonds to `system` and install index-addressed harmonics.
    ///
    /// Every atom must already belong to the same molecule. The site does not
    /// merge molecules, because a merge would move atom indexes.
    pub fn install(&self, system: &mut System) -> Result<(), MetalSiteError> {
        for bond in &self.bonds {
            if bond.metal >= system.size() || bond.ligand >= system.size() {
                return Err(MetalSiteError::new("a metal-site atom index is outside the system"));
            }
            if !system.are_in_same_molecule(bond.metal, bond.ligand) {
                return Err(MetalSiteError::new(format!(
                    "atoms {} and {} are in different molecules; a metal site does not merge molecules",
                    bond.metal, bond.ligand
                )));
            }
            let permutations = system.add_bond(bond.metal, bond.ligand);
            if !permutations.is_empty() {
                return Err(MetalSiteError::new("installing the metal site moved atom indexes"));
            }
            system.set_indexed_bond_potential(
                bond.metal,
                bond.ligand,
                amber_bond(bond.amber_k, bond.equilibrium)?,
            );
        }
        for term in &self.angles {
            if term.left >= system.size()
                || term.metal >= system.size()
                || term.right >= system.size()
            {
                return Err(MetalSiteError::new("a metal-site atom index is outside the system"));
            }
            let angle = Angle::new(term.left, term.metal, term.right);
            let molecule = system.molecule_id(term.metal);
            if !system.molecule(molecule).angles().contains(&angle) {
                return Err(MetalSiteError::new(format!(
                    "atoms {}, {}, and {} do not form a bond angle",
                    term.left, term.metal, term.right
                )));
            }
            system.set_indexed_angle_potential(
                term.left,
                term.metal,
                term.right,
                amber_angle(term.amber_k, term.equilibrium)?,
            );
        }
        Ok(())
    }
}

fn angle(left: usize, metal: usize, right: usize, amber_k: f64, degrees: f64) -> MetalAngle {
    MetalAngle {
        left,
        metal,
        right,
        amber_k,
        equilibrium: degrees * PI / 180.0,
    }
}

fn check_bond(bond: &MetalBond) -> Result<(), MetalSiteError> {
    if bond.metal == bond.ligand {
        return Err(MetalSiteError::new("a metal–ligand bond needs two atoms"));
    }
    if !bond.amber_k.is_finite() || bond.amber_k <= 0.0 {
        return Err(MetalSiteError::new("a metal–ligand force constant must be positive"));
    }
    if !bond.equilibrium.is_finite() || bond.equilibrium <= 0.0 {
        return Err(MetalSiteError::new("a metal–ligand equilibrium must be a positive distance"));
    }
    Ok(())
}

fn check_angle(angle: &MetalAngle) -> Result<(), MetalSiteError> {
    if angle.left == angle.metal || angle.right == angle.metal || angle.left == angle.right {
        return Err(MetalSiteError::new("a ligand–metal–ligand angle needs three distinct atoms"));
    }
    if !angle.amber_k.is_finite() || angle.amber_k <= 0.0 {
        return Err(MetalSiteError::new("a metal-site angle force constant must be positive"));
    }
    if !angle.equilibrium.is_finite() || angle.equilibrium <= 0.0 || angle.equilibrium >= PI {
        return Err(MetalSiteError::new(
            "a metal-site angle equilibrium must be between 0 and 180 degrees",
        ));
    }
    Ok(())
}

fn has_bond(bonds: &[MetalBond], metal: usize, ligand: usize) -> bool {
    bonds.iter().any(|bond| bond.metal == metal && bond.ligand == ligand)
}

fn unique(indexes: &[usize]) -> Result<(), MetalSiteError> {
    let mut sorted = indexes.to_vec();
    sorted.sort_unstable();
    for pair in sorted.windows(2) {
        if pair[0] == pair[1] {
            return Err(MetalSiteError::new(format!(
                "atom {} is used more than once in the metal site",
                pair[0]
            )));
        }
    }
    Ok(())
}

fn amber_bond(amber_k: f64, equilibrium: f64) -> Result<Box<dyn BondPotential>, MetalSiteError> {
    let k = units::from(2.0 * amber_k, "kcal/mol/A^2")
        .map_err(|err| MetalSiteError::new(err.to_string()))?;
    Ok(Box::new(Harmonic { k, x0: equilibrium }))
}

fn amber_angle(amber_k: f64, equilibrium: f64) -> Result<Box<dyn AnglePotential>, MetalSiteError> {
    let k = units::from(2.0 * amber_k, "kcal/mol/rad^2")
        .map_err(|err| MetalSiteError::new(err.to_string()))?;
    Ok(Box::new(Harmonic { k, x0: equilibrium }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Molecule, Particle, Vector3D};

    fn ligands() -> ReducedCuZnLigands {
        ReducedCuZnLigands {
            copper: 0,
            zinc: 1,
            copper_nd1: 2,
            copper_ne2: [3, 4],
            zinc_nd1: [5, 6, 7],
            zinc_od1: 8,
        }
    }

    fn system_at_published_bonds() -> (System, BondedMetalSite) {
        let site = BondedMetalSite::reduced_cu_zn_sod(ligands()).expect("site");
        let mut molecule =
            Molecule::new(Particle::with_position("Cu", Vector3D::new(0.0, 0.0, 0.0)));
        let positions = [
            Vector3D::new(10.0, 0.0, 0.0),
            Vector3D::new(0.0, 0.0, CU_ND1_R0),
            Vector3D::new(CU_NE2_R0, 0.0, 0.0),
            Vector3D::new(0.0, CU_NE2_R0, 0.0),
            Vector3D::new(10.0, 0.0, ZN_ND1_R0),
            Vector3D::new(10.0 + ZN_ND1_R0, 0.0, 0.0),
            Vector3D::new(10.0, ZN_ND1_R0, 0.0),
            Vector3D::new(10.0, 0.0, -ZN_OD1_R0),
        ];
        let names = ["Zn", "N", "N", "N", "N", "N", "N", "O"];
        for (name, position) in names.iter().zip(positions) {
            molecule.push_unbonded(Particle::with_position(*name, position));
        }
        let mut system = System::new();
        system.add_molecule(molecule);
        site.install(&mut system).expect("install");
        (system, site)
    }

    #[test]
    fn amber_bond_energy_has_no_extra_half() {
        let (system, _) = system_at_published_bonds();
        let potential = system.bond_potential(0, 2).expect("Cu–ND1");
        assert_eq!(CU_ND1_AMBER_K, 104.7);
        assert_eq!(CU_ND1_R0, 1.98);
        assert_eq!(potential.equilibrium(), Some(CU_ND1_R0));
        let stretched = CU_ND1_R0 + 0.1;
        let expected = units::from(CU_ND1_AMBER_K * 0.01, "kcal/mol").expect("energy");
        let actual = potential.energy(stretched);
        assert!((actual - expected).abs() < 1e-12 * expected.abs());
    }

    #[test]
    fn a_repeated_atom_is_rejected() {
        let mut ligands = ligands();
        ligands.zinc = ligands.copper;
        let error = BondedMetalSite::reduced_cu_zn_sod(ligands).expect_err("duplicate");
        assert!(error.to_string().contains("more than once"));
    }

    #[test]
    fn atoms_in_different_molecules_are_not_merged() {
        let site = BondedMetalSite::new(
            vec![MetalBond {
                metal: 0,
                ligand: 1,
                amber_k: CU_ND1_AMBER_K,
                equilibrium: CU_ND1_R0,
            }],
            Vec::new(),
        )
        .expect("site");
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::new("Cu")));
        system.add_molecule(Molecule::new(Particle::new("N")));
        let error = site.install(&mut system).expect_err("two molecules");
        assert!(error.to_string().contains("does not merge"));
    }
}
