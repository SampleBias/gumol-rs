// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use gumol_core::{System, Vector3D};

/// Where the covalent bonds came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BondSource {
    /// `CONECT` records were present and are the only bond source.
    Conect,
    /// Standard-residue bonds plus peptide links across consecutive residues.
    ResidueLibrary,
}

impl BondSource {
    /// JSON spelling.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Conect => "conect",
            Self::ResidueLibrary => "residue-library",
        }
    }
}

/// How a residue is classified.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResidueKind {
    /// One of the twenty names in the residue library.
    Standard,
    /// `HOH`, `WAT`, or `SOL`.
    Solvent,
    /// Kept and written back. No library bonds.
    Other,
}

/// One atom as it will be written.
#[derive(Clone, Debug)]
pub struct AtomRecord {
    /// PDB atom name, four columns, including the alignment spaces.
    pub name: String,
    /// Blank or `A` for a kept alternate location.
    pub alt_loc: String,
    /// Element symbol stored as the particle name.
    pub element: String,
    /// Position in Ångströms.
    pub position: Vector3D,
    /// Occupancy from the file, or 1 for a built peptide.
    pub occupancy: f64,
    /// Temperature factor from the file, or 0 for a built peptide.
    pub b_factor: f64,
    /// Index of this atom in [`Structure::system`].
    pub system_index: usize,
}

/// A residue in file order.
#[derive(Clone, Debug)]
pub struct Residue {
    /// Residue name, three characters, as written.
    pub name: String,
    /// Chain id. A blank chain is a single space.
    pub chain: String,
    /// Residue sequence number.
    pub sequence: i32,
    /// Insertion code. Empty when the column is blank.
    pub insertion: String,
    /// Standard, solvent, or other.
    pub kind: ResidueKind,
    /// Library formal charge. Zero for solvent and other residues.
    pub formal_charge: i32,
    /// Atoms in file order.
    pub atoms: Vec<AtomRecord>,
}

/// A break between two residues of one chain that was not peptide-bonded.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Gap {
    /// Chain id.
    pub chain: String,
    /// Sequence number before the break.
    pub left_sequence: i32,
    /// Sequence number after the break.
    pub right_sequence: i32,
}

/// Residue topology kept beside the [`System`], not inside the particle arrays.
#[derive(Clone, Debug)]
pub struct Topology {
    /// Residues in file order.
    pub residues: Vec<Residue>,
    /// Recorded sequence gaps.
    pub gaps: Vec<Gap>,
    /// `MODEL` count, or 1 when the file has no `MODEL` records.
    pub models: usize,
    /// Dropped alternate-location atoms.
    pub alt_loc_dropped: usize,
    /// Bond source.
    pub bond_source: BondSource,
    /// Bonds as pairs of system atom indexes.
    pub bonds: Vec<(usize, usize)>,
    /// The file contained `CRYST1`.
    pub has_cryst1: bool,
}

/// A [`System`] plus the residue topology that built it.
#[derive(Clone)]
pub struct Structure {
    /// Particles, bonds, and the unit cell.
    pub system: System,
    /// Residue topology.
    pub topology: Topology,
}
