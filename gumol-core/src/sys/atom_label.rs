// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

/// Chemical identity of one atom, kept apart from the particle name.
///
/// The particle name is the force-field type used to look up potentials.
/// These labels are the atom name, residue, and atomic number used by
/// selections. An empty label list means the system has no chemical names.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AtomLabel {
    /// Atom name, such as `CA` or `N`. Empty when the topology did not carry one.
    pub atom: String,
    /// Residue name, such as `ALA`. Empty when the topology did not carry one.
    pub residue: String,
    /// 1-based residue index in topology order. Zero when unknown.
    ///
    /// This is the order of residues in the topology, not an author residue
    /// number from a PDB file.
    pub residue_number: usize,
    /// Atomic number. Zero when unknown.
    pub atomic_number: u8,
}

impl AtomLabel {
    /// A label with no chemical information.
    pub fn unknown() -> AtomLabel {
        AtomLabel {
            atom: String::new(),
            residue: String::new(),
            residue_number: 0,
            atomic_number: 0,
        }
    }
}
