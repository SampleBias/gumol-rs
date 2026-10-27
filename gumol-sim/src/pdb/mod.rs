// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! PDB residue topology and an extended-peptide builder.
//!
//! These commands are ordinary Gumol tools. A simulation that omits
//! `pdb_reader` still loads through Chemfiles. Amber `prmtop` input is
//! unchanged.

mod builder;
mod library;
mod records;
mod topology;
mod write;

pub use self::builder::{build_peptide, read_pdb, read_pdb_path, PeptideRequest, ReadOptions};
pub use self::topology::{AtomRecord, BondSource, Gap, Residue, ResidueKind, Structure, Topology};
pub use self::write::{topology_sidecar, write_pdb, WriteOptions};

use std::fmt;
use std::fmt::Write as _;

/// Failure while reading or building a PDB structure.
#[derive(Debug)]
pub struct PdbError {
    message: String,
}

impl PdbError {
    fn new(message: impl Into<String>) -> PdbError {
        PdbError {
            message: message.into(),
        }
    }
}

impl fmt::Display for PdbError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}", self.message)
    }
}

impl std::error::Error for PdbError {}

/// JSON family for tool commands. Simulation results stay on schema 2 and do
/// not carry this field.
pub const TOOL_FAMILY: &str = "tools";

/// Counts an agent uses after a read or a peptide build.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Summary {
    /// Kept atoms.
    pub atoms: usize,
    /// Residues, including solvent and unrecognized residues.
    pub residues: usize,
    /// Chain ids in file order.
    pub chains: Vec<String>,
    /// `MODEL` records found. One when the file has none.
    pub models: usize,
    /// Alternate locations other than blank or A.
    pub alt_loc_dropped: usize,
    /// Sequence gaps that were not bonded.
    pub gaps: usize,
    /// Residues in the twenty-name library.
    pub standard_residues: usize,
    /// `HOH`, `WAT`, or `SOL`.
    pub solvent_residues: usize,
    /// Residues that are neither standard nor solvent.
    pub other_residues: usize,
    /// Covalent bonds installed on the system.
    pub bonds: usize,
    /// `conect` or `residue-library`.
    pub bond_source: BondSource,
    /// A `CRYST1` record was present.
    pub has_cryst1: bool,
}

impl Structure {
    /// Summary counts for this structure.
    pub fn summary(&self) -> Summary {
        let mut chains = Vec::new();
        let mut standard = 0;
        let mut solvent = 0;
        let mut other = 0;
        for residue in &self.topology.residues {
            if !chains.iter().any(|chain| chain == &residue.chain) {
                chains.push(residue.chain.clone());
            }
            match residue.kind {
                ResidueKind::Standard => standard += 1,
                ResidueKind::Solvent => solvent += 1,
                ResidueKind::Other => other += 1,
            }
        }
        Summary {
            atoms: self.system.size(),
            residues: self.topology.residues.len(),
            chains,
            models: self.topology.models,
            alt_loc_dropped: self.topology.alt_loc_dropped,
            gaps: self.topology.gaps.len(),
            standard_residues: standard,
            solvent_residues: solvent,
            other_residues: other,
            bonds: self.topology.bonds.len(),
            bond_source: self.topology.bond_source,
            has_cryst1: self.topology.has_cryst1,
        }
    }
}

/// One JSON object for a successful tool call. `extra` values are already JSON.
pub fn success_json(
    operation: &str,
    input: &str,
    summary: &Summary,
    elapsed_ms: u128,
    extra: &str,
) -> String {
    let chains = summary
        .chains
        .iter()
        .map(|chain| json_string(chain))
        .collect::<Vec<_>>()
        .join(",");
    let tail = if extra.is_empty() {
        String::new()
    } else {
        format!(",{extra}")
    };
    format!(
        "{{\"schema_version\":1,\"family\":{family},\"status\":\"ok\",\"operation\":{operation},\"input\":{input},\"atoms\":{atoms},\"residues\":{residues},\"chains\":[{chains}],\"models\":{models},\"alt_loc_dropped\":{dropped},\"gaps\":{gaps},\"standard_residues\":{standard},\"solvent_residues\":{solvent},\"other_residues\":{other},\"bonds\":{bonds},\"bond_source\":{source},\"has_cryst1\":{cryst},\"elapsed_ms\":{elapsed}{tail}}}",
        family = json_string(TOOL_FAMILY),
        operation = json_string(operation),
        input = json_string(input),
        atoms = summary.atoms,
        residues = summary.residues,
        models = summary.models,
        dropped = summary.alt_loc_dropped,
        gaps = summary.gaps,
        standard = summary.standard_residues,
        solvent = summary.solvent_residues,
        other = summary.other_residues,
        bonds = summary.bonds,
        source = json_string(summary.bond_source.as_str()),
        cryst = summary.has_cryst1,
        elapsed = elapsed_ms,
    )
}

/// One JSON object for a failed tool call.
pub fn error_json(phase: &str, input: &str, message: &str, code: u8) -> String {
    format!(
        "{{\"schema_version\":1,\"family\":{family},\"status\":\"error\",\"phase\":{phase},\"input\":{input},\"message\":{message},\"exit_code\":{code}}}",
        family = json_string(TOOL_FAMILY),
        phase = json_string(phase),
        input = json_string(input),
        message = json_string(message),
    )
}

/// Escape a string as one JSON string, including the quotes.
pub fn json_string(value: &str) -> String {
    let mut escaped = String::with_capacity(value.len() + 2);
    escaped.push('"');
    for character in value.chars() {
        match character {
            '"' => escaped.push_str("\\\""),
            '\\' => escaped.push_str("\\\\"),
            '\n' => escaped.push_str("\\n"),
            '\r' => escaped.push_str("\\r"),
            '\t' => escaped.push_str("\\t"),
            c if c.is_control() => {
                let _ = write!(escaped, "\\u{:04x}", u32::from(c));
            }
            c => escaped.push(c),
        }
    }
    escaped.push('"');
    escaped
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::UnitCell;

    fn degrees(
        cell: &UnitCell,
        a: gumol_core::Vector3D,
        b: gumol_core::Vector3D,
        c: gumol_core::Vector3D,
        d: gumol_core::Vector3D,
    ) -> f64 {
        cell.dihedral(&a, &b, &c, &d).to_degrees()
    }

    #[test]
    fn residue_library_has_twenty_names_and_closed_bonds() {
        let residues = library::residues().expect("library");
        assert_eq!(residues.len(), 20);
        assert!(residues["GLY"].atoms.iter().all(|name| name != "CB"));
        assert_eq!(residues["ASP"].formal_charge, -1);
        assert_eq!(residues["LYS"].formal_charge, 1);
    }

    #[test]
    fn extended_alanine_dipeptide_matches_phi_and_psi() {
        let structure = build_peptide(&PeptideRequest {
            sequence: "AA".to_string(),
            conformation: "extended".to_string(),
            box_angstrom: None,
            charged_termini: false,
        })
        .expect("peptide");
        assert_eq!(structure.summary().atoms, 10);
        assert!(structure.summary().bonds > 0);
        let cell = UnitCell::infinite();
        let at = |residue: usize, name: &str| {
            let atom = structure.topology.residues[residue]
                .atoms
                .iter()
                .find(|atom| atom.name.trim() == name)
                .expect(name);
            structure.system.particles().position[atom.system_index]
        };
        let psi = degrees(&cell, at(0, "N"), at(0, "CA"), at(0, "C"), at(1, "N"));
        let phi = degrees(&cell, at(0, "C"), at(1, "N"), at(1, "CA"), at(1, "C"));
        assert!((psi - 135.0).abs() < 1.0, "psi {psi}");
        assert!((phi - -135.0).abs() < 1.0, "phi {phi}");
        let glycine = build_peptide(&PeptideRequest {
            sequence: "G".to_string(),
            conformation: "extended".to_string(),
            box_angstrom: None,
            charged_termini: false,
        })
        .expect("gly");
        assert!(glycine.topology.residues[0].atoms.iter().all(|atom| atom.name.trim() != "CB"));
        assert_eq!(glycine.summary().atoms, 4);
        assert!(!structure.system.molecules().next().expect("molecule").dihedrals().is_empty());
    }

    #[test]
    fn two_chains_round_trip_keeps_the_gap_and_drops_the_alt_loc() {
        let text = two_chain_pdb();
        let structure = read_pdb(&text, ReadOptions::default()).expect("read");
        let summary = structure.summary();
        assert_eq!(summary.alt_loc_dropped, 1);
        assert_eq!(summary.gaps, 1);
        assert_eq!(summary.chains, vec!["A".to_string(), "B".to_string()]);
        assert_eq!(summary.standard_residues, summary.residues);
        assert_eq!(summary.bond_source, BondSource::ResidueLibrary);
        assert!(summary.has_cryst1);
        assert_eq!(structure.system.molecules().count(), 3);
        let written = write_pdb(&structure, WriteOptions { conect: false }).expect("write");
        let again = read_pdb(&written, ReadOptions::default()).expect("reread");
        assert_eq!(again.summary().atoms, summary.atoms);
        assert_eq!(again.summary().gaps, 1);
        assert_eq!(again.summary().alt_loc_dropped, 0);
        for (left, right) in structure.topology.residues.iter().zip(again.topology.residues.iter())
        {
            assert_eq!(left.name.trim(), right.name.trim());
            assert_eq!(left.chain, right.chain);
            assert_eq!(left.sequence, right.sequence);
            for (a, b) in left.atoms.iter().zip(right.atoms.iter()) {
                let delta = (a.position - b.position).norm();
                assert!(delta < 1.0e-3, "{delta}");
            }
        }
        let Err(error) = read_pdb("ATOM short\n", ReadOptions::default()) else {
            panic!("a truncated ATOM line was accepted");
        };
        assert!(error.to_string().contains("truncated") || error.to_string().contains("no kept"));
    }

    fn two_chain_pdb() -> String {
        let mut lines =
            vec!["CRYST1   40.000   30.000   20.000  90.00  90.00  90.00 P 1".to_string()];
        let atoms = [
            (1, " N  ", " ", "ALA", "A", 1, 0.000, 0.000, 0.000, "N"),
            (2, " CA ", " ", "ALA", "A", 1, 1.458, 0.000, 0.000, "C"),
            (3, " C  ", " ", "ALA", "A", 1, 2.100, 1.200, 0.000, "C"),
            (4, " O  ", " ", "ALA", "A", 1, 1.700, 2.300, 0.000, "O"),
            (5, " CB ", " ", "ALA", "A", 1, 1.800, -1.000, 1.000, "C"),
            (6, " N  ", " ", "ALA", "A", 2, 3.300, 1.200, 0.000, "N"),
            (7, " CA ", "A", "ALA", "A", 2, 4.200, 2.200, 0.000, "C"),
            (7, " CA ", "B", "ALA", "A", 2, 4.900, 2.900, 0.100, "C"),
            (8, " C  ", " ", "ALA", "A", 2, 5.200, 1.800, 0.800, "C"),
            (9, " O  ", " ", "ALA", "A", 2, 5.800, 2.600, 1.400, "O"),
            (10, " CB ", " ", "ALA", "A", 2, 4.000, 3.200, 1.000, "C"),
            (11, " N  ", " ", "ALA", "A", 5, 10.000, 10.000, 10.000, "N"),
            (12, " CA ", " ", "ALA", "A", 5, 11.458, 10.000, 10.000, "C"),
            (13, " C  ", " ", "ALA", "A", 5, 12.100, 11.200, 10.000, "C"),
            (14, " O  ", " ", "ALA", "A", 5, 11.700, 12.300, 10.000, "O"),
            (15, " CB ", " ", "ALA", "A", 5, 11.800, 9.000, 11.000, "C"),
            (16, " N  ", " ", "GLY", "B", 1, 0.000, 0.000, 15.000, "N"),
            (17, " CA ", " ", "GLY", "B", 1, 1.458, 0.000, 15.000, "C"),
            (18, " C  ", " ", "GLY", "B", 1, 2.100, 1.200, 15.000, "C"),
            (19, " O  ", " ", "GLY", "B", 1, 1.700, 2.300, 15.000, "O"),
        ];
        for (serial, name, alt, residue, chain, sequence, x, y, z, element) in atoms {
            lines.push(format!(
                "ATOM  {serial:5} {name}{alt}{residue} {chain}{sequence:4}    {x:8.3}{y:8.3}{z:8.3}  1.00  0.00           {element:>2}"
            ));
        }
        lines.push("END".to_string());
        lines.join("\n")
    }
}
