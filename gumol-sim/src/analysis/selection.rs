// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Selections are data. A later protein is a new list of these rows, not a
//! change to the engine.

use gumol_core::System;

use super::element;
use super::AnalysisError;

/// One named group of atoms. Criteria that are set are combined with AND.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SelectionQuery {
    /// Name used by observables.
    pub name: String,
    /// Every atom, before the other criteria narrow it.
    pub all: bool,
    /// Explicit 0-based particle indexes.
    pub indices: Vec<usize>,
    /// Atom names such as `CA`. Matched against the chemical label, or the
    /// particle name when the system has no labels.
    pub atoms: Vec<String>,
    /// Force-field particle names.
    pub particle_names: Vec<String>,
    /// Residue names such as `ALA`.
    pub residues: Vec<String>,
    /// 1-based residue indexes in topology order.
    pub residue_numbers: Vec<usize>,
    /// Element symbols such as `C` or `Ca`.
    pub elements: Vec<String>,
}

impl SelectionQuery {
    /// Resolve this row against `system`.
    pub fn resolve(&self, system: &System) -> Result<Vec<usize>, AnalysisError> {
        if self.name.is_empty() {
            return Err(AnalysisError::new("a selection needs a name"));
        }
        let has_filter = self.all
            || !self.indices.is_empty()
            || !self.atoms.is_empty()
            || !self.particle_names.is_empty()
            || !self.residues.is_empty()
            || !self.residue_numbers.is_empty()
            || !self.elements.is_empty();
        if !has_filter {
            return Err(AnalysisError::new(format!("selection '{}' has no criteria", self.name)));
        }
        for &index in &self.indices {
            if index >= system.size() {
                return Err(AnalysisError::new(format!(
                    "selection '{}' index {index} is outside the system",
                    self.name
                )));
            }
        }
        let mut chosen = Vec::new();
        for index in 0..system.size() {
            if self.matches(system, index)? {
                chosen.push(index);
            }
        }
        if chosen.is_empty() {
            return Err(AnalysisError::new(format!("selection '{}' matches no atoms", self.name)));
        }
        Ok(chosen)
    }

    fn matches(&self, system: &System, index: usize) -> Result<bool, AnalysisError> {
        if !self.indices.is_empty() && !self.indices.contains(&index) {
            return Ok(false);
        }
        if !self.all && self.indices.is_empty() && self.only_all_missing() {
            return Ok(false);
        }
        if !self.atoms.is_empty() && !self.atoms.iter().any(|atom| atom_name(system, index) == atom)
        {
            return Ok(false);
        }
        if !self.particle_names.is_empty()
            && !self.particle_names.iter().any(|name| system.particles().name[index] == *name)
        {
            return Ok(false);
        }
        if !self.residues.is_empty() || !self.residue_numbers.is_empty() {
            let Some(label) = system.atom_labels().get(index) else {
                return Ok(false);
            };
            if !self.residues.is_empty() && !self.residues.contains(&label.residue) {
                return Ok(false);
            }
            if !self.residue_numbers.is_empty()
                && !self.residue_numbers.contains(&label.residue_number)
            {
                return Ok(false);
            }
        }
        if !self.elements.is_empty() {
            let numbers = element_numbers(&self.elements)?;
            if !numbers.contains(&element::atomic_number(system, index)) {
                return Ok(false);
            }
        }
        if self.indices.is_empty() && !self.all && !self.has_positive_filter() {
            return Ok(false);
        }
        Ok(true)
    }

    fn only_all_missing(&self) -> bool {
        !self.all && !self.has_positive_filter()
    }

    fn has_positive_filter(&self) -> bool {
        !self.atoms.is_empty()
            || !self.particle_names.is_empty()
            || !self.residues.is_empty()
            || !self.residue_numbers.is_empty()
            || !self.elements.is_empty()
    }
}

fn atom_name(system: &System, index: usize) -> &str {
    if let Some(label) = system.atom_labels().get(index) {
        if !label.atom.is_empty() {
            return label.atom.as_str();
        }
    }
    &system.particles().name[index]
}

fn element_numbers(elements: &[String]) -> Result<Vec<u8>, AnalysisError> {
    let mut numbers = Vec::with_capacity(elements.len());
    for symbol in elements {
        let Some(number) = element::parse_symbol(symbol) else {
            return Err(AnalysisError::new(format!(
                "unknown element '{symbol}'; use the symbol, such as C or Ca"
            )));
        };
        numbers.push(number);
    }
    Ok(numbers)
}
