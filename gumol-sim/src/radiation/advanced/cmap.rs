// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Pair a native PDB topology with a CMAP grid and load the text grid format.

#![allow(clippy::similar_names)]

use std::fmt;
use std::fs;
use std::path::Path;

use gumol_core::units;
use gumol_core::{CmapGrid, CmapTerm, System, Vector3D};

use crate::pdb::{json_string, Residue, Topology};

/// JSON family for the CMAP command. Simulation results stay on schema 2.
pub const FAMILY: &str = "advanced-radiation";

/// Failure while reading a grid or pairing it with a topology.
#[derive(Debug)]
pub struct CmapError {
    message: String,
}

impl CmapError {
    fn new(message: impl Into<String>) -> CmapError {
        CmapError {
            message: message.into(),
        }
    }
}

impl fmt::Display for CmapError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}", self.message)
    }
}

impl std::error::Error for CmapError {}

/// One `[[cmap]]` entry. A missing chain and residue name applies to every residue.
#[derive(Clone, Debug)]
pub struct CmapRule {
    /// Index into the grid list passed to [`assign`].
    pub grid: usize,
    /// Restrict the entry to this chain id.
    pub chain: Option<String>,
    /// Restrict the entry to this residue name.
    pub residue_name: Option<String>,
}

/// Which residues [`assign`] considers. `None` means every residue.
#[derive(Clone, Debug, Default)]
pub struct CmapSelection {
    /// Chain id, compared after trimming.
    pub chain: Option<String>,
    /// Residue sequence number.
    pub sequence: Option<i32>,
}

/// One residue that received a CMAP term.
#[derive(Clone, Debug)]
pub struct MappedResidue {
    /// Chain id as stored on the topology.
    pub chain: String,
    /// Residue sequence number.
    pub sequence: i32,
    /// Residue name as stored on the topology.
    pub name: String,
    /// φ in radians at assignment time.
    pub phi: f64,
    /// ψ in radians at assignment time.
    pub psi: f64,
    /// Term registered for this residue. `grid` indexes the caller's grid list.
    pub term: CmapTerm,
}

/// Result of pairing rules with a topology.
#[derive(Clone, Debug)]
pub struct CmapAssignment {
    /// Residues that have both backbone quartets.
    pub mapped: Vec<MappedResidue>,
    /// Residues that were selected but are missing φ or ψ.
    pub skipped: usize,
}

/// Read a CMAP grid file. Energies are converted into gumol's internal unit.
pub fn load_grid(path: &Path) -> Result<CmapGrid, CmapError> {
    let text = fs::read_to_string(path).map_err(|err| CmapError::new(format!("{err}")))?;
    parse_grid(&text)
}

/// Parse the text grid format.
pub fn parse_grid(text: &str) -> Result<CmapGrid, CmapError> {
    let mut units_name: Option<String> = None;
    let mut phi_min_deg: Option<f64> = None;
    let mut phi_step_deg: Option<f64> = None;
    let mut phi_count: Option<usize> = None;
    let mut psi_min_deg: Option<f64> = None;
    let mut psi_step_deg: Option<f64> = None;
    let mut psi_count: Option<usize> = None;
    let mut periodic_endpoint = false;
    let mut samples = Vec::new();
    let mut numbers_started = false;

    for (line_number, raw) in text.lines().enumerate() {
        let line = strip_comment(raw).trim();
        if line.is_empty() {
            continue;
        }
        if !numbers_started {
            if let Some((key, value)) = header(line) {
                match key {
                    "units" => units_name = Some(value.to_string()),
                    "phi_min_deg" => phi_min_deg = Some(parse_f64(value, line_number)?),
                    "phi_step_deg" => phi_step_deg = Some(parse_f64(value, line_number)?),
                    "phi_count" => phi_count = Some(parse_count(value, line_number)?),
                    "psi_min_deg" => psi_min_deg = Some(parse_f64(value, line_number)?),
                    "psi_step_deg" => psi_step_deg = Some(parse_f64(value, line_number)?),
                    "psi_count" => psi_count = Some(parse_count(value, line_number)?),
                    "periodic_endpoint" => {
                        periodic_endpoint = parse_bool(value, line_number)?;
                    }
                    _ => {
                        return Err(CmapError::new(format!(
                            "line {}: unknown CMAP key '{key}'",
                            line_number + 1
                        )))
                    }
                }
                continue;
            }
        }
        numbers_started = true;
        for token in line.split_whitespace() {
            samples.push(parse_f64(token, line_number)?);
        }
    }

    let units_name = units_name.ok_or_else(|| CmapError::new("CMAP grid is missing units"))?;
    let phi_min_deg =
        phi_min_deg.ok_or_else(|| CmapError::new("CMAP grid is missing phi_min_deg"))?;
    let phi_step_deg =
        phi_step_deg.ok_or_else(|| CmapError::new("CMAP grid is missing phi_step_deg"))?;
    let phi_count = phi_count.ok_or_else(|| CmapError::new("CMAP grid is missing phi_count"))?;
    let psi_min_deg =
        psi_min_deg.ok_or_else(|| CmapError::new("CMAP grid is missing psi_min_deg"))?;
    let psi_step_deg =
        psi_step_deg.ok_or_else(|| CmapError::new("CMAP grid is missing psi_step_deg"))?;
    let psi_count = psi_count.ok_or_else(|| CmapError::new("CMAP grid is missing psi_count"))?;
    if phi_step_deg <= 0.0 || psi_step_deg <= 0.0 {
        return Err(CmapError::new("CMAP grid steps must be positive"));
    }
    if samples.len() != phi_count * psi_count {
        return Err(CmapError::new(format!(
            "CMAP grid has {} samples, expected {}",
            samples.len(),
            phi_count * psi_count
        )));
    }
    let factor = match units_name.as_str() {
        "kJ/mol" => units::from(1.0, "kJ/mol").map_err(|err| CmapError::new(err.to_string()))?,
        "kcal/mol" => {
            units::from(1.0, "kcal/mol").map_err(|err| CmapError::new(err.to_string()))?
        }
        other => {
            return Err(CmapError::new(format!(
                "CMAP units must be kJ/mol or kcal/mol, found {other}"
            )))
        }
    };
    let mut energies: Vec<f64> = samples.iter().map(|value| value * factor).collect();
    let (phi_count, psi_count) = if periodic_endpoint {
        drop_periodic_endpoint(&mut energies, phi_count, psi_count, factor)?
    } else {
        (phi_count, psi_count)
    };
    CmapGrid::periodic(
        phi_min_deg.to_radians(),
        phi_step_deg.to_radians(),
        phi_count,
        psi_min_deg.to_radians(),
        psi_step_deg.to_radians(),
        psi_count,
        energies,
    )
    .map_err(|err| CmapError::new(err.to_string()))
}

/// Pair `rules` with `topology`. More specific rules win. Later rules break a tie.
///
/// A residue with no matching rule is ignored. A matching residue without both
/// backbone quartets is counted in [`CmapAssignment::skipped`].
pub fn assign(
    system: &System,
    topology: &Topology,
    rules: &[CmapRule],
    selection: &CmapSelection,
) -> Result<CmapAssignment, CmapError> {
    if let Some(chain) = &selection.chain {
        let found = topology.residues.iter().any(|residue| same_chain(&residue.chain, chain));
        if !found {
            return Err(CmapError::new(format!("chain {chain} is not in the structure")));
        }
    }
    if let Some(sequence) = selection.sequence {
        let chain = selection
            .chain
            .clone()
            .unwrap_or_else(|| sole_chain(topology).unwrap_or("A").to_string());
        let found = topology
            .residues
            .iter()
            .any(|residue| residue.sequence == sequence && same_chain(&residue.chain, &chain));
        if !found {
            return Err(CmapError::new(format!(
                "residue {sequence} on chain {chain} was not found"
            )));
        }
    }

    let mut mapped = Vec::new();
    let mut skipped = 0;
    for (index, residue) in topology.residues.iter().enumerate() {
        if !selected(residue, selection, topology) {
            continue;
        }
        let Some(rule) = best_rule(residue, rules) else {
            continue;
        };
        match term_for(system, topology, index, rule.grid) {
            Some(mapped_residue) => mapped.push(mapped_residue),
            None => skipped += 1,
        }
    }
    Ok(CmapAssignment { mapped, skipped })
}

/// Copy `grids` onto `system` and register the assigned terms.
pub fn install(system: &mut System, grids: Vec<CmapGrid>, assignment: &CmapAssignment) {
    let mut ids = Vec::with_capacity(grids.len());
    for grid in grids {
        ids.push(system.add_cmap_grid(grid));
    }
    for residue in &assignment.mapped {
        let mut term = residue.term;
        term.grid = ids[term.grid];
        system.add_cmap_term(term);
    }
}

/// Maximum relative difference between analytic CMAP forces and a central
/// difference of the CMAP energy. The step is \(10^{-4}\) Å. An empty term
/// list returns 0.
pub fn max_force_relative_error(system: &System) -> f64 {
    let analytic = gumol_core::compute::cmap_forces(system);
    let mut atoms = Vec::new();
    for term in system.cmap_terms() {
        atoms.extend(term.phi);
        atoms.extend(term.psi);
    }
    atoms.sort_unstable();
    atoms.dedup();
    let delta = 1.0e-4;
    let mut max_error = 0.0_f64;
    for atom in atoms {
        let mut numeric = Vector3D::zero();
        for axis in 0..3 {
            let plus = displaced_energy(system, atom, axis, delta);
            let minus = displaced_energy(system, atom, axis, -delta);
            numeric[axis] = -(plus - minus) / (2.0 * delta);
        }
        let difference = (analytic[atom] - numeric).norm();
        let scale = analytic[atom].norm() + 1.0e-6;
        max_error = max_error.max(difference / scale);
    }
    max_error
}

/// Per-residue CMAP energies in internal units, in the order [`install`] registered them.
pub fn residue_energies(system: &System) -> Vec<f64> {
    system
        .cmap_terms()
        .iter()
        .map(|term| {
            let phi = system.dihedral(term.phi[0], term.phi[1], term.phi[2], term.phi[3]);
            let psi = system.dihedral(term.psi[0], term.psi[1], term.psi[2], term.psi[3]);
            system.cmap_grid(term.grid).energy(phi, psi)
        })
        .collect()
}

/// Sidecar listing φ, ψ, and the CMAP energy of each mapped residue.
pub fn sidecar(assignment: &CmapAssignment, energies_kj: &[f64]) -> String {
    let residues = assignment
        .mapped
        .iter()
        .zip(energies_kj)
        .map(|(residue, energy)| {
            format!(
                "{{\"chain\":{},\"sequence\":{},\"phi_deg\":{},\"psi_deg\":{},\"energy_kj_mol\":{}}}",
                json_string(&residue.chain),
                residue.sequence,
                residue.phi.to_degrees(),
                residue.psi.to_degrees(),
                energy
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    format!("{{\"residues\":[{residues}]}}")
}

/// One JSON object for a successful check. Pass `None` for the two numeric
/// fields when the command is only validating.
pub fn success_json(
    input: &str,
    grid: &str,
    mapped: usize,
    skipped: usize,
    energy_kj_mol: Option<f64>,
    max_force_relative_error: Option<f64>,
    elapsed_ms: u128,
) -> String {
    format!(
        "{{\"schema_version\":1,\"family\":{},\"status\":\"ok\",\"operation\":\"cmap-check\",\"input\":{},\"grid\":{},\"mapped_residues\":{mapped},\"skipped_residues\":{skipped},\"energy_kj_mol\":{},\"max_force_relative_error\":{},\"elapsed_ms\":{elapsed_ms}}}",
        json_string(FAMILY),
        json_string(input),
        json_string(grid),
        json_optional(energy_kj_mol),
        json_optional(max_force_relative_error),
    )
}

/// One JSON object for a failed CMAP command.
pub fn error_json(phase: &str, input: &str, message: &str, code: u8) -> String {
    format!(
        "{{\"schema_version\":1,\"family\":{},\"status\":\"error\",\"phase\":{},\"input\":{},\"message\":{},\"exit_code\":{code}}}",
        json_string(FAMILY),
        json_string(phase),
        json_string(input),
        json_string(message),
    )
}

fn json_optional(value: Option<f64>) -> String {
    value.map_or_else(|| "null".to_string(), |value| value.to_string())
}

fn displaced_energy(system: &System, atom: usize, axis: usize, delta: f64) -> f64 {
    let mut moved = system.clone();
    let mut step = Vector3D::zero();
    step[axis] = delta;
    moved.cell.vector_image(&mut step);
    let mut position = moved.particles().position[atom];
    position += step;
    moved.particles_mut().position[atom] = position;
    moved.energy_evaluator().cmap()
}

fn selected(residue: &Residue, selection: &CmapSelection, topology: &Topology) -> bool {
    if let Some(chain) = &selection.chain {
        if !same_chain(&residue.chain, chain) {
            return false;
        }
    } else if let Some(sequence) = selection.sequence {
        let only = sole_chain(topology);
        let chain_a = residue.chain.trim() == "A";
        if only.is_none() && !chain_a {
            return false;
        }
        if residue.sequence != sequence {
            return false;
        }
    }
    if let Some(sequence) = selection.sequence {
        if residue.sequence != sequence {
            return false;
        }
    }
    true
}

fn sole_chain(topology: &Topology) -> Option<&str> {
    let mut chain: Option<&str> = None;
    for residue in &topology.residues {
        match chain {
            None => chain = Some(residue.chain.as_str()),
            Some(existing) if existing == residue.chain => {}
            Some(_) => return None,
        }
    }
    chain
}

fn best_rule<'a>(residue: &Residue, rules: &'a [CmapRule]) -> Option<&'a CmapRule> {
    let mut best: Option<&CmapRule> = None;
    let mut best_score = 0_u8;
    for rule in rules {
        if !rule_matches(rule, residue) {
            continue;
        }
        let score = specificity(rule);
        if best.is_none() || score >= best_score {
            best = Some(rule);
            best_score = score;
        }
    }
    best
}

fn specificity(rule: &CmapRule) -> u8 {
    match (&rule.chain, &rule.residue_name) {
        (Some(_), Some(_)) => 2,
        (None, None) => 0,
        _ => 1,
    }
}

fn rule_matches(rule: &CmapRule, residue: &Residue) -> bool {
    if let Some(chain) = &rule.chain {
        if !same_chain(&residue.chain, chain) {
            return false;
        }
    }
    if let Some(name) = &rule.residue_name {
        if residue.name.trim() != name.trim() {
            return false;
        }
    }
    true
}

fn same_chain(stored: &str, requested: &str) -> bool {
    stored.trim() == requested.trim()
}

fn term_for(
    system: &System,
    topology: &Topology,
    index: usize,
    grid: usize,
) -> Option<MappedResidue> {
    let residue = &topology.residues[index];
    let previous = index
        .checked_sub(1)
        .filter(|&other| topology.residues[other].chain == residue.chain);
    let next = index.checked_add(1).filter(|&other| {
        other < topology.residues.len() && topology.residues[other].chain == residue.chain
    });
    let previous = previous.filter(|&other| !gapped(topology, &topology.residues[other], residue));
    let next = next.filter(|&other| !gapped(topology, residue, &topology.residues[other]));
    let previous = previous?;
    let next = next?;
    let phi = [
        atom(&topology.residues[previous], "C")?,
        atom(residue, "N")?,
        atom(residue, "CA")?,
        atom(residue, "C")?,
    ];
    let psi = [phi[1], phi[2], phi[3], atom(&topology.residues[next], "N")?];
    let phi_angle = system.dihedral(phi[0], phi[1], phi[2], phi[3]);
    let psi_angle = system.dihedral(psi[0], psi[1], psi[2], psi[3]);
    if !phi_angle.is_finite() || !psi_angle.is_finite() {
        return None;
    }
    Some(MappedResidue {
        chain: residue.chain.clone(),
        sequence: residue.sequence,
        name: residue.name.clone(),
        phi: phi_angle,
        psi: psi_angle,
        term: CmapTerm { phi, psi, grid },
    })
}

fn gapped(topology: &Topology, left: &Residue, right: &Residue) -> bool {
    topology.gaps.iter().any(|gap| {
        gap.chain == left.chain
            && gap.left_sequence == left.sequence
            && gap.right_sequence == right.sequence
    })
}

fn atom(residue: &Residue, name: &str) -> Option<usize> {
    residue
        .atoms
        .iter()
        .find(|atom| atom.name.trim() == name)
        .map(|atom| atom.system_index)
}

fn strip_comment(line: &str) -> &str {
    match line.find('#') {
        Some(index) => &line[..index],
        None => line,
    }
}

fn header(line: &str) -> Option<(&str, &str)> {
    let mut parts = line.split_whitespace();
    let key = parts.next()?;
    if !key.chars().next()?.is_ascii_alphabetic() {
        return None;
    }
    let value = line[key.len()..].trim();
    if value.is_empty() {
        return None;
    }
    Some((key, value))
}

fn parse_f64(token: &str, line_number: usize) -> Result<f64, CmapError> {
    let value: f64 = token.parse().map_err(|_| {
        CmapError::new(format!("line {}: expected a number, found '{token}'", line_number + 1))
    })?;
    if value.is_finite() {
        Ok(value)
    } else {
        Err(CmapError::new(format!("line {}: non-finite sample", line_number + 1)))
    }
}

fn parse_count(token: &str, line_number: usize) -> Result<usize, CmapError> {
    let value: i64 = token.parse().map_err(|_| {
        CmapError::new(format!(
            "line {}: expected an integer count, found '{token}'",
            line_number + 1
        ))
    })?;
    if value < 2 {
        return Err(CmapError::new("CMAP grid needs at least 2 points on each axis"));
    }
    usize::try_from(value).map_err(|_| CmapError::new("CMAP count does not fit this build"))
}

fn parse_bool(token: &str, line_number: usize) -> Result<bool, CmapError> {
    match token {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(CmapError::new(format!(
            "line {}: periodic_endpoint must be true or false",
            line_number + 1
        ))),
    }
}

fn drop_periodic_endpoint(
    energies: &mut Vec<f64>,
    phi_count: usize,
    psi_count: usize,
    factor: f64,
) -> Result<(usize, usize), CmapError> {
    if phi_count < 3 || psi_count < 3 {
        return Err(CmapError::new("a periodic endpoint needs at least 3 points on each axis"));
    }
    let tolerance = factor.abs() * 1.0e-4;
    for j in 0..psi_count {
        let first = energies[phi_count * j];
        let last = energies[phi_count - 1 + phi_count * j];
        if (first - last).abs() > tolerance {
            return Err(CmapError::new(
                "periodic_endpoint is set but the last φ column does not repeat the first",
            ));
        }
    }
    for i in 0..phi_count {
        let first = energies[i];
        let last = energies[i + phi_count * (psi_count - 1)];
        if (first - last).abs() > tolerance {
            return Err(CmapError::new(
                "periodic_endpoint is set but the last ψ row does not repeat the first",
            ));
        }
    }
    let unique_phi = phi_count - 1;
    let unique_psi = psi_count - 1;
    let mut unique = Vec::with_capacity(unique_phi * unique_psi);
    for j in 0..unique_psi {
        for i in 0..unique_phi {
            unique.push(energies[i + phi_count * j]);
        }
    }
    *energies = unique;
    Ok((unique_phi, unique_psi))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdb::{build_peptide, PeptideRequest};
    use approx::assert_relative_eq;
    use gumol_core::units;

    fn peptide(sequence: &str) -> crate::pdb::Structure {
        build_peptide(&PeptideRequest {
            sequence: sequence.to_string(),
            conformation: "extended".to_string(),
            box_angstrom: None,
            charged_termini: false,
        })
        .expect("peptide")
    }

    fn constant(value_kj: f64) -> CmapGrid {
        let text = format!(
            "units kJ/mol\nphi_min_deg -180\nphi_step_deg 180\nphi_count 2\npsi_min_deg -180\npsi_step_deg 180\npsi_count 2\n{value_kj} {value_kj} {value_kj} {value_kj}\n"
        );
        parse_grid(&text).expect("grid")
    }

    #[test]
    fn constant_grid_energy_scales_with_mapped_residues_and_forces_vanish() {
        let structure = peptide("ACDEF");
        let grid = constant(1.25);
        let rules = [CmapRule {
            grid: 0,
            chain: None,
            residue_name: None,
        }];
        let assignment =
            assign(&structure.system, &structure.topology, &rules, &CmapSelection::default())
                .expect("assign");
        assert_eq!(assignment.mapped.len(), 3);
        assert_eq!(assignment.skipped, 2);
        let mut system = structure.system.clone();
        install(&mut system, vec![grid], &assignment);
        let expected = units::from(1.25, "kJ/mol").unwrap() * 3.0;
        assert_relative_eq!(system.energy_evaluator().cmap(), expected, epsilon = 1e-9);
        let forces = gumol_core::compute::cmap_forces(&system);
        let tolerance = units::from(1e-10, "kJ/mol").unwrap();
        for force in &forces {
            assert!(force.norm() < tolerance, "force {}", force.norm());
        }
        assert!(max_force_relative_error(&system) < 1e-4);
    }

    #[test]
    fn chain_ends_are_skipped_without_a_nan() {
        let structure = peptide("AAA");
        let grid = constant(1.0);
        let rules = [CmapRule {
            grid: 0,
            chain: None,
            residue_name: None,
        }];
        let assignment =
            assign(&structure.system, &structure.topology, &rules, &CmapSelection::default())
                .expect("assign");
        assert_eq!(assignment.mapped.len(), 1);
        assert_eq!(assignment.skipped, 2);
        let mut system = structure.system;
        install(&mut system, vec![grid], &assignment);
        let energy = system.energy_evaluator().cmap();
        assert!(energy.is_finite());
        assert_eq!(assignment.mapped[0].sequence, 2);
    }

    #[test]
    fn a_more_specific_residue_name_overrides_the_default_grid() {
        let structure = peptide("AGA");
        let rules = [
            CmapRule {
                grid: 0,
                chain: None,
                residue_name: None,
            },
            CmapRule {
                grid: 1,
                chain: None,
                residue_name: Some("GLY".to_string()),
            },
        ];
        let assignment =
            assign(&structure.system, &structure.topology, &rules, &CmapSelection::default())
                .expect("assign");
        assert_eq!(assignment.mapped.len(), 1);
        assert_eq!(assignment.mapped[0].name.trim(), "GLY");
        assert_eq!(assignment.mapped[0].term.grid, 1);
    }

    #[test]
    fn kcal_samples_use_the_unit_module_factor() {
        let text = "\
units kcal/mol
phi_min_deg -180
phi_step_deg 180
phi_count 2
psi_min_deg -180
psi_step_deg 180
psi_count 2
1 1 1 1
";
        let grid = parse_grid(text).expect("grid");
        let internal = units::from(1.0, "kcal/mol").unwrap();
        assert_relative_eq!(grid.energy(0.0, 0.0), internal, epsilon = 1e-9);
        let ratio = units::from(1.0, "kcal/mol").unwrap() / units::from(1.0, "kJ/mol").unwrap();
        assert_relative_eq!(ratio, 4.184, epsilon = 1e-9);
    }

    #[test]
    fn shipped_example_and_extended_peptide_pass_the_force_check() {
        let structure = peptide("ACDEF");
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../data/advanced/cmap/example.dat");
        let grid = load_grid(&path).expect("example grid");
        let rules = [CmapRule {
            grid: 0,
            chain: None,
            residue_name: None,
        }];
        let assignment =
            assign(&structure.system, &structure.topology, &rules, &CmapSelection::default())
                .expect("assign");
        assert_eq!(assignment.mapped.len(), 3);
        let mut system = structure.system;
        install(&mut system, vec![grid], &assignment);
        let error = max_force_relative_error(&system);
        assert!(error < 1e-4, "relative force error {error}");
        let host = system.energy_evaluator().dihedrals();
        let correction = system.energy_evaluator().cmap();
        assert_relative_eq!(host, correction, epsilon = 1e-12);
    }
}
