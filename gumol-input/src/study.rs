// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Manuscript study manifest.
//!
//! A manifest names every production cell: protein, topology, condition, and
//! velocity seed. Reading it does not open a trajectory and does not run
//! dynamics. Topology and coordinate files are named by the caller. This
//! module does not build an Amber topology and does not add salt.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};

use gumol_core::units;
use toml::value::{Table, Value};

use crate::Error;

/// Physiologic production temperature.
pub const PHYSIOLOGIC_TEMPERATURE_K: f64 = 310.15;
/// Thermal-stress temperature on the unmodified topology.
pub const THERMAL_TEMPERATURE_K: f64 = 330.0;
/// Monovalent salt concentration recorded for the named topology.
pub const SALT_MOL_PER_L: &str = "0.15 mol/L";
/// Velocity seeds listed for a manuscript matrix.
pub const MANUSCRIPT_SEEDS: usize = 5;
/// Seeds a manuscript report may use out of [`MANUSCRIPT_SEEDS`].
pub const MANUSCRIPT_MINIMUM_SEEDS: usize = 3;
const SCREEN_FS: f64 = 20.0e6;
const LEAD_FS: f64 = 100.0e6;
const TIMESTEP_FS: f64 = 2.0;

/// Whether the manifest is the manuscript matrix or a labeled smoke.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StudyRole {
    /// Five or more seeds, the protocol temperatures, and the screen and lead lengths.
    Manuscript,
    /// A short check. Its cells are not manuscript cells.
    Smoke,
}

/// Role of one construct within a protein comparison.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConstructRole {
    /// Canonical comparison background.
    Reference,
    /// Candidate included in the proposed ranking.
    Candidate,
    /// Experimental or computational control, excluded from candidate ranking.
    Control,
    /// Comparator reported separately from candidate ranking.
    Comparator,
}

/// Production condition.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum ConditionKind {
    /// Unmodified topology at [`PHYSIOLOGIC_TEMPERATURE_K`].
    Physiologic,
    /// The same topology at [`THERMAL_TEMPERATURE_K`].
    Thermal,
    /// A second topology with named modifications and published parameters.
    Oxidative,
}

impl ConditionKind {
    /// TOML spelling of this condition.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Physiologic => "physiologic",
            Self::Thermal => "thermal",
            Self::Oxidative => "oxidative",
        }
    }

    fn rank(self) -> u8 {
        match self {
            Self::Physiologic => 0,
            Self::Thermal => 1,
            Self::Oxidative => 2,
        }
    }
}

/// One production cell. A later runner copies these fields into a simulation
/// input. `seed` is `velocities.seed` on a Boltzmann initializer.
#[derive(Clone, Debug, PartialEq)]
pub struct StudyCell {
    /// Protein name from the manifest.
    pub protein: String,
    /// Comparison family, when explicitly recorded in the manifest.
    pub family: Option<String>,
    /// Construct role, when explicitly recorded in the manifest.
    pub construct_role: Option<ConstructRole>,
    /// Construct description from the manifest.
    pub construct: String,
    /// Condition name.
    pub condition: ConditionKind,
    /// Boltzmann velocity seed.
    pub seed: u64,
    /// Thermostat temperature in kelvin.
    pub temperature_k: f64,
    /// Amber prmtop path as written in the manifest.
    pub topology: String,
    /// Amber inpcrd path as written in the manifest.
    pub coordinates: String,
    /// Analysis selection file as written in the manifest.
    pub selections: String,
    /// Bilayer name when the protein is embedded. Absent for a soluble protein.
    pub bilayer: Option<String>,
    /// Named peptide gate required before a bilayer protein trajectory.
    pub prerequisite: Option<String>,
    /// Recorded screen length in femtoseconds.
    pub screen_fs: f64,
    /// Recorded lead length in femtoseconds.
    pub lead_fs: f64,
    /// Manifest role. Smoke cells are not part of the manuscript matrix.
    pub role: StudyRole,
    /// Named side-chain modifications. Empty except for oxidative stress.
    pub modifications: Vec<String>,
    /// Published parameter set for oxidative stress.
    pub parameters: Option<String>,
}

#[derive(Clone, Debug)]
struct ConditionSpec {
    kind: ConditionKind,
    temperature_k: f64,
    topology: String,
    coordinates: String,
    modifications: Vec<String>,
    parameters: Option<String>,
}

#[derive(Clone, Debug)]
struct ProteinSpec {
    name: String,
    family: Option<String>,
    construct_role: Option<ConstructRole>,
    construct: String,
    selections: String,
    bilayer: Option<String>,
    prerequisite: Option<String>,
    conditions: Vec<ConditionSpec>,
}

/// A parsed study manifest.
#[derive(Clone, Debug)]
pub struct Study {
    role: StudyRole,
    seeds: Vec<u64>,
    proteins: Vec<ProteinSpec>,
    manifest_dir: PathBuf,
    screen_fs: f64,
    lead_fs: f64,
}

impl Study {
    /// Manuscript or smoke.
    pub fn role(&self) -> StudyRole {
        self.role
    }

    /// Velocity seeds, in manifest order.
    pub fn seeds(&self) -> &[u64] {
        &self.seeds
    }

    /// Every protein, condition, and seed. Physiologic, then thermal, then
    /// oxidative. This does not run dynamics.
    pub fn cells(&self) -> Vec<StudyCell> {
        let mut cells = Vec::new();
        for protein in &self.proteins {
            let mut conditions = protein.conditions.clone();
            conditions.sort_by_key(|condition| condition.kind.rank());
            for condition in conditions {
                for &seed in &self.seeds {
                    cells.push(StudyCell {
                        protein: protein.name.clone(),
                        family: protein.family.clone(),
                        construct_role: protein.construct_role,
                        construct: protein.construct.clone(),
                        condition: condition.kind,
                        seed,
                        temperature_k: condition.temperature_k,
                        topology: condition.topology.clone(),
                        coordinates: condition.coordinates.clone(),
                        selections: protein.selections.clone(),
                        bilayer: protein.bilayer.clone(),
                        prerequisite: protein.prerequisite.clone(),
                        screen_fs: self.screen_fs,
                        lead_fs: self.lead_fs,
                        role: self.role,
                        modifications: condition.modifications.clone(),
                        parameters: condition.parameters.clone(),
                    });
                }
            }
        }
        cells
    }

    /// Topology and coordinate paths that are not files on disk. A missing
    /// path is recorded, not generated.
    pub fn missing_files(&self) -> Vec<PathBuf> {
        let mut missing = Vec::new();
        let mut seen = BTreeSet::new();
        for protein in &self.proteins {
            for condition in &protein.conditions {
                for name in [&condition.topology, &condition.coordinates] {
                    if seen.insert(name.clone()) {
                        let path = resolve(&self.manifest_dir, name);
                        if !path.is_file() {
                            missing.push(path);
                        }
                    }
                }
            }
        }
        missing
    }
}

/// Read a study manifest. Selection files must exist. Topology files may be
/// absent; [`Study::missing_files`] lists them. No trajectory is created.
pub fn read_study<P: AsRef<Path>>(path: P) -> Result<Study, Error> {
    let path = path.as_ref();
    let mut file = File::open(path).map_err(|err| Error::from((err, path.to_path_buf())))?;
    let mut text = String::new();
    let _ = file
        .read_to_string(&mut text)
        .map_err(|err| Error::from((err, path.to_path_buf())))?;
    let directory = path.parent().ok_or_else(|| Error::from("study manifest has no directory"))?;
    parse_study(&text, directory)
}

fn parse_study(text: &str, directory: &Path) -> Result<Study, Error> {
    let study = parse_definition(text, directory)?;
    for protein in &study.proteins {
        if !resolve(directory, &protein.selections).is_file() {
            return Err(Error::from(format!(
                "protein {} selections file '{}' was not found",
                protein.name, protein.selections
            )));
        }
    }
    Ok(study)
}

/// Expand a manifest from retained bytes. The caller resolves and verifies selected artifacts.
pub fn study_cells_from_str(text: &str) -> Result<Vec<StudyCell>, Error> {
    Ok(parse_definition(text, Path::new("."))?.cells())
}

fn parse_definition(text: &str, directory: &Path) -> Result<Study, Error> {
    let root: Table = toml::from_str(text).map_err(|err| Error::TOML(Box::new(err)))?;
    let study = table(&root, "study")?;
    let role = study_role(required_str(study, "role", "study")?)?;
    let production = table(&root, "production")?;
    check_production(production, role)?;
    let seeds = seeds(production, role)?;
    let (screen_fs, lead_fs) = lengths(production, role)?;
    let proteins = proteins(array(&root, "protein")?)?;
    Ok(Study {
        role,
        seeds,
        proteins,
        manifest_dir: directory.to_path_buf(),
        screen_fs,
        lead_fs,
    })
}

fn check_production(production: &Table, role: StudyRole) -> Result<(), Error> {
    expect_str(production, "ensemble", "NVT")?;
    expect_str(production, "constraints", "hydrogen-bonds")?;
    expect_str(production, "thermostat", "CSVR")?;
    expect_str(production, "barostat", "none")?;
    expect_str(production, "salt", SALT_MOL_PER_L)?;
    let timestep = units::from_str(required_str(production, "timestep", "production")?)?;
    if !near(timestep, TIMESTEP_FS) {
        return Err(Error::from(
            "production timestep must be 2 fs; Berendsen coupling is equilibration only",
        ));
    }
    if role == StudyRole::Manuscript {
        let minimum = required_usize(production, "manuscript_minimum_seeds", "production")?;
        if minimum != MANUSCRIPT_MINIMUM_SEEDS {
            return Err(Error::from(
                "manuscript_minimum_seeds must be 3; the matrix still lists at least 5 seeds",
            ));
        }
    }
    Ok(())
}

fn seeds(production: &Table, role: StudyRole) -> Result<Vec<u64>, Error> {
    let values = array(production, "seeds")?;
    let mut seeds = Vec::with_capacity(values.len());
    let mut used = BTreeSet::new();
    for value in values {
        let draw = value
            .as_integer()
            .ok_or_else(|| Error::from("'seeds' entries must be non-negative integers"))?;
        if draw < 0 {
            return Err(Error::from("'seeds' entries must be non-negative integers"));
        }
        let draw = draw as u64;
        if !used.insert(draw) {
            return Err(Error::from(format!("duplicate velocity seed {draw}")));
        }
        seeds.push(draw);
    }
    if seeds.is_empty() {
        return Err(Error::from("a study lists at least one velocity seed"));
    }
    if role == StudyRole::Manuscript && seeds.len() < MANUSCRIPT_SEEDS {
        return Err(Error::from(
            "a manuscript matrix lists at least 5 velocity seeds; a report may use 3 of them",
        ));
    }
    Ok(seeds)
}

fn lengths(production: &Table, role: StudyRole) -> Result<(f64, f64), Error> {
    let screen = units::from_str(required_str(production, "screen", "production")?)?;
    let lead = units::from_str(required_str(production, "lead", "production")?)?;
    if role == StudyRole::Manuscript && (!near(screen, SCREEN_FS) || !near(lead, LEAD_FS)) {
        return Err(Error::from(
            "manuscript screen is 20 ns and lead is 100 ns per seed; reading the manifest does not run them",
        ));
    }
    if screen <= 0.0 || lead <= 0.0 {
        return Err(Error::from("screen and lead lengths must be positive"));
    }
    Ok((screen, lead))
}

fn proteins(values: &[Value]) -> Result<Vec<ProteinSpec>, Error> {
    if values.is_empty() {
        return Err(Error::from("a study lists at least one protein"));
    }
    let mut proteins = Vec::with_capacity(values.len());
    let mut names = BTreeSet::new();
    for value in values {
        let table = value
            .as_table()
            .ok_or_else(|| Error::from("'protein' entries must be tables"))?;
        let protein = protein(table)?;
        if !names.insert(protein.name.clone()) {
            return Err(Error::from(format!("duplicate protein '{}'", protein.name)));
        }
        proteins.push(protein);
    }
    Ok(proteins)
}

fn protein(table: &Table) -> Result<ProteinSpec, Error> {
    let name = required_str(table, "name", "protein")?.to_string();
    let context = format!("protein {name}");
    let family = optional_str(table, "family")?;
    let role = optional_str(table, "construct_role")?;
    let construct_role = match (family.as_deref(), role.as_deref()) {
        (None, None) => None,
        (Some(family), Some(role)) if !family.trim().is_empty() => Some(match role {
            "reference" => ConstructRole::Reference,
            "candidate" => ConstructRole::Candidate,
            "control" => ConstructRole::Control,
            "comparator" => ConstructRole::Comparator,
            _ => {
                return Err(Error::from(format!(
                    "{context} has an unknown construct_role '{role}'"
                )))
            }
        }),
        _ => {
            return Err(Error::from(format!(
                "{context} must give a nonempty family and construct_role together"
            )))
        }
    };
    let construct = required_str(table, "construct", &context)?;
    if construct.trim().is_empty() {
        return Err(Error::from(format!("{context} construct is empty")));
    }
    let topology = required_str(table, "topology", &context)?.to_string();
    let coordinates = required_str(table, "coordinates", &context)?.to_string();
    let selections = required_str(table, "selections", &context)?;
    let bilayer = optional_str(table, "bilayer")?;
    let prerequisite = optional_str(table, "prerequisite")?;
    if bilayer.is_some() && prerequisite.is_none() {
        return Err(Error::from(format!(
            "{context} names the peptide gate that passes before its bilayer trajectory"
        )));
    }
    let conditions = conditions(array(table, "condition")?, &name, &topology, &coordinates)?;
    Ok(ProteinSpec {
        name,
        family,
        construct_role,
        construct: construct.to_string(),
        selections: selections.to_string(),
        bilayer,
        prerequisite,
        conditions,
    })
}

fn conditions(
    values: &[Value],
    protein: &str,
    topology: &str,
    coordinates: &str,
) -> Result<Vec<ConditionSpec>, Error> {
    if values.is_empty() {
        return Err(Error::from(format!("protein {protein} lists no conditions")));
    }
    let mut conditions = Vec::with_capacity(values.len());
    let mut seen = BTreeSet::new();
    for value in values {
        let table = value
            .as_table()
            .ok_or_else(|| Error::from(format!("protein {protein} conditions must be tables")))?;
        let condition = condition(table, protein, topology, coordinates)?;
        if !seen.insert(condition.kind) {
            return Err(Error::from(format!(
                "protein {protein} repeats condition {}",
                condition.kind.as_str()
            )));
        }
        conditions.push(condition);
    }
    if !seen.contains(&ConditionKind::Physiologic) || !seen.contains(&ConditionKind::Thermal) {
        return Err(Error::from(format!(
            "protein {protein} needs physiologic and thermal conditions on the same topology"
        )));
    }
    Ok(conditions)
}

fn condition(
    table: &Table,
    protein: &str,
    topology: &str,
    coordinates: &str,
) -> Result<ConditionSpec, Error> {
    let context = format!("protein {protein}");
    let kind = condition_kind(required_str(table, "kind", &context)?)?;
    let temperature_k = units::from_str(required_str(table, "temperature", &context)?)?;
    let override_topology = optional_str(table, "topology")?;
    let override_coordinates = optional_str(table, "coordinates")?;
    let modifications = string_list(table, "modifications")?;
    let parameters = optional_str(table, "parameters")?;
    match kind {
        ConditionKind::Physiologic => {
            expect_temperature(temperature_k, PHYSIOLOGIC_TEMPERATURE_K, protein, kind)?;
            same_files(
                protein,
                kind,
                topology,
                coordinates,
                override_topology.as_deref(),
                override_coordinates.as_deref(),
            )?;
            reject_modifications(protein, kind, &modifications, parameters.as_deref())?;
        }
        ConditionKind::Thermal => {
            expect_temperature(temperature_k, THERMAL_TEMPERATURE_K, protein, kind)?;
            same_files(
                protein,
                kind,
                topology,
                coordinates,
                override_topology.as_deref(),
                override_coordinates.as_deref(),
            )?;
            reject_modifications(protein, kind, &modifications, parameters.as_deref())?;
        }
        ConditionKind::Oxidative => {
            expect_temperature(temperature_k, PHYSIOLOGIC_TEMPERATURE_K, protein, kind)?;
            oxidative(
                protein,
                topology,
                coordinates,
                override_topology.as_deref(),
                override_coordinates.as_deref(),
                &modifications,
                parameters.as_deref(),
            )?;
        }
    }
    Ok(ConditionSpec {
        kind,
        temperature_k,
        topology: override_topology.unwrap_or_else(|| topology.to_string()),
        coordinates: override_coordinates.unwrap_or_else(|| coordinates.to_string()),
        modifications,
        parameters,
    })
}

fn oxidative(
    protein: &str,
    topology: &str,
    coordinates: &str,
    override_topology: Option<&str>,
    override_coordinates: Option<&str>,
    modifications: &[String],
    parameters: Option<&str>,
) -> Result<(), Error> {
    let Some(oxidized) = override_topology else {
        return Err(Error::from(format!(
            "protein {protein} oxidative stress is a second topology, not a change to the unmodified file"
        )));
    };
    if oxidized == topology {
        return Err(Error::from(format!(
            "protein {protein} oxidative topology must differ from the unmodified topology"
        )));
    }
    let Some(oxidized_coordinates) = override_coordinates else {
        return Err(Error::from(format!(
            "protein {protein} oxidative stress names its own coordinates"
        )));
    };
    if oxidized_coordinates == coordinates {
        return Err(Error::from(format!(
            "protein {protein} oxidative coordinates must differ from the unmodified coordinates"
        )));
    }
    if modifications.is_empty() {
        return Err(Error::from(format!(
            "protein {protein} oxidative stress names its side-chain modifications"
        )));
    }
    if parameters.map_or("", str::trim).is_empty() {
        return Err(Error::from(format!(
            "protein {protein} oxidative stress names the published parameter set"
        )));
    }
    Ok(())
}

fn same_files(
    protein: &str,
    kind: ConditionKind,
    topology: &str,
    coordinates: &str,
    override_topology: Option<&str>,
    override_coordinates: Option<&str>,
) -> Result<(), Error> {
    if override_topology.is_some_and(|path| path != topology)
        || override_coordinates.is_some_and(|path| path != coordinates)
    {
        return Err(Error::from(format!(
            "protein {protein} {} uses the unmodified topology and coordinates",
            kind.as_str()
        )));
    }
    Ok(())
}

fn reject_modifications(
    protein: &str,
    kind: ConditionKind,
    modifications: &[String],
    parameters: Option<&str>,
) -> Result<(), Error> {
    if !modifications.is_empty() || parameters.is_some() {
        return Err(Error::from(format!(
            "protein {protein} {} keeps the unmodified topology; modifications belong on oxidative",
            kind.as_str()
        )));
    }
    Ok(())
}

fn expect_temperature(
    value: f64,
    expected: f64,
    protein: &str,
    kind: ConditionKind,
) -> Result<(), Error> {
    if near(value, expected) {
        Ok(())
    } else {
        Err(Error::from(format!(
            "protein {protein} {} temperature must be {expected} K",
            kind.as_str()
        )))
    }
}

fn condition_kind(text: &str) -> Result<ConditionKind, Error> {
    match text {
        "physiologic" => Ok(ConditionKind::Physiologic),
        "thermal" => Ok(ConditionKind::Thermal),
        "oxidative" => Ok(ConditionKind::Oxidative),
        "water" | "water-only" => Err(Error::from(
            "water-only is not a study condition; a membrane protein stays in its bilayer",
        )),
        other => Err(Error::from(format!(
            "unknown condition '{other}'; use physiologic, thermal, or oxidative"
        ))),
    }
}

fn study_role(text: &str) -> Result<StudyRole, Error> {
    match text {
        "manuscript" => Ok(StudyRole::Manuscript),
        "smoke" => Ok(StudyRole::Smoke),
        other => Err(Error::from(format!("unknown study role '{other}'; use manuscript or smoke"))),
    }
}

fn expect_str(table: &Table, key: &str, expected: &str) -> Result<(), Error> {
    let value = required_str(table, key, "production")?;
    if value == expected {
        Ok(())
    } else {
        Err(Error::from(format!("production {key} must be '{expected}', got '{value}'")))
    }
}

fn string_list(table: &Table, key: &str) -> Result<Vec<String>, Error> {
    let Some(value) = table.get(key) else {
        return Ok(Vec::new());
    };
    let values = value
        .as_array()
        .ok_or_else(|| Error::from(format!("'{key}' must be an array of strings")))?;
    let mut names = Vec::with_capacity(values.len());
    for value in values {
        let name = value
            .as_str()
            .ok_or_else(|| Error::from(format!("'{key}' must be an array of strings")))?;
        if name.trim().is_empty() {
            return Err(Error::from(format!("'{key}' entries must be non-empty")));
        }
        names.push(name.to_string());
    }
    Ok(names)
}

fn optional_str(table: &Table, key: &str) -> Result<Option<String>, Error> {
    let Some(value) = table.get(key) else {
        return Ok(None);
    };
    let text = value.as_str().ok_or_else(|| Error::from(format!("'{key}' must be a string")))?;
    if text.trim().is_empty() {
        return Err(Error::from(format!("'{key}' must be non-empty when present")));
    }
    Ok(Some(text.to_string()))
}

fn required_str<'a>(table: &'a Table, key: &str, context: &str) -> Result<&'a str, Error> {
    let value = table
        .get(key)
        .ok_or_else(|| Error::from(format!("missing '{key}' in {context}")))?;
    value
        .as_str()
        .ok_or_else(|| Error::from(format!("'{key}' must be a string in {context}")))
}

fn required_usize(table: &Table, key: &str, context: &str) -> Result<usize, Error> {
    let value = table
        .get(key)
        .ok_or_else(|| Error::from(format!("missing '{key}' in {context}")))?;
    let value = value
        .as_integer()
        .ok_or_else(|| Error::from(format!("'{key}' must be an integer in {context}")))?;
    if value < 0 {
        return Err(Error::from(format!("'{key}' must be non-negative")));
    }
    Ok(value as usize)
}

fn table<'a>(root: &'a Table, key: &str) -> Result<&'a Table, Error> {
    root.get(key)
        .ok_or_else(|| Error::from(format!("missing '{key}' table")))?
        .as_table()
        .ok_or_else(|| Error::from(format!("'{key}' must be a table")))
}

fn array<'a>(root: &'a Table, key: &str) -> Result<&'a [Value], Error> {
    root.get(key)
        .ok_or_else(|| Error::from(format!("missing '{key}'")))?
        .as_array()
        .map(Vec::as_slice)
        .ok_or_else(|| Error::from(format!("'{key}' must be an array")))
}

fn resolve(directory: &Path, name: &str) -> PathBuf {
    let path = PathBuf::from(name);
    if path.is_absolute() {
        path
    } else {
        directory.join(path)
    }
}

fn near(left: f64, right: f64) -> bool {
    (left - right).abs() < 1e-9
}

#[cfg(test)]
mod tests {
    use super::*;

    fn examples_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../examples")
    }

    fn base(extra: &str) -> String {
        format!(
            r#"
[study]
name = "next"
role = "manuscript"

[production]
ensemble = "NVT"
timestep = "2 fs"
constraints = "hydrogen-bonds"
thermostat = "CSVR"
barostat = "none"
salt = "0.15 mol/L"
seeds = [1, 2, 3, 4, 5]
manuscript_minimum_seeds = 3
screen = "20 ns"
lead = "100 ns"

[[protein]]
name = "next"
construct = "a later construct, named here"
topology = "next.prmtop"
coordinates = "next.inpcrd"
selections = "analysis_selections.toml"
{extra}
"#
        )
    }

    fn physiologic_and_thermal() -> &'static str {
        r#"
[[protein.condition]]
kind = "physiologic"
temperature = "310.15 K"

[[protein.condition]]
kind = "thermal"
temperature = "330.00 K"
"#
    }

    fn parse(text: &str) -> Result<Study, Error> {
        parse_study(text, &examples_dir())
    }

    #[test]
    fn manuscript_matrix_names_sod3_and_cxcr4_without_opening_topologies() {
        let path = examples_dir().join("study_manifest.toml");
        let study = read_study(&path).expect("manifest");
        assert_eq!(study.role(), StudyRole::Manuscript);
        assert_eq!(study.seeds(), &[1, 2, 3, 4, 5]);
        let cells = study.cells();
        assert_eq!(cells.len(), 20);
        assert!(cells.iter().all(|cell| cell.family.is_none() && cell.construct_role.is_none()));
        assert!(cells.iter().all(|cell| cell.role == StudyRole::Manuscript));
        assert!(cells.iter().all(|cell| near(cell.screen_fs, SCREEN_FS)));
        assert!(cells.iter().all(|cell| near(cell.lead_fs, LEAD_FS)));
        let sod3: Vec<_> = cells.iter().filter(|cell| cell.protein == "SOD3").collect();
        assert_eq!(sod3.len(), 10);
        assert!(sod3.iter().all(|cell| cell.construct.contains("38-205")));
        assert!(sod3.iter().all(|cell| cell.bilayer.is_none()));
        assert!(sod3.iter().any(|cell| {
            cell.condition == ConditionKind::Physiologic && near(cell.temperature_k, 310.15)
        }));
        assert!(sod3.iter().any(|cell| {
            cell.condition == ConditionKind::Thermal
                && near(cell.temperature_k, 330.0)
                && cell.topology == "sod3.prmtop"
        }));
        let cxcr4: Vec<_> = cells.iter().filter(|cell| cell.protein == "CXCR4").collect();
        assert_eq!(cxcr4.len(), 10);
        assert!(cxcr4.iter().all(|cell| cell.bilayer.as_deref() == Some("POPC")));
        assert!(cxcr4.iter().all(|cell| cell.prerequisite.as_deref() == Some("WALP23")));
        assert!(cxcr4.iter().all(|cell| cell.construct.contains("230-319")));
        assert!(cxcr4.iter().all(|cell| cell.topology == "cxcr4_popc.prmtop"));
        assert!(cells.iter().all(|cell| cell.condition != ConditionKind::Oxidative));
        let text = std::fs::read_to_string(path).expect("text");
        for phrase in [
            "38-205",
            "1002-1161",
            "2-229",
            "230-319",
            "water-only",
            "0.15 mol/L",
            "310.15 K",
            "330.00 K",
            "WALP23",
        ] {
            assert!(text.contains(phrase), "{phrase}");
        }
        let missing = study.missing_files();
        assert!(missing.iter().any(|path| path.ends_with("sod3.prmtop")));
        assert!(missing.iter().any(|path| path.ends_with("cxcr4_popc.prmtop")));
    }

    #[test]
    fn draft_panel_expands_roles_and_conditions_without_running() {
        let study = read_study(examples_dir().join("study_panel_draft.toml")).unwrap();
        let cells = study.cells();
        assert_eq!(cells.len(), 80);
        for (name, role) in [
            ("SOD3_reference", ConstructRole::Reference),
            ("SOD3_C195S", ConstructRole::Candidate),
            ("SOD3_R213G", ConstructRole::Candidate),
            ("SOD3_N180A_R186A", ConstructRole::Control),
            ("CXCR4_reference", ConstructRole::Reference),
            ("CXCR4_R334X", ConstructRole::Candidate),
            ("CXCR4_E343K", ConstructRole::Candidate),
            ("CXCR4_E343D", ConstructRole::Comparator),
        ] {
            assert_eq!(
                cells
                    .iter()
                    .filter(|cell| cell.protein == name && cell.construct_role == Some(role))
                    .count(),
                10
            );
        }
        for family in ["SOD3", "CXCR4"] {
            let family_cells: Vec<_> =
                cells.iter().filter(|cell| cell.family.as_deref() == Some(family)).collect();
            assert_eq!(family_cells.len(), 40);
            assert_eq!(
                family_cells
                    .iter()
                    .filter(|cell| cell.construct_role == Some(ConstructRole::Reference))
                    .count(),
                10
            );
            assert_eq!(
                family_cells
                    .iter()
                    .filter(|cell| cell.condition == ConditionKind::Physiologic)
                    .count(),
                20
            );
            assert_eq!(
                family_cells
                    .iter()
                    .filter(|cell| cell.condition == ConditionKind::Thermal)
                    .count(),
                20
            );
        }
        assert_eq!(
            cells
                .iter()
                .filter(|cell| cell.construct_role == Some(ConstructRole::Control))
                .count(),
            10
        );
        assert_eq!(
            cells
                .iter()
                .filter(|cell| cell.construct_role == Some(ConstructRole::Comparator))
                .count(),
            10
        );
        assert!(cells.iter().all(|cell| cell.topology.starts_with("draft-unprepared/")));
    }

    #[test]
    fn construct_family_and_role_must_be_explicit_and_valid_together() {
        for invalid in [
            "family = 'SOD3'",
            "construct_role = 'candidate'",
            "family = ''\nconstruct_role = 'candidate'",
            "family = 'SOD3'\nconstruct_role = 'winner'",
        ] {
            assert!(
                parse(&format!("{}{}", base(invalid), physiologic_and_thermal())).is_err(),
                "{invalid}"
            );
        }
        let study = parse(&format!(
            "{}{}",
            base("family = 'SOD3'\nconstruct_role = 'control'"),
            physiologic_and_thermal()
        ))
        .unwrap();
        assert!(study.cells().iter().all(|cell| cell.family.as_deref() == Some("SOD3")
            && cell.construct_role == Some(ConstructRole::Control)));
    }

    #[test]
    fn a_later_protein_uses_the_same_matrix() {
        let study = parse(&format!("{}{}", base(""), physiologic_and_thermal())).expect("next");
        assert_eq!(study.cells().len(), 10);
        assert!(study.cells().iter().all(|cell| cell.protein == "next"));
    }

    #[test]
    fn water_only_is_rejected() {
        let text = format!(
            "{}{}",
            base("bilayer = \"POPC\"\nprerequisite = \"WALP23\"\n"),
            r#"
[[protein.condition]]
kind = "water-only"
temperature = "310.15 K"
[[protein.condition]]
kind = "thermal"
temperature = "330.00 K"
"#
        );
        let error = parse(&text).expect_err("water-only");
        assert!(error.to_string().contains("water-only"), "{error}");
    }

    #[test]
    fn a_bilayer_protein_names_its_peptide_gate() {
        let text = format!("{}{}", base("bilayer = \"POPC\"\n"), physiologic_and_thermal());
        let error = parse(&text).expect_err("gate");
        assert!(error.to_string().contains("peptide gate"), "{error}");
    }

    #[test]
    fn thermal_stress_stays_on_the_unmodified_topology() {
        let text = format!(
            "{}{}",
            base(""),
            r#"
[[protein.condition]]
kind = "physiologic"
temperature = "310.15 K"
[[protein.condition]]
kind = "thermal"
temperature = "330.00 K"
topology = "other.prmtop"
"#
        );
        let error = parse(&text).expect_err("thermal topology");
        assert!(error.to_string().contains("unmodified"), "{error}");
    }

    #[test]
    fn oxidative_stress_is_a_second_topology() {
        let bad = format!(
            "{}{}",
            base(""),
            r#"
[[protein.condition]]
kind = "physiologic"
temperature = "310.15 K"
[[protein.condition]]
kind = "thermal"
temperature = "330.00 K"
[[protein.condition]]
kind = "oxidative"
temperature = "310.15 K"
modifications = ["a named side chain"]
parameters = "a published set"
"#
        );
        let error = parse(&bad).expect_err("missing topology");
        assert!(error.to_string().contains("second topology"), "{error}");

        let good = format!(
            "{}{}",
            base(""),
            r#"
[[protein.condition]]
kind = "physiologic"
temperature = "310.15 K"
[[protein.condition]]
kind = "thermal"
temperature = "330.00 K"
[[protein.condition]]
kind = "oxidative"
temperature = "310.15 K"
topology = "next_oxidized.prmtop"
coordinates = "next_oxidized.inpcrd"
modifications = ["a named side chain"]
parameters = "a published set"
"#
        );
        let study = parse(&good).expect("oxidative");
        let oxidative: Vec<_> = study
            .cells()
            .into_iter()
            .filter(|cell| cell.condition == ConditionKind::Oxidative)
            .collect();
        assert_eq!(oxidative.len(), 5);
        assert!(oxidative.iter().all(|cell| cell.topology == "next_oxidized.prmtop"));
    }

    #[test]
    fn three_seeds_are_the_report_floor_not_the_matrix() {
        let text = base("").replace("seeds = [1, 2, 3, 4, 5]", "seeds = [1, 2, 3]")
            + physiologic_and_thermal();
        let error = parse(&text).expect_err("three seeds");
        assert!(error.to_string().contains("at least 5"), "{error}");
    }

    #[test]
    fn smoke_is_labeled_and_is_not_a_manuscript_cell() {
        let text = base("")
            .replace("role = \"manuscript\"", "role = \"smoke\"")
            .replace("seeds = [1, 2, 3, 4, 5]", "seeds = [1]")
            .replace("screen = \"20 ns\"", "screen = \"20 fs\"")
            .replace("lead = \"100 ns\"", "lead = \"20 fs\"")
            + physiologic_and_thermal();
        let study = parse(&text).expect("smoke");
        assert_eq!(study.role(), StudyRole::Smoke);
        assert_eq!(study.cells().len(), 2);
        assert!(study.cells().iter().all(|cell| cell.role == StudyRole::Smoke));
    }
}
