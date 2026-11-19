// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Reference-checked absorbed dose from a pinned stopping-power table.
//!
//! The legacy [`SpaceRadiationEnvironment::estimated_dose_rate_gy_per_day`]
//! estimator is unchanged. This module is the second calculator.

use std::fs;
use std::path::{Path, PathBuf};

use sha2::{Digest, Sha256};

use crate::radiation::environment_from_preset;

const FAMILY: &str = "advanced-radiation";
const SECONDS_PER_DAY: f64 = 86_400.0;
/// 1 MeV/g = 1.602176634e-10 Gy.
const MEV_PER_G_TO_GY: f64 = 1.602_176_634e-10;
/// (MeV/cm) → keV/µm.
const MEV_PER_CM_TO_KEV_PER_UM: f64 = 0.1;

/// Why a dose report carries the assurance label it does.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Assurance {
    /// Built-in table hash matches `tables.lock.toml`.
    ReferenceChecked,
    /// The caller supplied `--table` or a spectrum outside the locked set.
    UserTable,
    /// The legacy estimator was requested on purpose.
    Exploratory,
}

impl Assurance {
    fn as_str(self) -> &'static str {
        match self {
            Assurance::ReferenceChecked => "reference-checked",
            Assurance::UserTable => "user-table",
            Assurance::Exploratory => "exploratory",
        }
    }
}

/// A dose calculation that could not be completed.
#[derive(Debug)]
pub enum DoseFailure {
    /// The spectrum, material, or quadrature is not usable.
    Input(String),
    /// A built-in table does not match its lock.
    Lock(String),
    /// A requested file could not be written.
    Execution(String),
}

impl DoseFailure {
    /// Process exit code for this failure.
    pub fn exit_code(&self) -> u8 {
        match self {
            DoseFailure::Input(_) => 3,
            DoseFailure::Lock(_) | DoseFailure::Execution(_) => 4,
        }
    }

    /// JSON `phase` for this failure.
    pub fn phase(&self) -> &'static str {
        match self {
            DoseFailure::Input(_) => "input",
            DoseFailure::Lock(_) | DoseFailure::Execution(_) => "execution",
        }
    }
}

impl std::fmt::Display for DoseFailure {
    fn fmt(&self, fmt: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DoseFailure::Input(message)
            | DoseFailure::Lock(message)
            | DoseFailure::Execution(message) => write!(fmt, "{message}"),
        }
    }
}

/// Opt-in `[dosimetry]` block. It does not replace `[radiation]`.
#[derive(Clone, Debug)]
pub struct DosimetryTomlSettings {
    /// Spectrum TOML. Required unless `exploratory` is set.
    pub spectrum: Option<PathBuf>,
    /// Material name. Only `water` selects a locked table.
    pub material: String,
    /// Replacement stopping-power table.
    pub table: Option<PathBuf>,
    /// Log-spaced quadrature points.
    pub quadrature: usize,
    /// Include the ICRP 60 quality factor.
    pub equivalent: bool,
    /// Preset name for `--estimator exploratory`.
    pub preset: Option<String>,
    /// Use the legacy estimator.
    pub exploratory: bool,
}

/// Numbers and provenance for one dose calculation.
#[derive(Clone, Debug)]
pub struct DoseReport {
    /// How the inputs were identified.
    pub assurance: Assurance,
    /// Version string from the shipped lock, when it can be read.
    pub table_set_version: String,
    /// sha256 of the stopping-power bytes actually used.
    pub table_sha256: Option<String>,
    /// Particle named by the spectrum, or the preset particle mix.
    pub particle: String,
    /// Material the table describes.
    pub material: String,
    /// Density used to turn mass stopping power into LET.
    pub density_g_per_cm3: f64,
    /// Quadrature points. `None` on a validate-only or exploratory report.
    pub quadrature_points: Option<usize>,
    /// Absorbed dose rate. `None` while validating.
    pub absorbed_dose_rate_gy_per_s: Option<f64>,
    /// Absorbed dose rate per day. `None` while validating.
    pub absorbed_dose_rate_gy_per_day: Option<f64>,
    /// Equivalent dose rate. `None` unless equivalent dose was requested and computed.
    pub equivalent_dose_rate_sv_per_day: Option<f64>,
    /// sha256 of the spectrum file.
    pub spectrum_sha256: Option<String>,
    /// Relative difference between N and 2N quadrature.
    pub integral_relative_remainder: Option<f64>,
    /// Citations copied from the lock or the table header.
    pub citations: Vec<String>,
    /// sha256 of `--attestation`, when that flag was passed.
    pub attestation_sha256: Option<String>,
    /// Path recorded with the attestation hash.
    pub attestation_path: Option<String>,
}

impl DoseReport {
    /// Assurance label written into JSON.
    pub fn assurance_name(&self) -> &'static str {
        self.assurance.as_str()
    }
}

/// What `gumol dose compute` asked for.
#[derive(Clone, Debug)]
pub struct DoseQuery {
    /// Spectrum file.
    pub spectrum: Option<PathBuf>,
    /// Material. Ignored by the exploratory estimator.
    pub material: Option<String>,
    /// User stopping-power table.
    pub user_table: Option<PathBuf>,
    /// Quadrature points.
    pub quadrature: usize,
    /// Include \(Q(L)\).
    pub equivalent: bool,
    /// Legacy preset name.
    pub preset: Option<String>,
    /// Call the legacy estimator.
    pub exploratory: bool,
    /// File whose hash is recorded and not verified.
    pub attestation: Option<PathBuf>,
    /// Parse and hash, but do not integrate.
    pub validate_only: bool,
}

/// Result of `gumol dose compare`.
#[derive(Clone, Debug)]
pub struct CompareReport {
    /// Fixtures whose relative error exceeded the fixture tolerance.
    pub failures: usize,
    /// Largest relative error among the fixtures.
    pub max_relative_error: f64,
}

struct StoppingTable {
    energies: Vec<f64>,
    stopping: Vec<f64>,
    density: f64,
    sha256: String,
    citations: Vec<String>,
}

struct Spectrum {
    particle: String,
    sha256: String,
    kind: SpectrumKind,
}

enum SpectrumKind {
    PowerLaw {
        amplitude: f64,
        index: f64,
        e_min: f64,
        e_max: f64,
    },
    Points {
        points: Vec<SpectrumPoint>,
    },
}

struct SpectrumPoint {
    energy: f64,
    fluence: f64,
    width: f64,
}

struct LockFile {
    table_set_version: String,
    tables: Vec<LockedTable>,
}

struct LockedTable {
    file: String,
    particle: String,
    material: String,
    citation: String,
    sha256: String,
}

/// Directory that holds `tables.lock.toml`. `GUMOL_DOSE_DIR` overrides it.
pub fn dose_data_dir() -> PathBuf {
    if let Ok(dir) = std::env::var("GUMOL_DOSE_DIR") {
        if !dir.is_empty() {
            return PathBuf::from(dir);
        }
    }
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../data/advanced/dose")
}

/// ICRP Publication 60 quality factor \(Q(L)\), with \(L\) in keV/µm.
pub fn quality_factor(let_kev_per_um: f64) -> f64 {
    if let_kev_per_um < 10.0 {
        1.0
    } else if let_kev_per_um <= 100.0 {
        0.32 * let_kev_per_um - 2.2
    } else {
        300.0 / let_kev_per_um.sqrt()
    }
}

/// Run one dose query.
pub fn compute(query: &DoseQuery) -> Result<DoseReport, DoseFailure> {
    if query.quadrature < 20 {
        return Err(DoseFailure::Input("quadrature N must be at least 20".into()));
    }
    let attestation = attestation(query.attestation.as_deref())?;
    if query.exploratory {
        return exploratory_report(query, attestation);
    }
    let material = query.material.as_deref().unwrap_or("");
    if material != "water" {
        return Err(DoseFailure::Input("only material 'water' is available in this phase".into()));
    }
    let spectrum_path = query.spectrum.as_deref().ok_or_else(|| {
        DoseFailure::Input(
            "dose compute requires --spectrum, or --estimator exploratory with --preset".into(),
        )
    })?;
    let spectrum = load_spectrum(spectrum_path)?;
    let (table, assurance, version) = if let Some(path) = &query.user_table {
        let table = load_user_table(path)?;
        let version =
            read_lock().map_or_else(|_| "unverified".into(), |lock| lock.table_set_version);
        (table, Assurance::UserTable, version)
    } else {
        let (table, version) = load_builtin(&spectrum.particle, material)?;
        (table, Assurance::ReferenceChecked, version)
    };
    check_window(&spectrum, &table)?;

    let (absorbed_s, absorbed_day, equivalent_day, remainder) = if query.validate_only {
        (None, None, None, None)
    } else {
        let absorbed = integrate(&spectrum, &table, query.quadrature, false);
        let absorbed_day = absorbed * SECONDS_PER_DAY;
        let equivalent = if query.equivalent {
            Some(integrate(&spectrum, &table, query.quadrature, true) * SECONDS_PER_DAY)
        } else {
            None
        };
        let doubled = integrate(&spectrum, &table, query.quadrature * 2, false);
        let remainder = (absorbed - doubled).abs() / doubled.abs().max(1e-30);
        (Some(absorbed), Some(absorbed_day), equivalent, Some(remainder))
    };

    Ok(DoseReport {
        assurance,
        table_set_version: version,
        table_sha256: Some(table.sha256),
        particle: spectrum.particle,
        material: material.to_string(),
        density_g_per_cm3: table.density,
        quadrature_points: if query.validate_only {
            None
        } else {
            Some(query.quadrature)
        },
        absorbed_dose_rate_gy_per_s: absorbed_s,
        absorbed_dose_rate_gy_per_day: absorbed_day,
        equivalent_dose_rate_sv_per_day: equivalent_day,
        spectrum_sha256: Some(spectrum.sha256),
        integral_relative_remainder: remainder,
        citations: table.citations,
        attestation_sha256: attestation.as_ref().map(|item| item.0.clone()),
        attestation_path: attestation.map(|item| item.1),
    })
}

/// Evaluate a simulation `[dosimetry]` block, including the integral.
pub fn evaluate_settings(settings: &DosimetryTomlSettings) -> Result<DoseReport, DoseFailure> {
    compute(&DoseQuery {
        spectrum: settings.spectrum.clone(),
        material: Some(settings.material.clone()),
        user_table: settings.table.clone(),
        quadrature: settings.quadrature,
        equivalent: settings.equivalent,
        preset: settings.preset.clone(),
        exploratory: settings.exploratory,
        attestation: None,
        validate_only: false,
    })
}

/// Run the shipped comparison fixtures against the locked table.
pub fn compare_fixtures() -> Result<CompareReport, DoseFailure> {
    let path = dose_data_dir().join("fixtures.toml");
    let text = fs::read_to_string(&path).map_err(|err| {
        DoseFailure::Lock(format!("cannot read comparison fixtures {}: {err}", path.display()))
    })?;
    let parsed: toml::Value = toml::from_str(&text).map_err(|err| {
        DoseFailure::Lock(format!("comparison fixtures are not valid TOML: {err}"))
    })?;
    let fixtures = parsed
        .get("fixtures")
        .and_then(toml::Value::as_array)
        .ok_or_else(|| DoseFailure::Lock("comparison fixtures need a [[fixtures]] array".into()))?;
    let mut failures = 0usize;
    let mut max_relative_error = 0.0_f64;
    for fixture in fixtures {
        let name = fixture.get("name").and_then(toml::Value::as_str).unwrap_or("fixture");
        let spectrum = fixture
            .get("spectrum")
            .and_then(toml::Value::as_str)
            .ok_or_else(|| DoseFailure::Lock(format!("fixture {name} has no spectrum")))?;
        let expected = fixture
            .get("expected_absorbed_gy_per_s")
            .and_then(toml::Value::as_float)
            .ok_or_else(|| DoseFailure::Lock(format!("fixture {name} has no expected dose")))?;
        let tolerance = fixture
            .get("relative_tolerance")
            .and_then(toml::Value::as_float)
            .ok_or_else(|| DoseFailure::Lock(format!("fixture {name} has no tolerance")))?;
        let report = compute(&DoseQuery {
            spectrum: Some(dose_data_dir().join(spectrum)),
            material: Some("water".into()),
            user_table: None,
            quadrature: 200,
            equivalent: false,
            preset: None,
            exploratory: false,
            attestation: None,
            validate_only: false,
        })?;
        let got = report.absorbed_dose_rate_gy_per_s.unwrap_or(0.0);
        let relative = (got - expected).abs() / expected.abs().max(1e-30);
        max_relative_error = max_relative_error.max(relative);
        if relative > tolerance {
            failures += 1;
        }
    }
    Ok(CompareReport {
        failures,
        max_relative_error,
    })
}

/// Stdout object for `dose-compute`.
pub fn compute_json(input: &str, report: &DoseReport, elapsed_ms: u128) -> String {
    format!(
        "{{\"schema_version\":1,\"family\":{},\"status\":\"ok\",\"operation\":\"dose-compute\",\"input\":{},\"assurance\":{},\"table_set_version\":{},\"table_sha256\":{},\"particle\":{},\"material\":{},\"density_g_per_cm3\":{},\"quadrature_points\":{},\"absorbed_dose_rate_gy_per_s\":{},\"absorbed_dose_rate_gy_per_day\":{},\"equivalent_dose_rate_sv_per_day\":{},\"elapsed_ms\":{elapsed_ms}}}",
        json_string(FAMILY),
        json_string(input),
        json_string(report.assurance.as_str()),
        json_string(&report.table_set_version),
        json_optional_string(report.table_sha256.as_deref()),
        json_string(&report.particle),
        json_string(&report.material),
        json_number(report.density_g_per_cm3),
        json_optional_usize(report.quadrature_points),
        json_optional_f64(report.absorbed_dose_rate_gy_per_s),
        json_optional_f64(report.absorbed_dose_rate_gy_per_day),
        json_optional_f64(report.equivalent_dose_rate_sv_per_day),
    )
}

/// `.dose.json` contents: the stdout object plus provenance fields.
pub fn file_json(input: &str, report: &DoseReport, elapsed_ms: u128) -> String {
    let mut text = compute_json(input, report, elapsed_ms);
    assert_eq!(text.pop(), Some('}'));
    let citations = report
        .citations
        .iter()
        .map(|item| json_string(item))
        .collect::<Vec<_>>()
        .join(",");
    let attestation = match &report.attestation_sha256 {
        Some(hash) => format!(
            ",\"attestation_sha256\":{},\"attestation_path\":{}",
            json_string(hash),
            json_string(report.attestation_path.as_deref().unwrap_or(""))
        ),
        None => String::new(),
    };
    format!(
        "{text},\"spectrum_sha256\":{},\"integral_relative_remainder\":{},\"citations\":[{citations}]{attestation}}}",
        json_optional_string(report.spectrum_sha256.as_deref()),
        json_optional_f64(report.integral_relative_remainder),
    )
}

/// Simulation-result fragment. The caller adds the key only when the block exists.
pub fn simulation_json(report: &DoseReport) -> String {
    format!(
        "{{\"assurance\":{},\"table_set_version\":{},\"table_sha256\":{},\"absorbed_dose_rate_gy_per_day\":{},\"equivalent_dose_rate_sv_per_day\":{}}}",
        json_string(report.assurance.as_str()),
        json_string(&report.table_set_version),
        json_optional_string(report.table_sha256.as_deref()),
        json_optional_f64(report.absorbed_dose_rate_gy_per_day),
        json_optional_f64(report.equivalent_dose_rate_sv_per_day),
    )
}

/// One JSON object for `dose-compare`.
pub fn compare_json(report: &CompareReport, elapsed_ms: u128) -> String {
    let status = if report.failures == 0 { "ok" } else { "error" };
    format!(
        "{{\"schema_version\":1,\"family\":{},\"status\":\"{status}\",\"operation\":\"dose-compare\",\"failures\":{},\"max_relative_error\":{},\"elapsed_ms\":{elapsed_ms}}}",
        json_string(FAMILY),
        report.failures,
        json_number(report.max_relative_error),
    )
}

/// One JSON object for a failed dose command.
pub fn error_json(phase: &str, input: &str, message: &str, code: u8) -> String {
    format!(
        "{{\"schema_version\":1,\"family\":{},\"status\":\"error\",\"phase\":{},\"input\":{},\"message\":{},\"exit_code\":{code}}}",
        json_string(FAMILY),
        json_string(phase),
        json_string(input),
        json_string(message),
    )
}

fn exploratory_report(
    query: &DoseQuery,
    attestation: Option<(String, String)>,
) -> Result<DoseReport, DoseFailure> {
    let preset = query
        .preset
        .as_deref()
        .ok_or_else(|| DoseFailure::Input("--estimator exploratory requires --preset".into()))?;
    let version = read_lock().map_or_else(|_| "unverified".into(), |lock| lock.table_set_version);
    let (per_day, particle) = if query.validate_only {
        (None, preset.to_string())
    } else {
        let environment = environment_from_preset(preset).map_err(DoseFailure::Input)?;
        (Some(environment.estimated_dose_rate_gy_per_day()), environment.name)
    };
    Ok(DoseReport {
        assurance: Assurance::Exploratory,
        table_set_version: version,
        table_sha256: None,
        particle,
        material: query.material.clone().unwrap_or_else(|| "water".into()),
        density_g_per_cm3: 1.0,
        quadrature_points: None,
        absorbed_dose_rate_gy_per_s: per_day.map(|value| value / SECONDS_PER_DAY),
        absorbed_dose_rate_gy_per_day: per_day,
        equivalent_dose_rate_sv_per_day: None,
        spectrum_sha256: None,
        integral_relative_remainder: None,
        citations: vec!["exploratory LET estimator; not a pinned stopping-power table".into()],
        attestation_sha256: attestation.as_ref().map(|item| item.0.clone()),
        attestation_path: attestation.map(|item| item.1),
    })
}

/// Confirm every file named in `tables.lock.toml` has the recorded sha256.
pub fn verify_locked_tables() -> Result<(), DoseFailure> {
    let lock = read_lock()?;
    let root = dose_data_dir();
    for entry in &lock.tables {
        let path = root.join(&entry.file);
        let bytes = fs::read(&path).map_err(|err| {
            DoseFailure::Lock(format!("built-in table {} is missing: {err}", path.display()))
        })?;
        let digest = sha256_hex(&bytes);
        if digest != entry.sha256 {
            return Err(DoseFailure::Lock(format!(
                "built-in table {} sha256 {digest} does not match tables.lock.toml {}",
                entry.file, entry.sha256
            )));
        }
    }
    Ok(())
}

fn load_builtin(particle: &str, material: &str) -> Result<(StoppingTable, String), DoseFailure> {
    let lock = read_lock()?;
    let entry = lock
        .tables
        .iter()
        .find(|table| table.particle == particle && table.material == material)
        .ok_or_else(|| {
            DoseFailure::Input(format!(
                "no locked stopping-power table for {particle} in {material}"
            ))
        })?;
    let path = dose_data_dir().join(&entry.file);
    let bytes = fs::read(&path).map_err(|err| {
        DoseFailure::Lock(format!("built-in table {} is missing: {err}", path.display()))
    })?;
    let digest = sha256_hex(&bytes);
    if digest != entry.sha256 {
        return Err(DoseFailure::Lock(format!(
            "built-in table {} sha256 {digest} does not match tables.lock.toml {}",
            entry.file, entry.sha256
        )));
    }
    let text = String::from_utf8(bytes)
        .map_err(|_| DoseFailure::Lock(format!("built-in table {} is not UTF-8", entry.file)))?;
    let mut table = parse_stopping_table(&text, digest)?;
    if table.citations.is_empty() {
        table.citations.push(entry.citation.clone());
    }
    Ok((table, lock.table_set_version))
}

fn load_user_table(path: &Path) -> Result<StoppingTable, DoseFailure> {
    let bytes = fs::read(path).map_err(|err| {
        DoseFailure::Input(format!("cannot read stopping-power table {}: {err}", path.display()))
    })?;
    let digest = sha256_hex(&bytes);
    let text = String::from_utf8(bytes).map_err(|_| {
        DoseFailure::Input(format!("stopping-power table {} is not UTF-8", path.display()))
    })?;
    let mut table = parse_stopping_table(&text, digest)?;
    if table.citations.is_empty() {
        table.citations.push("user-supplied stopping-power table".into());
    }
    Ok(table)
}

fn read_lock() -> Result<LockFile, DoseFailure> {
    let path = dose_data_dir().join("tables.lock.toml");
    let text = fs::read_to_string(&path)
        .map_err(|err| DoseFailure::Lock(format!("cannot read {}: {err}", path.display())))?;
    let parsed: toml::Value = toml::from_str(&text)
        .map_err(|err| DoseFailure::Lock(format!("tables.lock.toml is not valid TOML: {err}")))?;
    let version = parsed
        .get("table_set_version")
        .and_then(toml::Value::as_str)
        .ok_or_else(|| DoseFailure::Lock("tables.lock.toml needs table_set_version".into()))?
        .to_string();
    let tables = parsed
        .get("tables")
        .and_then(toml::Value::as_array)
        .ok_or_else(|| DoseFailure::Lock("tables.lock.toml needs [[tables]]".into()))?;
    let mut locked = Vec::new();
    for table in tables {
        locked.push(LockedTable {
            file: required_string(table, "file")?,
            particle: required_string(table, "particle")?,
            material: required_string(table, "material")?,
            citation: required_string(table, "citation")?,
            sha256: required_string(table, "sha256")?,
        });
    }
    Ok(LockFile {
        table_set_version: version,
        tables: locked,
    })
}

fn required_string(value: &toml::Value, key: &str) -> Result<String, DoseFailure> {
    value
        .get(key)
        .and_then(toml::Value::as_str)
        .map(str::to_string)
        .ok_or_else(|| DoseFailure::Lock(format!("tables.lock.toml entry needs {key}")))
}

fn load_spectrum(path: &Path) -> Result<Spectrum, DoseFailure> {
    let bytes = fs::read(path).map_err(|err| {
        DoseFailure::Input(format!("cannot read spectrum {}: {err}", path.display()))
    })?;
    let digest = sha256_hex(&bytes);
    let text = String::from_utf8(bytes)
        .map_err(|_| DoseFailure::Input(format!("spectrum {} is not UTF-8", path.display())))?;
    let parsed: toml::Value = toml::from_str(&text).map_err(|err| {
        DoseFailure::Input(format!("spectrum {} is not valid TOML: {err}", path.display()))
    })?;
    let particle = parsed
        .get("particle")
        .and_then(toml::Value::as_str)
        .ok_or_else(|| DoseFailure::Input("spectrum needs particle".into()))?
        .to_string();
    if !matches!(particle.as_str(), "proton" | "alpha" | "electron") {
        return Err(DoseFailure::Input(
            "spectrum particle must be proton, alpha, or electron".into(),
        ));
    }
    if let Some(unit) = parsed.get("energy_unit").and_then(toml::Value::as_str) {
        if unit != "MeV" {
            return Err(DoseFailure::Input("spectrum energy_unit must be MeV".into()));
        }
    }
    if let Some(unit) = parsed.get("fluence_unit").and_then(toml::Value::as_str) {
        if unit != "per_cm2_s_MeV" {
            return Err(DoseFailure::Input("spectrum fluence_unit must be per_cm2_s_MeV".into()));
        }
    }
    let kind = if let Some(law) = parsed.get("power_law") {
        if parsed.get("points").is_some() {
            return Err(DoseFailure::Input(
                "spectrum must use [power_law] or [[points]], not both".into(),
            ));
        }
        SpectrumKind::PowerLaw {
            amplitude: required_float(law, "amplitude")?,
            index: required_float(law, "spectral_index")?,
            e_min: required_float(law, "e_min")?,
            e_max: required_float(law, "e_max")?,
        }
    } else if let Some(points) = parsed.get("points").and_then(toml::Value::as_array) {
        if points.is_empty() {
            return Err(DoseFailure::Input("spectrum [[points]] is empty".into()));
        }
        let mut parsed_points = Vec::new();
        for point in points {
            parsed_points.push(SpectrumPoint {
                energy: required_float(point, "energy")?,
                fluence: required_float(point, "fluence")?,
                width: required_float(point, "width_mev")?,
            });
        }
        SpectrumKind::Points {
            points: parsed_points,
        }
    } else {
        return Err(DoseFailure::Input("spectrum needs [power_law] or [[points]]".into()));
    };
    let spectrum = Spectrum {
        particle,
        sha256: digest,
        kind,
    };
    let (e_min, e_max) = spectrum.limits()?;
    if !(e_max > e_min && e_min > 0.0) {
        return Err(DoseFailure::Input(
            "spectrum energy window must be positive and increasing".into(),
        ));
    }
    Ok(spectrum)
}

fn required_float(value: &toml::Value, key: &str) -> Result<f64, DoseFailure> {
    let number = value
        .get(key)
        .and_then(toml::Value::as_float)
        .ok_or_else(|| DoseFailure::Input(format!("spectrum field {key} must be a number")))?;
    if !number.is_finite() {
        return Err(DoseFailure::Input(format!("spectrum field {key} must be finite")));
    }
    Ok(number)
}

impl Spectrum {
    fn fluence(&self, energy: f64) -> f64 {
        match &self.kind {
            SpectrumKind::PowerLaw {
                amplitude,
                index,
                e_min,
                e_max,
            } => {
                if energy < *e_min || energy > *e_max {
                    0.0
                } else {
                    amplitude * energy.powf(-index)
                }
            }
            SpectrumKind::Points { points } => points
                .iter()
                .map(|point| {
                    if (energy - point.energy).abs() <= point.width * 0.5 {
                        point.fluence
                    } else {
                        0.0
                    }
                })
                .sum(),
        }
    }

    fn limits(&self) -> Result<(f64, f64), DoseFailure> {
        match &self.kind {
            SpectrumKind::PowerLaw { e_min, e_max, .. } => Ok((*e_min, *e_max)),
            SpectrumKind::Points { points } => {
                let mut low = f64::MAX;
                let mut high = f64::MIN;
                for point in points {
                    if point.width <= 0.0 {
                        return Err(DoseFailure::Input(
                            "spectrum width_mev must be positive".into(),
                        ));
                    }
                    low = low.min(point.energy - point.width * 0.5);
                    high = high.max(point.energy + point.width * 0.5);
                }
                Ok((low, high))
            }
        }
    }
}

fn parse_stopping_table(text: &str, sha256: String) -> Result<StoppingTable, DoseFailure> {
    let mut energies = Vec::new();
    let mut stopping = Vec::new();
    let mut citations = Vec::new();
    let mut density = 1.0_f64;
    for (number, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(rest) = line.strip_prefix('#') {
            let rest = rest.trim();
            if let Some(value) = rest.strip_prefix("citation:") {
                citations.push(value.trim().to_string());
            }
            if let Some(value) = rest.strip_prefix("density_g_per_cm3:") {
                density = value.trim().parse::<f64>().map_err(|_| {
                    DoseFailure::Input(format!("line {}: density is not a number", number + 1))
                })?;
            }
            continue;
        }
        let mut parts = line.split_whitespace();
        let energy = parts.next().ok_or_else(|| {
            DoseFailure::Input(format!("line {}: expected energy and stopping power", number + 1))
        })?;
        let stop = parts.next().ok_or_else(|| {
            DoseFailure::Input(format!("line {}: expected energy and stopping power", number + 1))
        })?;
        let energy = energy.parse::<f64>().map_err(|_| {
            DoseFailure::Input(format!("line {}: energy is not a number", number + 1))
        })?;
        let stop = stop.parse::<f64>().map_err(|_| {
            DoseFailure::Input(format!("line {}: stopping power is not a number", number + 1))
        })?;
        if !energy.is_finite() || !stop.is_finite() || energy <= 0.0 || stop < 0.0 {
            return Err(DoseFailure::Input(format!(
                "line {}: energy must be positive and stopping power non-negative",
                number + 1
            )));
        }
        energies.push(energy);
        stopping.push(stop);
    }
    if energies.len() < 2 {
        return Err(DoseFailure::Input("stopping-power table needs at least two nodes".into()));
    }
    if energies.windows(2).any(|pair| pair[1] <= pair[0]) {
        return Err(DoseFailure::Input(
            "stopping-power energies must be strictly increasing".into(),
        ));
    }
    if !(density.is_finite() && density > 0.0) {
        return Err(DoseFailure::Input("density must be positive".into()));
    }
    Ok(StoppingTable {
        energies,
        stopping,
        density,
        sha256,
        citations,
    })
}

fn check_window(spectrum: &Spectrum, table: &StoppingTable) -> Result<(), DoseFailure> {
    let (low, high) = spectrum.limits()?;
    let first = table.energies[0];
    let last = *table.energies.last().expect("table has two nodes");
    if low < first || high > last {
        return Err(DoseFailure::Input(format!(
            "spectrum window {low}–{high} MeV is outside the table window {first}–{last} MeV"
        )));
    }
    Ok(())
}

fn stopping_at(table: &StoppingTable, energy: f64) -> f64 {
    let right = table.energies.partition_point(|&node| node < energy);
    if right == 0 {
        return table.stopping[0];
    }
    let right = right.min(table.energies.len() - 1);
    let left = right - 1;
    let (e1, e2) = (table.energies[left], table.energies[right]);
    let (s1, s2) = (table.stopping[left], table.stopping[right]);
    let fraction = (energy.ln() - e1.ln()) / (e2.ln() - e1.ln());
    s1 + (s2 - s1) * fraction
}

fn integrate(spectrum: &Spectrum, table: &StoppingTable, points: usize, equivalent: bool) -> f64 {
    let (e_min, e_max) = spectrum.limits().expect("limits checked");
    let log_min = e_min.ln();
    let log_max = e_max.ln();
    let d_log = (log_max - log_min) / points as f64;
    let mut sum = 0.0;
    for index in 0..points {
        let energy = (log_min + (index as f64 + 0.5) * d_log).exp();
        let stopping = stopping_at(table, energy);
        let fluence = spectrum.fluence(energy);
        let mut weight = fluence * stopping;
        if equivalent {
            let let_kev_per_um = stopping * table.density * MEV_PER_CM_TO_KEV_PER_UM;
            weight *= quality_factor(let_kev_per_um);
        }
        sum += weight * energy * d_log;
    }
    sum * MEV_PER_G_TO_GY
}

fn attestation(path: Option<&Path>) -> Result<Option<(String, String)>, DoseFailure> {
    let Some(path) = path else {
        return Ok(None);
    };
    let bytes = fs::read(path).map_err(|err| {
        DoseFailure::Input(format!("cannot read attestation {}: {err}", path.display()))
    })?;
    Ok(Some((sha256_hex(&bytes), path.display().to_string())))
}

fn sha256_hex(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    format!("{:x}", hasher.finalize())
}

fn json_string(value: &str) -> String {
    use std::fmt::Write as _;
    let mut escaped = String::from("\"");
    for character in value.chars() {
        match character {
            '"' => escaped.push_str("\\\""),
            '\\' => escaped.push_str("\\\\"),
            '\n' => escaped.push_str("\\n"),
            '\r' => escaped.push_str("\\r"),
            '\t' => escaped.push_str("\\t"),
            other if other.is_control() => write!(&mut escaped, "\\u{:04x}", other as u32)
                .expect("writing to a String cannot fail"),
            other => escaped.push(other),
        }
    }
    escaped.push('"');
    escaped
}

fn json_number(value: f64) -> String {
    if value.is_finite() {
        format!("{value:.16e}")
    } else {
        "null".into()
    }
}

fn json_optional_f64(value: Option<f64>) -> String {
    value.map_or_else(|| "null".into(), json_number)
}

fn json_optional_usize(value: Option<usize>) -> String {
    value.map_or_else(|| "null".into(), |number| number.to_string())
}

fn json_optional_string(value: Option<&str>) -> String {
    value.map_or_else(|| "null".into(), json_string)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quality_factor_follows_icrp_60() {
        assert_eq!(quality_factor(1.0), 1.0);
        assert_eq!(quality_factor(10.0), 1.0);
        assert_eq!(quality_factor(100.0), 29.8);
        let high = quality_factor(100.0 + 1e-9);
        assert!((high - 30.0).abs() < 1e-6);
    }

    #[test]
    fn flat_bin_matches_the_hand_integral() {
        let report = compute(&DoseQuery {
            spectrum: Some(dose_data_dir().join("spectra/flat_bin_proton.toml")),
            material: Some("water".into()),
            user_table: None,
            quadrature: 200,
            equivalent: false,
            preset: None,
            exploratory: false,
            attestation: None,
            validate_only: false,
        })
        .expect("dose");
        let expected = 1.673_084_136_663_591_3e-08;
        let got = report.absorbed_dose_rate_gy_per_s.expect("computed");
        let relative = (got - expected).abs() / expected;
        assert!(relative < 1e-6, "relative error {relative}");
        assert_eq!(report.assurance, Assurance::ReferenceChecked);
        assert!(report.equivalent_dose_rate_sv_per_day.is_none());
    }

    #[test]
    fn doubling_quadrature_shrinks_the_power_law_remainder() {
        let spectrum = dose_data_dir().join("spectra/power_law_proton.toml");
        let coarse = compute(&query(&spectrum, 40)).expect("coarse");
        let fine = compute(&query(&spectrum, 200)).expect("fine");
        let coarse_remainder = coarse.integral_relative_remainder.expect("remainder");
        let fine_remainder = fine.integral_relative_remainder.expect("remainder");
        assert!(
            fine_remainder < coarse_remainder,
            "fine {fine_remainder} coarse {coarse_remainder}"
        );
    }

    #[test]
    fn the_same_bytes_via_user_table_are_not_reference_checked() {
        let table = dose_data_dir().join("pstar_proton_water.txt");
        let report = compute(&DoseQuery {
            spectrum: Some(dose_data_dir().join("spectra/flat_bin_proton.toml")),
            material: Some("water".into()),
            user_table: Some(table),
            quadrature: 200,
            equivalent: false,
            preset: None,
            exploratory: false,
            attestation: None,
            validate_only: false,
        })
        .expect("user table");
        assert_eq!(report.assurance, Assurance::UserTable);
        assert_eq!(
            report.table_sha256.as_deref(),
            Some("c83562d5717483959f5430852a2e2b74c512c107c5bd77bad658cbb2435036bd")
        );
    }

    fn query(spectrum: &Path, quadrature: usize) -> DoseQuery {
        DoseQuery {
            spectrum: Some(spectrum.to_path_buf()),
            material: Some("water".into()),
            user_table: None,
            quadrature,
            equivalent: false,
            preset: None,
            exploratory: false,
            attestation: None,
            validate_only: false,
        }
    }
}
