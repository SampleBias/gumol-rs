// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! A fresh diagnostic tied to the bytes of an isolated-run record.

use std::collections::BTreeMap;
use std::fs::{self, File, OpenOptions};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Arg, ArgMatches};
use gumol_core::{units, CellShape, OpenMode, TrajectoryBuilder, UnitCell, Vector3D};
use gumol_input::{AmberCoulomb, AmberOptions, AmberSystemRecipe, DiagnosticMdSettings};
use gumol_sim::md::{
    CSVRRandomState, CSVRThermostat, ConstraintPolicy, Integrator, VelocityVerlet,
};
use gumol_sim::recovery::UnconstrainedMdBundle;
use serde_json::{json, Value as Json};
use sha2::{Digest, Sha256};
use toml::{value::Table, Value};

use super::{err, input_bundle, safe_filename, write_record, FileIdentity};

#[path = "diagnostic/offline.rs"]
mod offline;
pub use self::offline::{
    analysis_command, analysis_run, verified_cell_series_command, verified_cell_series_run,
    verified_large_variable_cell_series_command, verified_large_variable_cell_series_run,
    verified_variable_cell_series_command, verified_variable_cell_series_run,
    verify_analysis_command, verify_analysis_run,
};

// Bound the memory needed to retain the exact file bytes used for reconstruction.
const MAX_SNAPSHOT_BYTES: u64 = 32 * 1024 * 1024;
const MAX_TOTAL_BYTES: u64 = 128 * 1024 * 1024;

pub fn capture_command() -> clap::Command {
    clap::Command::new("diagnostic-capture")
        .about("Run a fresh bounded Amber diagnostic from a completed isolated-run record")
        .arg(Arg::new("attempt").long("attempt").required(true).value_name("DIRECTORY"))
        .arg(Arg::new("output").long("output").required(true).value_name("NEW_DIRECTORY"))
        .arg(
            Arg::new("steps")
                .long("steps")
                .required(true)
                .value_parser(clap::value_parser!(u64)),
        )
}

pub fn verify_command() -> clap::Command {
    clap::Command::new("verify-diagnostic")
        .about("Check diagnostic capture integrity and consistency against an isolated run")
        .arg(Arg::new("attempt").long("attempt").required(true).value_name("DIRECTORY"))
        .arg(Arg::new("capture").long("capture").required(true).value_name("FILE"))
        .arg(
            Arg::new("record-sha256").long("record-sha256").value_name("SHA256").help(
                "Compare the exact completed record bytes with an independently obtained digest",
            ),
        )
}

fn hash(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn value_str<'a>(value: &'a Json, field: &str) -> Result<&'a str, String> {
    value
        .get(field)
        .and_then(Json::as_str)
        .ok_or_else(|| format!("missing or invalid {field}"))
}

fn read_snapshot(path: &Path, total: &mut u64) -> Result<Vec<u8>, String> {
    // Read at most one byte beyond the limit, even if a file grows while open.
    use std::io::Read;
    let mut bytes = Vec::new();
    File::open(path)
        .map_err(err)?
        .take(MAX_SNAPSHOT_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(err)?;
    let len = bytes.len() as u64;
    *total = total.checked_add(len).ok_or("snapshot size overflow")?;
    if len > MAX_SNAPSHOT_BYTES || *total > MAX_TOTAL_BYTES {
        return Err("diagnostic snapshot size limit exceeded".into());
    }
    Ok(bytes)
}

struct Source {
    record: Json,
    record_sha256: String,
    run_id: String,
    attempt_id: String,
    bundle_sha256: String,
    topology: Vec<u8>,
    coordinates: Vec<u8>,
    recipe: AmberSystemRecipe,
    settings: DiagnosticMdSettings,
    velocity_temperature: f64,
    velocity_seed: u64,
    requested_steps: u64,
    trajectory: Option<TrajectorySpec>,
    variable_cell: bool,
    larger_smoke: bool,
}

pub(super) fn variable_profile() -> Json {
    json!({"version":1,"algorithm":"experimental-synchronized-position-impulse-v1",
        "constraint_policy":"hydrogen-bonds","thermostat":"seeded-csvr",
        "pressure_tau_fs":gumol_input::EXPERIMENTAL_VARIABLE_TAU_FS,
        "compressibility_per_bar":gumol_input::EXPERIMENTAL_VARIABLE_COMPRESSIBILITY_PER_BAR,
        "lateral_pressure_bar":gumol_input::EXPERIMENTAL_VARIABLE_LATERAL_BAR,
        "normal_pressure_bar":gumol_input::EXPERIMENTAL_VARIABLE_NORMAL_BAR,
        "validated_for_production":false})
}

pub(super) fn larger_variable_smoke_profile() -> Json {
    let mut profile = variable_profile();
    profile["version"] = json!(2);
    profile["scope"] = json!("larger-amber-engineering-smoke");
    profile["max_atoms"] = json!(gumol_input::AMBER_VARIABLE_SMOKE_MAX_ATOMS);
    profile["max_steps"] = json!(gumol_input::AMBER_VARIABLE_SMOKE_MAX_STEPS);
    profile["max_particle_steps"] = json!(gumol_input::AMBER_VARIABLE_SMOKE_MAX_PARTICLE_STEPS);
    profile
}

#[derive(Clone)]
struct TrajectorySpec {
    name: String,
    frequency: u64,
    wrapped: bool,
}

fn single_table<'a>(root: &'a Table, key: &str) -> Result<&'a Table, String> {
    let items = root
        .get(key)
        .and_then(Value::as_array)
        .ok_or_else(|| format!("missing {key}"))?;
    if items.len() != 1 {
        return Err(format!("expected one {key} table"));
    }
    items[0].as_table().ok_or_else(|| format!("invalid {key} table"))
}

fn table_str<'a>(table: &'a Table, key: &str) -> Result<&'a str, String> {
    table
        .get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("missing or invalid {key}"))
}

fn number(table: &Table, key: &str, default: Option<f64>) -> Result<f64, String> {
    match table.get(key) {
        Some(Value::Float(v)) => Ok(*v),
        Some(Value::Integer(v)) => Ok(*v as f64),
        None => default.ok_or_else(|| format!("missing {key}")),
        _ => Err(format!("invalid {key}")),
    }
}

fn source(attempt: &Path) -> Result<Source, String> {
    let attempt = fs::canonicalize(attempt).map_err(err)?;
    let record_bytes = fs::read(attempt.join("record.json")).map_err(err)?;
    let record: Json = serde_json::from_slice(&record_bytes).map_err(err)?;
    source_from_record(&attempt, &record, hash(&record_bytes), false)
}

fn source_from_record(
    attempt: &Path,
    record: &Json,
    record_sha256: String,
    running: bool,
) -> Result<Source, String> {
    let expected_state = if running { "running" } else { "completed" };
    let wrapped = match record["schema_version"].as_u64() {
        Some(1) if record.get("trajectory_representation").is_none() => false,
        Some(2)
            if record["trajectory_representation"] == "centered-orthorhombic-atom-v1"
                && record["execution_mode"] == "controlled-capture" =>
        {
            true
        }
        Some(3)
            if record.get("trajectory_representation").is_none()
                && record["experimental_variable_cell"] == variable_profile()
                && record["execution_mode"] == "controlled-capture" =>
        {
            false
        }
        Some(4)
            if record.get("trajectory_representation").is_none()
                && record["experimental_variable_cell"] == larger_variable_smoke_profile()
                && record["execution_mode"] == "controlled-capture" =>
        {
            false
        }
        _ => return Err("unsupported isolated record version or trajectory representation".into()),
    };
    let larger_smoke = record["schema_version"] == 4;
    let variable_cell = record["schema_version"] == 3 || larger_smoke;
    if record["kind"] != "smoke" || record["state"] != expected_state {
        return Err(format!("expected a {expected_state} isolated smoke record"));
    }
    let stages: &[&str] = if running {
        &["before_validation", "after_validation", "before_execution"]
    } else {
        &[
            "before_validation",
            "after_validation",
            "before_execution",
            "after_execution",
            "before_completion",
        ]
    };
    for &stage in stages {
        if record["input_verification"][stage] != "verified" {
            return Err(format!("record lacks completed {stage} verification"));
        }
    }
    let exe_path = std::env::current_exe().and_then(fs::canonicalize).map_err(err)?;
    let exe = FileIdentity::capture(&exe_path)?;
    if record["executable"]["size"].as_u64() != Some(exe.size)
        || record["executable"]["sha256"].as_str() != Some(&exe.sha256)
    {
        return Err("current executable differs from recorded executable".into());
    }
    let inputs = record["inputs"].as_array().ok_or("missing input identities")?;
    if record["generated_input"]["path"]
        .as_str()
        .and_then(|path| Path::new(path).file_name())
        .and_then(|name| name.to_str())
        != Some("simulation.toml")
    {
        return Err("generated input does not identify simulation.toml".into());
    }
    let input_dir = attempt.join("inputs");
    let mut identities = vec![exe];
    let mut snapshots = BTreeMap::new();
    let mut total = 0;
    for metadata in inputs.iter().chain(std::iter::once(&record["generated_input"])) {
        let path = metadata
            .get("snapshot")
            .or_else(|| metadata.get("path"))
            .and_then(Json::as_str)
            .ok_or("missing snapshot path")?;
        let name = Path::new(path)
            .file_name()
            .and_then(|n| n.to_str())
            .filter(|n| safe_filename(n))
            .ok_or("invalid snapshot filename")?;
        let bytes = read_snapshot(&input_dir.join(name), &mut total)?;
        let size = bytes.len() as u64;
        let sha256 = hash(&bytes);
        if metadata["size"].as_u64() != Some(size) || metadata["sha256"].as_str() != Some(&sha256) {
            return Err(format!("recorded snapshot differs: {name}"));
        }
        identities.push(FileIdentity {
            path: input_dir.join(name),
            size,
            sha256,
        });
        if snapshots.insert(name.to_owned(), bytes).is_some() {
            return Err("duplicate snapshot filename".into());
        }
    }
    if !snapshots.contains_key("original.toml") || !snapshots.contains_key("simulation.toml") {
        return Err("missing original or generated configuration".into());
    }
    let bundle = input_bundle(&identities, &input_dir)?;
    if record["input_bundle"] != bundle {
        return Err("input bundle does not match recorded file bytes".into());
    }
    let config = std::str::from_utf8(&snapshots["simulation.toml"]).map_err(err)?;
    let root: Table = toml::from_str(config).map_err(err)?;
    if root.contains_key("force_capping") {
        return Err("force capping is unsupported in this diagnostic".into());
    }
    let system = single_table(&root, "systems")?;
    // Do not silently omit system modifiers, including metal sites.
    for key in system.keys() {
        if ![
            "amber_prmtop",
            "amber_inpcrd",
            "amber_cutoff",
            "amber_coulomb",
            "amber_ewald_accuracy",
            "amber_pme_spacing",
            "amber_dispersion_correction",
            "velocities",
        ]
        .contains(&key.as_str())
        {
            return Err(format!("unsupported diagnostic system field '{key}'"));
        }
    }
    let velocities = system
        .get("velocities")
        .and_then(Value::as_table)
        .ok_or("missing velocity initialization")?;
    let strict_seeded = running || record["execution_mode"] == "controlled-capture";
    if strict_seeded && velocities.keys().any(|key| !["init", "seed"].contains(&key.as_str())) {
        return Err("unsupported diagnostic velocity field".into());
    }
    let velocity_temperature = units::from_str(table_str(velocities, "init")?).map_err(err)?;
    let velocity_seed = velocities
        .get("seed")
        .and_then(Value::as_integer)
        .and_then(|v| u64::try_from(v).ok())
        .ok_or("invalid velocity seed")?;
    if strict_seeded
        && (!velocity_temperature.is_finite()
            || velocity_temperature <= 0.0
            || record["velocity_seed"].as_u64() != Some(velocity_seed))
    {
        return Err("invalid or mismatched velocity initialization".into());
    }
    let topology_name = table_str(system, "amber_prmtop")?;
    let coordinates_name = table_str(system, "amber_inpcrd")?;
    if !safe_filename(topology_name)
        || !safe_filename(coordinates_name)
        || !topology_name.starts_with("amber_prmtop.")
        || !coordinates_name.starts_with("amber_inpcrd.")
    {
        return Err("Amber input names do not identify isolated snapshots".into());
    }
    let topology = snapshots
        .get(topology_name)
        .ok_or("Amber topology is not in the bundle")?
        .clone();
    let coordinates = snapshots
        .get(coordinates_name)
        .ok_or("Amber coordinates are not in the bundle")?
        .clone();
    let cutoff = system
        .get("amber_cutoff")
        .map(|v| {
            v.as_str()
                .ok_or_else(|| "invalid Amber cutoff".to_owned())
                .and_then(|v| units::from_str(v).map_err(err))
        })
        .transpose()?;
    if system.get("amber_coulomb").map(|v| v.as_str()).unwrap_or(Some("ewald")) != Some("ewald") {
        return Err("diagnostic requires classical Ewald".into());
    }
    let pme_spacing = system
        .get("amber_pme_spacing")
        .map(|v| {
            v.as_str()
                .ok_or_else(|| "invalid PME spacing".to_owned())
                .and_then(|v| units::from_str(v).map_err(err))
        })
        .transpose()?
        .unwrap_or(1.0);
    let dispersion = system
        .get("amber_dispersion_correction")
        .map(|v| v.as_bool().ok_or("invalid dispersion setting"))
        .transpose()?
        .unwrap_or(false);
    let options = AmberOptions {
        cutoff,
        coulomb: AmberCoulomb::Ewald,
        ewald_accuracy: number(system, "amber_ewald_accuracy", Some(1e-5))?,
        pme_spacing,
    };
    let recipe = AmberSystemRecipe::from_sources(&topology, &coordinates, &options, dispersion)
        .map_err(err)?;
    let simulation = single_table(&root, "simulations")?;
    let requested_steps = simulation
        .get("nsteps")
        .and_then(Value::as_integer)
        .and_then(|v| u64::try_from(v).ok())
        .filter(|v| *v > 0)
        .ok_or("invalid requested steps")?;
    if larger_smoke {
        gumol_input::validate_amber_variable_smoke_budget(&coordinates, requested_steps)
            .map_err(err)?;
    }
    if record["requested_steps"].as_u64() != Some(requested_steps) {
        return Err("requested steps differ from record".into());
    }
    let trajectory = if strict_seeded {
        match simulation.get("outputs") {
            None => None,
            Some(value) => {
                let outputs = value.as_array().ok_or("invalid controlled outputs")?;
                if outputs.len() > 1 {
                    return Err("controlled capture supports at most one trajectory".into());
                }
                if let Some(output) = outputs.first() {
                    let table = output.as_table().ok_or("invalid trajectory output")?;
                    if table
                        .keys()
                        .any(|key| !["type", "file", "frequency"].contains(&key.as_str()))
                        || !table_str(table, "type")?.eq_ignore_ascii_case("trajectory")
                    {
                        return Err("unsupported controlled output".into());
                    }
                    let path = table_str(table, "file")?;
                    let name = path
                        .strip_prefix("outputs/")
                        .filter(|name| safe_filename(name))
                        .ok_or("trajectory must be an isolated output")?;
                    if !name.to_ascii_lowercase().ends_with(".trr") {
                        return Err("controlled trajectory must be TRR".into());
                    }
                    let frequency = match table.get("frequency") {
                        None => 1,
                        Some(v) => v
                            .as_integer()
                            .and_then(|v| u64::try_from(v).ok())
                            .filter(|v| *v > 0)
                            .ok_or("invalid trajectory frequency")?,
                    };
                    if requested_steps % frequency != 0 {
                        return Err("trajectory frequency must divide requested steps".into());
                    }
                    Some(TrajectorySpec {
                        name: name.into(),
                        frequency,
                        wrapped,
                    })
                } else {
                    None
                }
            }
        }
    } else {
        None
    };
    if (wrapped || variable_cell) && trajectory.is_none() {
        return Err("wrapped record requires a controlled TRR trajectory".into());
    }
    let propagator = simulation
        .get("propagator")
        .and_then(Value::as_table)
        .ok_or("missing propagator")?;
    for key in propagator.keys() {
        if !["type", "timestep", "integrator", "thermostat"].contains(&key.as_str()) {
            return Err(format!("unsupported diagnostic propagator field '{key}'"));
        }
    }
    if table_str(propagator, "type")? != "MolecularDynamics" || propagator.contains_key("controls")
    {
        return Err("diagnostic requires MD without controls".into());
    }
    if variable_cell && !propagator.contains_key("integrator") {
        return Err(
            "experimental variable-cell capture requires explicit hydrogen-bond constraints".into(),
        );
    }
    if let Some(value) = propagator.get("integrator") {
        let integrator = value.as_table().ok_or("invalid integrator")?;
        if integrator.keys().any(|key| !["type", "constraints"].contains(&key.as_str())) {
            return Err("unsupported diagnostic integrator field".into());
        }
        let expected_constraints = if variable_cell {
            "hydrogen-bonds"
        } else {
            "none"
        };
        if table_str(integrator, "type")? != "VelocityVerlet"
            || integrator.get("constraints").map(|v| v.as_str()).unwrap_or(Some("none"))
                != Some(expected_constraints)
        {
            return Err(
                "diagnostic integrator or constraint policy does not match the profile".into()
            );
        }
    }
    let thermostat = propagator
        .get("thermostat")
        .and_then(Value::as_table)
        .ok_or("missing thermostat")?;
    if thermostat
        .keys()
        .any(|key| !["type", "temperature", "timestep", "seed"].contains(&key.as_str()))
    {
        return Err("unsupported diagnostic thermostat field".into());
    }
    if table_str(thermostat, "type")? != "CSVR" {
        return Err("diagnostic requires CSVR".into());
    }
    let seed = thermostat
        .get("seed")
        .and_then(Value::as_integer)
        .and_then(|v| u64::try_from(v).ok())
        .ok_or("invalid thermostat seed")?;
    if record["thermostat_seed"].as_u64() != Some(seed) {
        return Err("thermostat seed differs from record".into());
    }
    let settings = DiagnosticMdSettings {
        timestep_fs: units::from_str(table_str(propagator, "timestep")?).map_err(err)?,
        temperature_kelvin: units::from_str(table_str(thermostat, "temperature")?).map_err(err)?,
        thermostat_tau_steps: number(thermostat, "timestep", None)?,
        thermostat_seed: seed,
    };
    if !settings.timestep_fs.is_finite()
        || settings.timestep_fs <= 0.0
        || !settings.temperature_kelvin.is_finite()
        || settings.temperature_kelvin < 0.0
        || !settings.thermostat_tau_steps.is_finite()
        || settings.thermostat_tau_steps < 1.0
    {
        return Err("invalid diagnostic MD settings".into());
    }
    Ok(Source {
        record: record.clone(),
        record_sha256,
        run_id: value_str(record, "run_id")?.into(),
        attempt_id: value_str(record, "attempt_id")?.into(),
        bundle_sha256: value_str(&bundle, "sha256")?.into(),
        topology,
        coordinates,
        recipe,
        settings,
        velocity_temperature,
        velocity_seed,
        requested_steps,
        trajectory,
        variable_cell,
        larger_smoke,
    })
}

fn identity(source: &Source) -> Result<Json, String> {
    Ok(json!({
        "record_sha256":source.record_sha256, "run_id":source.run_id, "attempt_id":source.attempt_id,
        "input_bundle_sha256":source.bundle_sha256, "recipe":serde_json::from_str::<Json>(&source.recipe.to_json().map_err(err)?).map_err(err)?,
        "recipe_sha256":source.recipe.sha256().map_err(err)?,
        "settings":{"timestep_bits":format!("{:016x}", source.settings.timestep_fs.to_bits()), "temperature_bits":format!("{:016x}", source.settings.temperature_kelvin.to_bits()), "thermostat_tau_bits":format!("{:016x}", source.settings.thermostat_tau_steps.to_bits()), "thermostat_seed":source.settings.thermostat_seed},
    }))
}

fn execution_identity(source: &Source) -> Result<Json, String> {
    let mut data = identity(source)?;
    let _ = data.as_object_mut().ok_or("invalid source identity")?.remove("record_sha256");
    data["velocity_initialization"] = json!({
        "algorithm":"seeded-boltzmann", "temperature_bits":format!("{:016x}", source.velocity_temperature.to_bits()), "seed":source.velocity_seed
    });
    if source.trajectory.as_ref().is_some_and(|spec| spec.wrapped) {
        data["trajectory_representation"] = json!("centered-orthorhombic-atom-v1");
    }
    if source.variable_cell {
        data["experimental_variable_cell"] = source.record["experimental_variable_cell"].clone();
    }
    Ok(data)
}

fn saved_float(value: &Json) -> Result<f64, String> {
    let text = value.as_str().ok_or("missing captured floating-point value")?;
    if text.len() != 16 {
        return Err("invalid captured floating-point value".into());
    }
    let bits = u64::from_str_radix(text, 16).map_err(err)?;
    let value = f64::from_bits(bits);
    if !value.is_finite() {
        return Err("non-finite captured floating-point value".into());
    }
    Ok(value)
}

// TRR is typically single precision. These bounds only check that the decoded
// final frame corresponds to the captured state; they are not scientific gates.
fn format_close(actual: f64, expected: f64) -> bool {
    actual.is_finite()
        && expected.is_finite()
        && (actual - expected).abs() <= 1e-5 * expected.abs().max(1.0)
}

fn segment_metadata(path: &Path, spec: &TrajectorySpec, source: &Source) -> Result<Json, String> {
    let identity = FileIdentity::capture(path)?;
    let nframes = source.requested_steps / spec.frequency;
    let mut first_time = 0.0;
    for _ in 0..spec.frequency {
        first_time += source.settings.timestep_fs;
    }
    let mut last_time = first_time;
    for _ in spec.frequency..source.requested_steps {
        last_time += source.settings.timestep_fs;
    }
    let mut metadata = json!({
        "version":1, "format":"TRR", "path":format!("outputs/{}", spec.name),
        "size":identity.size, "sha256":identity.sha256, "parent":null,
        "start_step":0, "start_time_fs_bits":format!("{:016x}", 0.0f64.to_bits()),
        "frequency_steps":spec.frequency, "frame_count":nframes,
        "first_frame_step":spec.frequency, "first_frame_time_fs_bits":format!("{:016x}", first_time.to_bits()),
        "last_frame_step":source.requested_steps, "last_frame_time_fs_bits":format!("{:016x}", last_time.to_bits()),
        "end_step":source.requested_steps, "end_time_fs_bits":format!("{:016x}", last_time.to_bits()),
        "initial_frame_included":false, "final_frame_matches_capture":true,
        "frame_match_tolerance":{"rule":"1e-5 * max(1, abs(expected))", "position_units":"angstrom", "velocity_units":"angstrom/ps", "cell_units":"angstrom", "time_ps_rule":"1e-8 + 1e-6 * abs(expected)"},
    });
    if spec.wrapped {
        metadata["version"] = json!(2);
        metadata["coordinate_representation"] = json!("centered-orthorhombic-atom-v1");
        let _ = metadata
            .as_object_mut()
            .ok_or("invalid segment metadata")?
            .remove("final_frame_matches_capture");
        metadata["final_frame_matches_wrapped_capture"] = json!(true);
    }
    if source.variable_cell {
        metadata["version"] = json!(3);
        metadata["cell_policy"] = json!("variable-positive-orthorhombic-v1");
        metadata["cell_trace"] = json!("capture-per-frame-binary64-v1");
    }
    Ok(metadata)
}

fn walk_segment<F>(
    path: &Path,
    spec: &TrajectorySpec,
    source: &Source,
    segment: &Json,
    bundle: &Json,
    mut visit: F,
) -> Result<(), String>
where
    F: FnMut(&chemfiles::Frame, f64) -> Result<(), String>,
{
    let nframes = source.requested_steps / spec.frequency;
    let expected = segment_metadata(path, spec, source)?;
    if *segment != expected {
        return Err("trajectory segment metadata or file identity differs".into());
    }
    if bundle["phase"]["step"].as_str() != Some(&source.requested_steps.to_string())
        || bundle["phase"]["time_fs_bits"] != segment["end_time_fs_bits"]
    {
        return Err("trajectory segment end differs from captured step or time".into());
    }
    if source.variable_cell {
        let cells = bundle["frame_cells_bits"]
            .as_array()
            .ok_or("missing variable capture cell trace")?;
        if cells.len() != nframes as usize {
            return Err("variable capture cell trace length differs from segment".into());
        }
        for cell in cells {
            let rows = cell.as_array().ok_or("invalid variable capture cell trace")?;
            if rows.len() != 3 || rows.iter().any(|row| row.as_array().map(Vec::len) != Some(3)) {
                return Err("invalid variable capture cell trace shape".into());
            }
        }
    }
    let positions = bundle["phase"]["position_bits"]
        .as_array()
        .ok_or("missing captured positions")?;
    let velocities = bundle["phase"]["velocity_bits"]
        .as_array()
        .ok_or("missing captured velocities")?;
    if velocities.len() != positions.len() {
        return Err("captured trajectory atom count mismatch".into());
    }
    let wrapped_cell = if spec.wrapped {
        let mut lengths = [0.0; 3];
        for i in 0..3 {
            for j in 0..3 {
                let value = saved_float(&bundle["phase"]["cell_bits"][i][j])?;
                if i == j {
                    if value <= 0.0 {
                        return Err("wrapped trajectory requires positive cell lengths".into());
                    }
                    lengths[i] = value;
                } else if value != 0.0 {
                    return Err("wrapped trajectory requires an orthorhombic cell".into());
                }
            }
        }
        Some(
            std::panic::catch_unwind(|| UnitCell::ortho(lengths[0], lengths[1], lengths[2]))
                .map_err(|_| "wrapped trajectory has an invalid cell")?,
        )
    } else {
        None
    };
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> Result<(), String> {
        let mut reader = chemfiles::Trajectory::open(path, 'r').map_err(err)?;
        if reader.nsteps() != nframes as usize {
            return Err("trajectory frame count mismatch".into());
        }
        let mut time = 0.0;
        for frame_index in 0..nframes {
            for _ in 0..spec.frequency {
                time += source.settings.timestep_fs;
            }
            let mut frame = chemfiles::Frame::new();
            reader.read(&mut frame).map_err(err)?;
            if frame.step() as u64 != (frame_index + 1) * spec.frequency
                || frame.size() != positions.len()
            {
                return Err("trajectory frame step or atom count mismatch".into());
            }
            let Some(chemfiles::Property::Double(time_ps)) = frame.get("time") else {
                return Err("trajectory frame lacks physical time".into());
            };
            let expected_ps = time / 1000.0;
            if !time_ps.is_finite()
                || (time_ps - expected_ps).abs() > 1e-8 + 1e-6 * expected_ps.abs()
            {
                return Err("trajectory frame time mismatch".into());
            }
            let frame_velocities = frame.velocities().ok_or("trajectory frame lacks velocities")?;
            if !frame
                .positions()
                .iter()
                .chain(frame_velocities.iter())
                .flatten()
                .all(|v| v.is_finite())
            {
                return Err("trajectory frame contains non-finite values".into());
            }
            let cell = frame.cell().matrix();
            for i in 0..3 {
                for j in 0..3 {
                    if source.variable_cell {
                        if !cell[i][j].is_finite()
                            || (i == j && cell[i][j] <= 0.0)
                            || (i != j && cell[i][j].abs() > 1e-10)
                        {
                            return Err(
                                "variable trajectory requires finite positive orthorhombic cells"
                                    .into(),
                            );
                        }
                        if !format_close(
                            cell[i][j],
                            saved_float(&bundle["frame_cells_bits"][frame_index as usize][i][j])?,
                        ) {
                            return Err(
                                "trajectory cell differs from captured per-frame cell".into()
                            );
                        }
                        if frame_index + 1 == nframes
                            && !format_close(
                                cell[i][j],
                                saved_float(&bundle["phase"]["cell_bits"][i][j])?,
                            )
                        {
                            return Err("final trajectory cell differs from captured cell".into());
                        }
                    } else if !format_close(
                        cell[i][j],
                        saved_float(&bundle["phase"]["cell_bits"][i][j])?,
                    ) {
                        return Err("trajectory cell differs from captured fixed cell".into());
                    }
                }
            }
            if let Some(cell) = wrapped_cell {
                let lengths = cell.lengths();
                for position in frame.positions() {
                    for axis in 0..3 {
                        let tolerance = 1e-5 * lengths[axis].max(1.0);
                        if position[axis] < -0.5 * lengths[axis] - tolerance
                            || position[axis] > 0.5 * lengths[axis] + tolerance
                        {
                            return Err(
                                "trajectory position is outside the recorded wrapped cell".into()
                            );
                        }
                    }
                }
            }
            if frame_index + 1 == nframes {
                for atom in 0..positions.len() {
                    let mut expected_position = Vector3D::new(
                        saved_float(&positions[atom][0])?,
                        saved_float(&positions[atom][1])?,
                        saved_float(&positions[atom][2])?,
                    );
                    if let Some(cell) = wrapped_cell {
                        cell.wrap_centered_orthorhombic(&mut expected_position).map_err(err)?;
                    }
                    for axis in 0..3 {
                        if !format_close(frame.positions()[atom][axis], expected_position[axis])
                            || !format_close(
                                frame_velocities[atom][axis],
                                1000.0 * saved_float(&velocities[atom][axis])?,
                            )
                        {
                            return Err("final trajectory frame differs from captured state".into());
                        }
                    }
                }
            }
            visit(&frame, time)?;
        }
        Ok(())
    }))
    .map_err(|_| "trajectory readback panicked".to_owned())?
}

fn verify_segment(
    path: &Path,
    spec: &TrajectorySpec,
    source: &Source,
    segment: &Json,
    bundle: &Json,
) -> Result<(), String> {
    walk_segment(path, spec, source, segment, bundle, |_, _| Ok(()))
}

pub(super) fn controlled_execution(
    attempt: &Path,
    record: &Json,
) -> Result<(Json, Json, Option<Json>), String> {
    let source = source_from_record(attempt, record, String::new(), true)?;
    let system = source.recipe.reconstruct(&source.topology, &source.coordinates).map_err(err)?;
    if source.variable_cell {
        let spec = source.trajectory.as_ref().ok_or("experimental trajectory is required")?;
        let path = attempt.join("outputs").join(&spec.name);
        let mut session = if source.larger_smoke {
            system.into_experimental_variable_smoke_session(
                &source.topology,
                &source.coordinates,
                source.settings,
                &source.bundle_sha256,
                source.velocity_temperature,
                source.velocity_seed,
            )
        } else {
            system.into_experimental_variable_session(
                &source.topology,
                &source.coordinates,
                source.settings,
                &source.bundle_sha256,
                source.velocity_temperature,
                source.velocity_seed,
            )
        }
        .map_err(err)?;
        let reservation =
            OpenOptions::new().write(true).create_new(true).open(&path).map_err(err)?;
        drop(reservation);
        let mut writer = TrajectoryBuilder::new().mode(OpenMode::Write).open(&path).map_err(err)?;
        let mut frame_cells = Vec::new();
        for _ in 0..(source.requested_steps / spec.frequency) {
            session.advance(spec.frequency).map_err(err)?;
            session.write_trajectory_frame(&mut writer).map_err(err)?;
            frame_cells.push(session.cell_bits().map_err(err)?);
        }
        drop(writer);
        File::open(&path).and_then(|file| file.sync_all()).map_err(err)?;
        let mut bundle = session.capture_json().map_err(err)?;
        bundle["frame_cells_bits"] = json!(frame_cells);
        let segment = segment_metadata(&path, spec, &source)?;
        verify_segment(&path, spec, &source, &segment, &bundle)?;
        let payload = json!({"version":if source.larger_smoke {6} else {5},"kind":"isolated-amber-capture", "velocity_source":"seeded-boltzmann", "clock_start_fs":0,
            "source":execution_identity(&source)?,"steps":source.requested_steps,
            "bundle":serde_json::to_string(&bundle).map_err(err)?,"segment":segment});
        let payload = serde_json::to_string(&payload).map_err(err)?;
        let envelope = json!({"version":1,"algorithm":"sha256","sha256":hash(payload.as_bytes()),"payload":payload});
        let time = saved_float(&bundle["phase"]["time_fs_bits"])?;
        let report = json!({"schema_version":1,"operation":"controlled-capture","status":"ok",
            "completed_steps":source.requested_steps,"physical_time_fs":time});
        return Ok((report, envelope, Some(segment)));
    }
    if source.trajectory.as_ref().is_some_and(|spec| spec.wrapped)
        && system.system().cell.shape() != CellShape::Orthorhombic
    {
        return Err("wrapped trajectory requires an orthorhombic cell".into());
    }
    let mut session = system
        .into_seeded_diagnostic_session(
            &source.topology,
            &source.coordinates,
            source.settings,
            &source.bundle_sha256,
            source.velocity_temperature,
            source.velocity_seed,
        )
        .map_err(err)?;
    let trajectory_path =
        source.trajectory.as_ref().map(|spec| attempt.join("outputs").join(&spec.name));
    if let (Some(spec), Some(path)) = (&source.trajectory, &trajectory_path) {
        // Reserve the name before handing it to the format writer, which opens
        // in replace mode. The attempt directory is private to this run.
        let reservation =
            OpenOptions::new().write(true).create_new(true).open(path).map_err(err)?;
        drop(reservation);
        let mut writer = TrajectoryBuilder::new().mode(OpenMode::Write).open(path).map_err(err)?;
        for _ in 0..(source.requested_steps / spec.frequency) {
            session.advance(spec.frequency).map_err(err)?;
            if spec.wrapped {
                session.write_centered_wrapped_trajectory_frame(&mut writer).map_err(err)?;
            } else {
                session.write_trajectory_frame(&mut writer).map_err(err)?;
            }
        }
        drop(writer);
        File::open(path).and_then(|file| file.sync_all()).map_err(err)?;
    } else {
        session.advance(source.requested_steps).map_err(err)?;
    }
    let capture = session.capture().map_err(err)?;
    let bundle = capture.bundle().to_json().map_err(err)?;
    let segment = if let (Some(spec), Some(path)) = (&source.trajectory, &trajectory_path) {
        let metadata = segment_metadata(path, spec, &source)?;
        let decoded: Json = serde_json::from_str(&bundle).map_err(err)?;
        verify_segment(path, spec, &source, &metadata, &decoded)?;
        Some(metadata)
    } else {
        None
    };
    let wrapped = source.trajectory.as_ref().is_some_and(|spec| spec.wrapped);
    let mut payload = json!({"version":if wrapped { 4 } else if segment.is_some() { 3 } else { 2 },"kind":"isolated-amber-capture", "velocity_source":"seeded-boltzmann", "clock_start_fs":0, "source":execution_identity(&source)?, "steps":source.requested_steps, "bundle":bundle});
    if let Some(metadata) = &segment {
        payload["segment"] = metadata.clone();
    }
    let payload = serde_json::to_string(&payload).map_err(err)?;
    let envelope = json!({"version":1,"algorithm":"sha256","sha256":hash(payload.as_bytes()),"payload":payload});
    let report = json!({"schema_version":1,"operation":"controlled-capture","status":"ok", "completed_steps":session.step().ok_or("diagnostic step is unknown")?, "physical_time_fs":session.time_fs().ok_or("diagnostic time is unknown")?});
    Ok((report, envelope, segment))
}

fn capture(args: &ArgMatches) -> Result<Json, String> {
    let source = source(Path::new(args.get_one::<String>("attempt").unwrap()))?;
    if source.variable_cell {
        return Err(
            "fresh fixed-cell diagnostics are unavailable for experimental variable-cell runs"
                .into(),
        );
    }
    let steps = *args.get_one::<u64>("steps").unwrap();
    let system = source.recipe.reconstruct(&source.topology, &source.coordinates).map_err(err)?;
    let mut session = system
        .into_diagnostic_session(
            &source.topology,
            &source.coordinates,
            source.settings,
            &source.bundle_sha256,
        )
        .map_err(err)?;
    session.advance(steps).map_err(err)?;
    let capture = session.capture().map_err(err)?;
    let bundle = capture.bundle().to_json().map_err(err)?;
    let payload = json!({"version":1,"kind":"fresh-amber-diagnostic", "velocity_source":"amber-inpcrd", "clock_start_fs":0, "source":identity(&source)?, "steps":steps, "bundle":bundle});
    let payload = serde_json::to_string(&payload).map_err(err)?;
    let envelope = json!({"version":1,"algorithm":"sha256","sha256":hash(payload.as_bytes()),"payload":payload});
    let requested = PathBuf::from(args.get_one::<String>("output").unwrap());
    let parent = requested
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let parent = fs::canonicalize(parent).map_err(err)?;
    let destination = parent.join(requested.file_name().ok_or("invalid output directory")?);
    fs::create_dir(&destination).map_err(err)?;
    File::open(&parent).and_then(|f| f.sync_all()).map_err(err)?;
    write_record(&destination, &envelope)?;
    Ok(
        json!({"capture":destination.join("record.json"),"input_bundle_sha256":source.bundle_sha256,"steps":steps}),
    )
}

struct VerifiedDiagnostic {
    source: Source,
    payload: Json,
    bundle: Json,
    steps: u64,
    pinned: bool,
    integrated: bool,
    capture_sha256: String,
}

fn verify_data(
    attempt: &Path,
    capture: &Path,
    expected_digest: Option<&str>,
) -> Result<VerifiedDiagnostic, String> {
    let source = source(attempt)?;
    let pinned = if let Some(expected) = expected_digest {
        if expected.len() != 64
            || !expected.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Err("record digest must be 64 lowercase hexadecimal characters".into());
        }
        if expected != source.record_sha256 {
            return Err("completed record differs from supplied digest".into());
        }
        true
    } else {
        false
    };
    let text = read_snapshot(capture, &mut 0)?;
    let capture_sha256 = hash(&text);
    let envelope: Json = serde_json::from_slice(&text).map_err(err)?;
    let payload = value_str(&envelope, "payload")?;
    if envelope["version"] != 1
        || envelope["algorithm"] != "sha256"
        || envelope["sha256"] != hash(payload.as_bytes())
    {
        return Err("invalid diagnostic capture envelope or checksum".into());
    }
    let payload: Json = serde_json::from_str(payload).map_err(err)?;
    if source.variable_cell
        && (envelope.as_object().map(|o| o.len()) != Some(4)
            || payload.as_object().map(|o| o.len()) != Some(8))
    {
        return Err("unsupported variable capture envelope or payload fields".into());
    }
    let integrated = (payload["version"] == 2
        || payload["version"] == 3
        || payload["version"] == 4
        || payload["version"] == 5
        || payload["version"] == 6)
        && payload["kind"] == "isolated-amber-capture";
    let expected_identity = if integrated {
        execution_identity(&source)?
    } else {
        identity(&source)?
    };
    let expected_velocity = if integrated {
        "seeded-boltzmann"
    } else {
        "amber-inpcrd"
    };
    if source.variable_cell != (payload["version"] == 5 || payload["version"] == 6)
        || (source.variable_cell && payload["version"] != if source.larger_smoke { 6 } else { 5 })
        || (!integrated && (payload["version"] != 1 || payload["kind"] != "fresh-amber-diagnostic"))
        || payload["velocity_source"] != expected_velocity
        || payload["clock_start_fs"] != 0
        || payload["source"] != expected_identity
    {
        return Err("diagnostic source metadata differs from verified run inputs".into());
    }
    let steps = payload["steps"]
        .as_u64()
        .filter(|v| *v <= gumol_input::AMBER_DIAGNOSTIC_MAX_STEPS)
        .ok_or("invalid diagnostic step count")?;
    if integrated {
        let attempt_directory = fs::canonicalize(attempt).map_err(err)?;
        let expected_path =
            fs::canonicalize(attempt_directory.join("capture.json")).map_err(err)?;
        let actual_path = fs::canonicalize(capture).map_err(err)?;
        let recorded_capture = source.record["capture"]["path"]
            .as_str()
            .ok_or("missing recorded capture path")?;
        if source.record["execution_mode"] != "controlled-capture"
            || source.record["exit_code"] != 0
            || source.record["result"]["status"] != "ok"
            || source.record["capture"]["kind"] != "isolated-amber-capture"
            || source.record["capture"]["version"] != payload["version"]
            || fs::canonicalize(recorded_capture).map_err(err)? != expected_path
            || expected_path.parent() != Some(attempt_directory.as_path())
            || expected_path != actual_path
            || source.record["capture"]["size"].as_u64() != Some(text.len() as u64)
            || source.record["capture"]["sha256"] != hash(&text)
            || source.record["completed_steps"].as_u64() != Some(steps)
            || source.record["result"]["completed_steps"].as_u64() != Some(steps)
            || source.requested_steps != steps
        {
            return Err("capture does not match the completed isolated run record".into());
        }
    }
    let bundle_text = value_str(&payload, "bundle")?;
    let bundle = if source.variable_cell {
        None
    } else {
        Some(UnconstrainedMdBundle::from_json(bundle_text)?)
    };
    let bundle_json: Json = serde_json::from_str(bundle_text).map_err(err)?;
    if bundle_json["phase"]["step"].as_str() != Some(&steps.to_string()) {
        return Err("capture step mismatch".into());
    }
    let mut time = 0.0;
    for _ in 0..steps {
        let next = time + source.settings.timestep_fs;
        if !next.is_finite() || next <= time {
            return Err("invalid diagnostic clock progression".into());
        }
        time = next;
    }
    if bundle_json["phase"]["time_fs_bits"].as_str() != Some(&format!("{:016x}", time.to_bits())) {
        return Err("capture time mismatch".into());
    }
    if integrated
        && (source.record["physical_time_fs"].as_f64().map(f64::to_bits) != Some(time.to_bits())
            || source.record["result"]["physical_time_fs"].as_f64().map(f64::to_bits)
                != Some(time.to_bits()))
    {
        return Err("capture time differs from completed run record".into());
    }
    if integrated {
        let outputs = source.record["outputs"].as_array().ok_or("missing run outputs")?;
        match (&source.trajectory, payload["version"].as_u64()) {
            (None, Some(2)) if outputs.is_empty() && payload.get("segment").is_none() => {}
            (Some(spec), Some(version))
                if outputs.len() == 1
                    && version
                        == if source.larger_smoke {
                            6
                        } else if source.variable_cell {
                            5
                        } else if spec.wrapped {
                            4
                        } else {
                            3
                        } =>
            {
                let output = &outputs[0];
                let segment =
                    payload.get("segment").ok_or("missing captured trajectory segment")?;
                let recorded_name = output["path"]
                    .as_str()
                    .and_then(|p| Path::new(p).file_name())
                    .and_then(|n| n.to_str());
                if recorded_name != Some(spec.name.as_str())
                    || !output["type"]
                        .as_str()
                        .is_some_and(|s| s.eq_ignore_ascii_case("trajectory"))
                    || output["size"] != segment["size"]
                    || output["sha256"] != segment["sha256"]
                    || output["segment"] != *segment
                {
                    return Err("run record and captured segment differ".into());
                }
                let path = attempt.join("outputs").join(&spec.name);
                let expected_path = fs::canonicalize(&path).map_err(err)?;
                let recorded_path =
                    output["path"].as_str().ok_or("missing recorded output path")?;
                let output_directory =
                    fs::canonicalize(path.parent().ok_or("invalid output directory")?)
                        .map_err(err)?;
                let attempt_directory = fs::canonicalize(attempt).map_err(err)?;
                if fs::canonicalize(recorded_path).map_err(err)? != expected_path
                    || output_directory != attempt_directory.join("outputs")
                    || expected_path.parent() != Some(output_directory.as_path())
                {
                    return Err(
                        "recorded trajectory path is outside the attempt output directory".into()
                    );
                }
                verify_segment(&path, spec, &source, segment, &bundle_json)?;
            }
            _ => return Err("trajectory configuration and captured segment differ".into()),
        }
    }
    let system = source.recipe.reconstruct(&source.topology, &source.coordinates).map_err(err)?;
    if system.system().size() == 0
        || system.system().size()
            > if source.larger_smoke {
                gumol_input::AMBER_VARIABLE_SMOKE_MAX_ATOMS
            } else {
                gumol_input::AMBER_DIAGNOSTIC_MAX_ATOMS
            }
        || system.system().cell.is_infinite()
    {
        return Err("system is outside the diagnostic limits".into());
    }
    let integrator = VelocityVerlet::new(source.settings.timestep_fs);
    let mut thermostat = CSVRThermostat::with_seed(
        source.settings.temperature_kelvin,
        source.settings.thermostat_tau_steps,
        source.settings.thermostat_seed,
    );
    if let Some(bundle) = bundle {
        system
            .verify_recovery_components(&bundle, &integrator, &thermostat, &source.bundle_sha256)
            .map_err(err)?;
    } else {
        let object = bundle_json.as_object().ok_or("invalid variable capture")?;
        if object.len() != 8
            || bundle_json["version"] != 1
            || bundle_json["kind"] != "experimental-variable-phase"
            || bundle_json["recipe_sha256"] != source.recipe.sha256().map_err(err)?
            || bundle_json["input_bundle_sha256"] != source.bundle_sha256
        {
            return Err("variable capture identity differs from source".into());
        }
        let constrained = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            VelocityVerlet::new(source.settings.timestep_fs)
                .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
                .constrained_degrees_of_freedom(system.system())
        }))
        .map_err(|_| "cannot reconstruct variable constraint policy")?;
        if constrained == 0
            || constrained >= 3 * system.system().size()
            || bundle_json["constraint_dof"].as_u64() != Some(constrained as u64)
        {
            return Err("variable capture constraints differ from reconstructed topology".into());
        }
        let phase = bundle_json["phase"].as_object().ok_or("missing variable phase")?;
        if phase.len() != 5 {
            return Err("unsupported variable phase fields".into());
        }
        for key in ["position_bits", "velocity_bits"] {
            let rows =
                bundle_json["phase"][key].as_array().ok_or("invalid variable phase vectors")?;
            if rows.len() != system.system().size() {
                return Err("variable phase atom count differs".into());
            }
            for row in rows {
                let values = row.as_array().ok_or("invalid variable phase vector")?;
                if values.len() != 3 {
                    return Err("invalid variable phase vector length".into());
                }
                for value in values {
                    let _ = saved_float(value)?;
                }
            }
        }
        let rows = bundle_json["phase"]["cell_bits"]
            .as_array()
            .ok_or("invalid variable phase cell")?;
        if rows.len() != 3 {
            return Err("invalid variable phase cell".into());
        }
        for (i, row) in rows.iter().enumerate() {
            let values = row.as_array().ok_or("invalid variable phase cell")?;
            if values.len() != 3 {
                return Err("invalid variable phase cell".into());
            }
            for (j, value) in values.iter().enumerate() {
                let value = saved_float(value)?;
                if (i == j && value <= 0.0) || (i != j && value.abs() > 1e-10) {
                    return Err("invalid variable phase orthorhombic cell".into());
                }
            }
        }
        let state = CSVRRandomState::from_json(&bundle_json["csvr_random_state"])?;
        thermostat.restore_random_state(&state)?;
    }
    Ok(VerifiedDiagnostic {
        source,
        payload,
        bundle: bundle_json,
        steps,
        pinned,
        integrated,
        capture_sha256,
    })
}

fn verify(args: &ArgMatches) -> Result<Json, String> {
    let verified = verify_data(
        Path::new(args.get_one::<String>("attempt").unwrap()),
        Path::new(args.get_one::<String>("capture").unwrap()),
        args.get_one::<String>("record-sha256").map(String::as_str),
    )?;
    let mut detail = json!({"input_bundle_sha256":verified.source.bundle_sha256,"record_sha256":verified.source.record_sha256,
        "record_digest_matched":verified.pinned,"capture_bound_to_record":verified.integrated,"steps":verified.steps,
        "verification":"integrity-and-component-consistency-only"});
    if verified.source.variable_cell {
        detail["component_scope"] =
            json!("experimental-variable-phase-and-csvr-settings; no integrator state or restart");
    }
    Ok(detail)
}

fn result(operation: &str, outcome: Result<Json, String>) -> ExitCode {
    match outcome {
        Ok(detail) => {
            println!(
                "{}",
                json!({"schema_version":1,"operation":operation,"status":"ok","detail":detail})
            );
            ExitCode::SUCCESS
        }
        Err(message) => {
            println!(
                "{}",
                json!({"schema_version":1,"operation":operation,"status":"error","message":message,"exit_code":3})
            );
            ExitCode::from(3)
        }
    }
}

pub fn capture_run(args: &ArgMatches) -> ExitCode {
    result("diagnostic-capture", capture(args))
}
pub fn verify_run(args: &ArgMatches) -> ExitCode {
    result("verify-diagnostic", verify(args))
}
