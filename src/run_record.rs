// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Restricted isolated MD attempts. This is not a study scheduler or checkpoint.

use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Component, Path, PathBuf};
use std::process::{Command, ExitCode, Stdio};

use chrono::Utc;
use clap::{Arg, ArgMatches};
use serde_json::{json, Value as Json};
use sha2::{Digest, Sha256};
use toml::{value::Table, Value};

#[path = "run_record/diagnostic.rs"]
mod diagnostic;
#[cfg_attr(
    test,
    allow(unused_imports, reason = "reexports are used by the CLI binary")
)]
pub use self::diagnostic::{
    analysis_command, analysis_run, capture_command, capture_run, verified_cell_series_command,
    verified_cell_series_run, verified_large_variable_cell_series_command,
    verified_large_variable_cell_series_run, verified_variable_cell_series_command,
    verified_variable_cell_series_run, verify_analysis_command, verify_analysis_run,
    verify_command, verify_run,
};

pub fn command() -> clap::Command {
    clap::Command::new("isolated-run")
        .about("Run a seeded MD smoke attempt in a new directory")
        .arg(Arg::new("input").required(true).value_name("INPUT.toml"))
        .arg(Arg::new("attempt").long("attempt").required(true).value_name("NEW_DIRECTORY"))
        .arg(Arg::new("run-id").long("run-id").required(true))
        .arg(Arg::new("attempt-id").long("attempt-id").required(true))
        .arg(
            Arg::new("capture-final")
                .long("capture-final")
                .action(clap::ArgAction::SetTrue)
                .help(
                    "Run the bounded Amber diagnostic in this attempt and capture its final state",
                ),
        )
        .arg(
            Arg::new("wrap-trajectory")
                .long("wrap-trajectory")
                .action(clap::ArgAction::SetTrue)
                .requires("capture-final")
                .help("Write atom-wise centered orthorhombic images to the controlled TRR"),
        )
        .arg(
            Arg::new("experimental-variable-cell")
                .long("experimental-variable-cell")
                .action(clap::ArgAction::SetTrue)
                .requires("capture-final")
                .conflicts_with("wrap-trajectory")
                .help("Use the bounded experimental constrained Amber pressure-coupling profile"),
        )
        .arg(
            Arg::new("experimental-variable-cell-large-smoke")
                .long("experimental-variable-cell-large-smoke")
                .action(clap::ArgAction::SetTrue)
                .requires("capture-final")
                .conflicts_with("wrap-trajectory")
                .conflicts_with("experimental-variable-cell")
                .help("Use the separately bounded larger Amber variable-cell engineering smoke profile"),
        )
}

fn err(message: impl std::fmt::Display) -> String {
    message.to_string()
}

fn digest(path: &Path) -> Result<(u64, String), String> {
    let mut file = File::open(path).map_err(err)?;
    let mut hasher = Sha256::new();
    let mut size = 0u64;
    let mut buffer = [0; 65536];
    loop {
        let n = file.read(&mut buffer).map_err(err)?;
        if n == 0 {
            break;
        }
        size += n as u64;
        hasher.update(&buffer[..n]);
    }
    Ok((size, format!("{:x}", hasher.finalize())))
}

#[derive(Clone)]
struct FileIdentity {
    path: PathBuf,
    size: u64,
    sha256: String,
}

impl FileIdentity {
    fn capture(path: &Path) -> Result<Self, String> {
        let (size, sha256) = digest(path)?;
        Ok(Self {
            path: path.to_owned(),
            size,
            sha256,
        })
    }

    fn verify(&self) -> Result<(), String> {
        let (size, sha256) = digest(&self.path)
            .map_err(|error| format!("cannot verify '{}': {error}", self.path.display()))?;
        if size != self.size || sha256 != self.sha256 {
            return Err(format!("tracked file changed: '{}'", self.path.display()));
        }
        Ok(())
    }
}

fn verify_identities(identities: &[FileIdentity]) -> Result<(), String> {
    for identity in identities {
        identity.verify()?;
    }
    Ok(())
}

fn verify_stage(identities: &[FileIdentity], record: &mut Json, stage: &str) -> Result<(), String> {
    verify_identities(identities)?;
    record["input_verification"][stage] = json!("verified");
    Ok(())
}

// Hash a canonical list of role, byte count and content digest. Paths outside
// the attempt are deliberately excluded from the identity, but the executable
// bytes and exact generated configuration are included.
fn input_bundle(identities: &[FileIdentity], inputs_dir: &Path) -> Result<Json, String> {
    let (executable, inputs) = identities.split_first().ok_or("missing executable identity")?;
    let mut entries = vec![("executable".to_owned(), executable.size, executable.sha256.clone())];
    for input in inputs {
        if input.path.parent() != Some(inputs_dir) {
            return Err("input bundle contains a file outside the input directory".into());
        }
        let name = input
            .path
            .file_name()
            .and_then(|name| name.to_str())
            .ok_or("invalid snapshot filename")?;
        entries.push((format!("inputs/{name}"), input.size, input.sha256.clone()));
    }
    entries.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    if entries.windows(2).any(|pair| pair[0].0 == pair[1].0) {
        return Err("duplicate input bundle role".into());
    }
    let mut digest = Sha256::new();
    digest.update(b"gumol-run-input-bundle-v1\0");
    digest.update((entries.len() as u64).to_le_bytes());
    for (role, size, sha256) in &entries {
        digest.update((role.len() as u64).to_le_bytes());
        digest.update(role.as_bytes());
        digest.update(size.to_le_bytes());
        digest.update(sha256.as_bytes());
    }
    let components: Vec<_> = entries
        .into_iter()
        .map(|(role, size, sha256)| json!({"role":role,"size":size,"sha256":sha256}))
        .collect();
    Ok(
        json!({"version":1,"algorithm":"sha256","sha256":format!("{:x}", digest.finalize()),"components":components}),
    )
}

fn write_record(dir: &Path, record: &Json) -> Result<(), String> {
    let temporary = dir.join("record.json.tmp");
    let mut file = OpenOptions::new().write(true).create_new(true).open(&temporary).map_err(err)?;
    serde_json::to_writer_pretty(&mut file, record).map_err(err)?;
    file.write_all(b"\n").map_err(err)?;
    file.sync_all().map_err(err)?;
    fs::rename(&temporary, dir.join("record.json")).map_err(err)?;
    File::open(dir).and_then(|f| f.sync_all()).map_err(err)?;
    Ok(())
}

// Publish a new capture without replacing an existing file. The record remains
// incomplete if publication or directory synchronization fails.
fn write_capture(dir: &Path, capture: &Json) -> Result<FileIdentity, String> {
    let temporary = dir.join("capture.json.tmp");
    let destination = dir.join("capture.json");
    let mut expected = serde_json::to_vec(capture).map_err(err)?;
    expected.push(b'\n');
    let expected_hash = format!("{:x}", Sha256::digest(&expected));
    let mut file = OpenOptions::new().write(true).create_new(true).open(&temporary).map_err(err)?;
    file.write_all(&expected).map_err(err)?;
    file.sync_all().map_err(err)?;
    fs::hard_link(&temporary, &destination).map_err(err)?;
    fs::remove_file(&temporary).map_err(err)?;
    File::open(dir).and_then(|file| file.sync_all()).map_err(err)?;
    let identity = FileIdentity::capture(&destination)?;
    if identity.size != expected.len() as u64 || identity.sha256 != expected_hash {
        return Err("published capture differs from the session's capture bytes".into());
    }
    Ok(identity)
}

fn snapshot(source: &Path, dest: &Path) -> Result<(Json, FileIdentity), String> {
    let source = fs::canonicalize(source).map_err(err)?;
    let mut input = File::open(&source).map_err(err)?;
    let mut output = OpenOptions::new().write(true).create_new(true).open(dest).map_err(err)?;
    std::io::copy(&mut input, &mut output).map_err(err)?;
    output.sync_all().map_err(err)?;
    let identity = FileIdentity::capture(dest)?;
    Ok((
        json!({"source":source, "snapshot":dest, "size":identity.size, "sha256":identity.sha256}),
        identity,
    ))
}

fn one_table<'a>(root: &'a mut Table, key: &str) -> Result<&'a mut Table, String> {
    let values = root
        .get_mut(key)
        .and_then(Value::as_array_mut)
        .ok_or_else(|| format!("{key} must be an array"))?;
    if values.len() != 1 {
        return Err(format!("{key} must contain exactly one table"));
    }
    values[0].as_table_mut().ok_or_else(|| format!("invalid {key} table"))
}

fn seed(table: &Table, field: &str) -> Result<i64, String> {
    table
        .get("seed")
        .and_then(Value::as_integer)
        .filter(|v| *v >= 0)
        .ok_or_else(|| format!("{field} requires an explicit nonnegative seed"))
}

fn safe_filename(name: &str) -> bool {
    let mut parts = Path::new(name).components();
    matches!(parts.next(), Some(Component::Normal(_))) && parts.next().is_none()
}

fn require_analysis_finalized(path: &Path) -> Result<(), String> {
    const MARKER: &[u8] = b"# gumol analysis end\n";
    let file = File::open(path).map_err(err)?;
    let mut reader = BufReader::new(file);
    let mut line = Vec::new();
    let mut marker_count = 0;
    let mut last_was_marker = false;
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line).map_err(err)? == 0 {
            break;
        }
        last_was_marker = line == MARKER;
        if last_was_marker {
            marker_count += 1;
        }
    }
    if marker_count != 1 || !last_was_marker {
        return Err(format!(
            "analysis report '{}' lacks a unique finalization marker",
            path.display()
        ));
    }
    Ok(())
}

fn execute(args: &ArgMatches) -> Result<Json, String> {
    let capture_final = args.get_flag("capture-final");
    let wrap_trajectory = args.get_flag("wrap-trajectory");
    let larger_smoke = args.get_flag("experimental-variable-cell-large-smoke");
    let variable_cell = args.get_flag("experimental-variable-cell") || larger_smoke;
    let input = fs::canonicalize(args.get_one::<String>("input").unwrap()).map_err(err)?;
    let attempt = PathBuf::from(args.get_one::<String>("attempt").unwrap());
    let parent = attempt.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let parent = fs::canonicalize(parent).map_err(err)?;
    let name = attempt.file_name().ok_or("invalid attempt path")?;
    let attempt = parent.join(name);
    let original = fs::read_to_string(&input).map_err(err)?;
    let mut root: Table = toml::from_str(&original).map_err(err)?;
    for key in root.keys() {
        if !["input", "systems", "simulations", "force_capping"].contains(&key.as_str()) {
            return Err(format!("unsupported top-level section '{key}' in isolated MD runner"));
        }
    }
    // A closed subset prevents unsupported readers and destinations escaping the attempt.
    let system = one_table(&mut root, "systems")?;
    if system.contains_key("topology") {
        return Err("external trajectory topology is not supported".into());
    }
    let velocities = system
        .get("velocities")
        .and_then(Value::as_table)
        .ok_or("seeded velocities are required")?;
    if velocities.get("init").and_then(Value::as_str).is_none() {
        return Err("velocity initialization is required".into());
    }
    let velocity_seed = seed(velocities, "velocities")?;
    let simulation = one_table(&mut root, "simulations")?;
    let steps = simulation
        .get("nsteps")
        .and_then(Value::as_integer)
        .filter(|v| *v > 0)
        .ok_or("nsteps must be positive")?;
    let propagator = simulation
        .get("propagator")
        .and_then(Value::as_table)
        .ok_or("missing propagator")?;
    if propagator.get("type").and_then(Value::as_str) != Some("MolecularDynamics") {
        return Err("only molecular dynamics is supported".into());
    }
    let thermostat = propagator
        .get("thermostat")
        .and_then(Value::as_table)
        .ok_or("seeded CSVR thermostat required")?;
    if thermostat.get("type").and_then(Value::as_str) != Some("CSVR") {
        return Err("seeded CSVR thermostat required".into());
    }
    let thermostat_seed = seed(thermostat, "thermostat")?;
    if velocity_seed == thermostat_seed {
        return Err("velocity and thermostat seeds must differ".into());
    }
    let mut output_names: Vec<(String, String)> = Vec::new();
    if let Some(outputs) = simulation.get_mut("outputs") {
        for output in outputs.as_array_mut().ok_or("outputs must be an array")? {
            let table = output.as_table_mut().ok_or("invalid output")?;
            let kind = table
                .get("type")
                .and_then(Value::as_str)
                .ok_or("output type required")?
                .to_owned();
            if kind.eq_ignore_ascii_case("analysis")
                && table.get("selections").and_then(Value::as_str).is_none()
            {
                return Err("analysis output requires a selections file".into());
            }
            let name = table
                .get("file")
                .and_then(Value::as_str)
                .ok_or("output file required")?
                .to_owned();
            if !safe_filename(&name) || output_names.iter().any(|(previous, _)| previous == &name) {
                return Err("output names must be distinct plain filenames".into());
            }
            if capture_final {
                if !output_names.is_empty()
                    || !kind.eq_ignore_ascii_case("trajectory")
                    || !name.to_ascii_lowercase().ends_with(".trr")
                    || table
                        .keys()
                        .any(|key| !["type", "file", "frequency"].contains(&key.as_str()))
                {
                    return Err("controlled capture supports only one TRR trajectory output".into());
                }
                let frequency = match table.get("frequency") {
                    Some(value) => value
                        .as_integer()
                        .filter(|value| *value > 0)
                        .ok_or("trajectory frequency must be positive")?,
                    None => 1,
                };
                if steps % frequency != 0 {
                    return Err("trajectory frequency must divide the requested steps".into());
                }
            }
            table.insert("file".into(), Value::String(format!("outputs/{name}")));
            output_names.push((name, kind));
        }
    }
    if wrap_trajectory && output_names.len() != 1 {
        return Err("wrapped trajectory mode requires one controlled TRR output".into());
    }
    if variable_cell && output_names.len() != 1 {
        return Err("experimental variable-cell capture requires one controlled TRR output".into());
    }
    if larger_smoke && steps as u64 > gumol_input::AMBER_VARIABLE_SMOKE_MAX_STEPS {
        return Err("larger variable-cell smoke step limit exceeded".into());
    }
    if capture_final && !larger_smoke && steps as u64 > gumol_input::AMBER_DIAGNOSTIC_MAX_STEPS {
        return Err("controlled capture step limit exceeded".into());
    }
    let exe = std::env::current_exe().and_then(fs::canonicalize).map_err(err)?;
    let executable_identity = FileIdentity::capture(&exe)?;
    fs::create_dir(&attempt).map_err(err)?;
    File::open(&parent).and_then(|f| f.sync_all()).map_err(err)?;
    fs::create_dir(attempt.join("inputs")).map_err(err)?;
    fs::create_dir(attempt.join("outputs")).map_err(err)?;
    let mut record = json!({"schema_version":1,"kind":"smoke","run_id":args.get_one::<String>("run-id").unwrap(),"attempt_id":args.get_one::<String>("attempt-id").unwrap(),"state":"prepared","created_at":Utc::now().to_rfc3339(),"requested_steps":steps,"completed_steps":null,"physical_time_fs":null,"physical_time_semantics":"duration of this invocation", "velocity_seed":velocity_seed,"thermostat_seed":thermostat_seed,"seed_assignment":"provided in simulation input; uniqueness across attempts is not checked", "velocity_rng":"rand_xorshift 0.3", "thermostat_rng":"rand_xorshift 0.3", "executable":{"path":exe,"size":executable_identity.size,"sha256":executable_identity.sha256,"version":gumol::VERSION,"features":{"gpu":cfg!(feature="gpu"),"pme":cfg!(feature="pme")},"source_revision":null},"inputs":[],"outputs":[],"input_verification":{"before_validation":null,"after_validation":null,"before_execution":null,"after_execution":null,"before_completion":null},"failure":null});
    if wrap_trajectory {
        record["schema_version"] = json!(2);
        record["trajectory_representation"] = json!("centered-orthorhombic-atom-v1");
    }
    if larger_smoke {
        record["schema_version"] = json!(4);
        record["experimental_variable_cell"] = diagnostic::larger_variable_smoke_profile();
    } else if variable_cell {
        record["schema_version"] = json!(3);
        record["experimental_variable_cell"] = diagnostic::variable_profile();
    }
    if capture_final {
        record["execution_mode"] = json!("controlled-capture");
        record["capture"] = Json::Null;
    }
    write_record(&attempt, &record)?;
    let result = (|| -> Result<(), String> {
        let inputs = record["inputs"].as_array_mut().unwrap();
        let mut identities = vec![executable_identity];
        let (original_snapshot, original_identity) =
            snapshot(&input, &attempt.join("inputs/original.toml"))?;
        if original_snapshot["sha256"] != format!("{:x}", Sha256::digest(original.as_bytes())) {
            return Err("input changed while preparing the attempt".into());
        }
        inputs.push(original_snapshot);
        identities.push(original_identity);
        let system = one_table(&mut root, "systems")?;
        for key in ["file", "potentials", "amber_prmtop", "amber_inpcrd"] {
            if let Some(value) = system.get_mut(key) {
                let path = value.as_str().ok_or_else(|| format!("{key} must be a string"))?;
                let path = input.parent().unwrap().join(path);
                let ext = path.extension().and_then(|v| v.to_str()).unwrap_or("");
                let name = format!("{key}.{ext}");
                let (metadata, identity) = snapshot(&path, &attempt.join("inputs").join(&name))?;
                inputs.push(metadata);
                identities.push(identity);
                *value = Value::String(name);
            }
        }
        let simulation = one_table(&mut root, "simulations")?;
        if let Some(outputs) = simulation.get_mut("outputs") {
            for (index, output) in
                outputs.as_array_mut().ok_or("outputs must be an array")?.iter_mut().enumerate()
            {
                let table = output.as_table_mut().ok_or("invalid output")?;
                if output_names[index].1.eq_ignore_ascii_case("analysis") {
                    let value =
                        table.get_mut("selections").ok_or("analysis selections required")?;
                    let path = value.as_str().ok_or("analysis selections must be a path")?;
                    let source = input.parent().unwrap().join(path);
                    let name = format!("analysis-{index}.toml");
                    let (metadata, identity) =
                        snapshot(&source, &attempt.join("inputs").join(&name))?;
                    inputs.push(metadata);
                    identities.push(identity);
                    *value = Value::String(name);
                }
            }
        }
        let config = toml::to_string(&root).map_err(err)?;
        let generated = attempt.join("inputs/simulation.toml");
        let mut file =
            OpenOptions::new().write(true).create_new(true).open(&generated).map_err(err)?;
        file.write_all(config.as_bytes()).map_err(err)?;
        file.sync_all().map_err(err)?;
        let generated_identity = FileIdentity::capture(&generated)?;
        record["generated_input"] = json!({"path":generated,"size":generated_identity.size,"sha256":generated_identity.sha256});
        identities.push(generated_identity);
        record["input_bundle"] = input_bundle(&identities, &attempt.join("inputs"))?;
        if larger_smoke {
            let system = one_table(&mut root, "systems")?;
            let name = system
                .get("amber_inpcrd")
                .and_then(Value::as_str)
                .filter(|name| safe_filename(name) && name.starts_with("amber_inpcrd."))
                .ok_or("larger variable-cell smoke requires an Amber coordinate snapshot")?;
            let path = attempt.join("inputs").join(name);
            if fs::metadata(&path).map_err(err)?.len() > 128 * 1024 * 1024 {
                return Err("Amber coordinate snapshot exceeds the preflight size limit".into());
            }
            let coordinates = fs::read(path).map_err(err)?;
            gumol_input::validate_amber_variable_smoke_budget(&coordinates, steps as u64)
                .map_err(err)?;
        }
        File::open(attempt.join("inputs")).and_then(|f| f.sync_all()).map_err(err)?;
        write_record(&attempt, &record)?;
        verify_stage(&identities, &mut record, "before_validation")?;
        let validation = Command::new(&exe)
            .current_dir(&attempt)
            .args(["--validate", "--output-format", "json"])
            .arg(&generated)
            .output()
            .map_err(err)?;
        record["validation"] = json!({"exit_code":validation.status.code(),"stdout":String::from_utf8_lossy(&validation.stdout),"stderr":String::from_utf8_lossy(&validation.stderr)});
        verify_stage(&identities, &mut record, "after_validation")?;
        if !validation.status.success() {
            return Err(format!(
                "validation failed: {}",
                String::from_utf8_lossy(&validation.stdout)
            ));
        }
        record["state"] = json!("running");
        record["started_at"] = json!(Utc::now().to_rfc3339());
        write_record(&attempt, &record)?;
        let mut stdout = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(attempt.join("stdout.json"))
            .map_err(err)?;
        let stderr = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(attempt.join("stderr.log"))
            .map_err(err)?;
        verify_stage(&identities, &mut record, "before_execution")?;
        let mut capture_identity = None;
        let mut segment = None;
        let (report, success) = if capture_final {
            let (report, capture, captured_segment) =
                diagnostic::controlled_execution(&attempt, &record)?;
            segment = captured_segment;
            verify_stage(&identities, &mut record, "after_execution")?;
            let identity = write_capture(&attempt, &capture)?;
            record["capture"] = json!({"path":identity.path,"size":identity.size,"sha256":identity.sha256,"kind":"isolated-amber-capture","version":if larger_smoke {6} else if variable_cell {5} else if wrap_trajectory {4} else if segment.is_some() {3} else {2}});
            capture_identity = Some(identity);
            serde_json::to_writer(&mut stdout, &report).map_err(err)?;
            stdout.write_all(b"\n").map_err(err)?;
            record["exit_code"] = json!(0);
            (report, true)
        } else {
            let status = Command::new(&exe)
                .current_dir(&attempt)
                .args(["--output-format", "json"])
                .arg(&generated)
                .stdout(Stdio::from(stdout))
                .stderr(Stdio::from(stderr))
                .status()
                .map_err(err)?;
            record["exit_code"] = json!(status.code());
            verify_stage(&identities, &mut record, "after_execution")?;
            let report: Json =
                serde_json::from_slice(&fs::read(attempt.join("stdout.json")).map_err(err)?)
                    .map_err(err)?;
            (report, status.success())
        };
        record["result"] = report.clone();
        if !success || report["status"] != "ok" {
            return Err("simulation process failed; see result and stderr.log".into());
        }
        let completed = report["completed_steps"].as_u64().ok_or("missing completed steps")?;
        record["completed_steps"] = json!(completed);
        record["physical_time_fs"] = report["physical_time_fs"].clone();
        if completed != steps as u64 {
            return Err("simulation stopped before the requested step count".into());
        }
        let mut segment_identity = None;
        for (name, kind) in &output_names {
            let path = attempt.join("outputs").join(name);
            let file = File::open(&path).map_err(err)?;
            file.sync_all().map_err(err)?;
            if kind.eq_ignore_ascii_case("analysis") {
                require_analysis_finalized(&path)?;
            }
            let (size, hash) = digest(&path)?;
            let mut output = json!({"path":path,"type":kind,"size":size,"sha256":hash});
            if let Some(metadata) = &segment {
                if metadata["size"].as_u64() != Some(size)
                    || metadata["sha256"].as_str() != Some(&hash)
                {
                    return Err("trajectory changed after capture".into());
                }
                output["segment"] = metadata.clone();
                segment_identity = Some(FileIdentity {
                    path: path.clone(),
                    size,
                    sha256: hash,
                });
            }
            record["outputs"].as_array_mut().unwrap().push(output);
        }
        for name in ["stdout.json", "stderr.log"] {
            File::open(attempt.join(name)).and_then(|f| f.sync_all()).map_err(err)?;
        }
        File::open(attempt.join("outputs")).and_then(|f| f.sync_all()).map_err(err)?;
        verify_stage(&identities, &mut record, "before_completion")?;
        if let Some(identity) = capture_identity {
            identity.verify()?;
        }
        if let Some(identity) = segment_identity {
            identity.verify()?;
        }
        record["state"] = json!("completed");
        Ok(())
    })();
    if let Err(message) = result {
        record["state"] = json!("failed");
        record["failure"] = json!(message);
    }
    record["finished_at"] = json!(Utc::now().to_rfc3339());
    write_record(&attempt, &record)?;
    Ok(record)
}

pub fn run(args: &ArgMatches) -> ExitCode {
    match execute(args) {
        Ok(record) => {
            let success = record["state"] == "completed";
            println!(
                "{}",
                json!({"schema_version":1,"operation":"isolated-run","status":if success {"ok"} else {"error"},"record":record})
            );
            if success {
                ExitCode::SUCCESS
            } else {
                ExitCode::from(4)
            }
        }
        Err(message) => {
            println!(
                "{}",
                json!({"schema_version":1,"operation":"isolated-run","status":"error","message":message,"exit_code":3})
            );
            ExitCode::from(3)
        }
    }
}

#[cfg(test)]
mod identity_tests {
    use super::*;

    #[test]
    fn capture_publication_never_replaces_an_existing_file() {
        let dir = tempfile::tempdir().unwrap();
        let capture = json!({"example":"capture"});
        let first = write_capture(dir.path(), &capture).unwrap();
        first.verify().unwrap();
        let original = fs::read(dir.path().join("capture.json")).unwrap();
        assert!(write_capture(dir.path(), &json!({"example":"replacement"})).is_err());
        assert_eq!(fs::read(dir.path().join("capture.json")).unwrap(), original);
    }

    #[test]
    fn verifies_file_bytes_and_rejects_same_length_changes_or_missing_files() {
        let dir = tempfile::tempdir().unwrap();
        let first = dir.path().join("structure");
        let second = dir.path().join("force-field");
        fs::write(&first, b"first").unwrap();
        fs::write(&second, b"second").unwrap();
        let expected = vec![
            FileIdentity::capture(&first).unwrap(),
            FileIdentity::capture(&second).unwrap(),
        ];
        verify_identities(&expected).unwrap();
        fs::write(&second, b"SECOND").unwrap();
        assert!(verify_identities(&expected).unwrap_err().contains("changed"));
        fs::write(&second, b"second").unwrap();
        verify_identities(&expected).unwrap();
        fs::remove_file(&first).unwrap();
        assert!(verify_identities(&expected).unwrap_err().contains("cannot verify"));
    }

    #[test]
    fn snapshot_records_the_copied_bytes() {
        let dir = tempfile::tempdir().unwrap();
        let source = dir.path().join("input");
        let target = dir.path().join("snapshot");
        fs::write(&source, b"original").unwrap();
        let (metadata, identity) = snapshot(&source, &target).unwrap();
        assert_eq!(metadata["size"], 8);
        assert_eq!(metadata["sha256"], identity.sha256);
        fs::write(&source, b"changed!").unwrap();
        identity.verify().unwrap();
        fs::write(&target, b"changed!").unwrap();
        assert!(identity.verify().is_err());
    }

    #[test]
    fn failed_verification_does_not_mark_the_phase_verified() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("force-field");
        fs::write(&path, b"original").unwrap();
        let identities = vec![FileIdentity::capture(&path).unwrap()];
        let mut record =
            json!({"input_verification":{"before_validation":null,"after_validation":null}});
        verify_stage(&identities, &mut record, "before_validation").unwrap();
        fs::write(&path, b"changed!").unwrap();
        assert!(verify_stage(&identities, &mut record, "after_validation").is_err());
        assert_eq!(record["input_verification"]["before_validation"], "verified");
        assert!(record["input_verification"]["after_validation"].is_null());
    }

    #[test]
    fn input_bundle_is_canonical_and_sensitive_to_content_and_role() {
        let dir = tempfile::tempdir().unwrap();
        let inputs = dir.path().join("inputs");
        fs::create_dir(&inputs).unwrap();
        let exe = dir.path().join("executable");
        let alpha = inputs.join("alpha");
        let config = inputs.join("simulation.toml");
        fs::write(&exe, b"exe").unwrap();
        fs::write(&alpha, b"a").unwrap();
        fs::write(&config, b"cfg").unwrap();
        let executable = FileIdentity::capture(&exe).unwrap();
        let first = FileIdentity::capture(&alpha).unwrap();
        let second = FileIdentity::capture(&config).unwrap();
        let one =
            input_bundle(&[executable.clone(), first.clone(), second.clone()], &inputs).unwrap();
        let reversed =
            input_bundle(&[executable.clone(), second.clone(), first.clone()], &inputs).unwrap();
        assert_eq!(one, reversed);
        assert_eq!(
            one["sha256"],
            "c0703df0ac2c083ddf1d788313f68b3e8ac1663e85eaba13706f18d260821b9d"
        );
        fs::write(&alpha, b"b").unwrap();
        let changed = FileIdentity::capture(&alpha).unwrap();
        let other = input_bundle(&[executable.clone(), changed, second], &inputs).unwrap();
        assert_ne!(one["sha256"], other["sha256"]);
        assert!(input_bundle(&[executable.clone(), first.clone(), first], &inputs).is_err());
        assert!(input_bundle(&[executable.clone(), executable], &inputs).is_err());
    }
}
