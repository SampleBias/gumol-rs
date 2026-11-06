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

pub fn command() -> clap::Command {
    clap::Command::new("isolated-run")
        .about("Run a seeded MD smoke attempt in a new directory")
        .arg(Arg::new("input").required(true).value_name("INPUT.toml"))
        .arg(Arg::new("attempt").long("attempt").required(true).value_name("NEW_DIRECTORY"))
        .arg(Arg::new("run-id").long("run-id").required(true))
        .arg(Arg::new("attempt-id").long("attempt-id").required(true))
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

fn snapshot(source: &Path, dest: &Path) -> Result<Json, String> {
    let source = fs::canonicalize(source).map_err(err)?;
    let mut input = File::open(&source).map_err(err)?;
    let mut output = OpenOptions::new().write(true).create_new(true).open(dest).map_err(err)?;
    std::io::copy(&mut input, &mut output).map_err(err)?;
    output.sync_all().map_err(err)?;
    let (size, hash) = digest(dest)?;
    Ok(json!({"source":source, "snapshot":dest, "size":size, "sha256":hash}))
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
            table.insert("file".into(), Value::String(format!("outputs/{name}")));
            output_names.push((name, kind));
        }
    }
    let exe = std::env::current_exe().and_then(fs::canonicalize).map_err(err)?;
    let (exe_size, exe_hash) = digest(&exe)?;
    fs::create_dir(&attempt).map_err(err)?;
    File::open(&parent).and_then(|f| f.sync_all()).map_err(err)?;
    fs::create_dir(attempt.join("inputs")).map_err(err)?;
    fs::create_dir(attempt.join("outputs")).map_err(err)?;
    let mut record = json!({"schema_version":1,"kind":"smoke","run_id":args.get_one::<String>("run-id").unwrap(),"attempt_id":args.get_one::<String>("attempt-id").unwrap(),"state":"prepared","created_at":Utc::now().to_rfc3339(),"requested_steps":steps,"completed_steps":null,"physical_time_fs":null,"physical_time_semantics":"duration of this invocation", "velocity_seed":velocity_seed,"thermostat_seed":thermostat_seed,"seed_assignment":"provided in simulation input; uniqueness across attempts is not checked", "velocity_rng":"rand_xorshift 0.3", "thermostat_rng":"rand_xorshift 0.3", "executable":{"path":exe,"size":exe_size,"sha256":exe_hash,"version":gumol::VERSION,"features":{"gpu":cfg!(feature="gpu"),"pme":cfg!(feature="pme")},"source_revision":null},"inputs":[],"outputs":[],"failure":null});
    write_record(&attempt, &record)?;
    let result = (|| -> Result<(), String> {
        let inputs = record["inputs"].as_array_mut().unwrap();
        let original_snapshot = snapshot(&input, &attempt.join("inputs/original.toml"))?;
        if original_snapshot["sha256"] != format!("{:x}", Sha256::digest(original.as_bytes())) {
            return Err("input changed while preparing the attempt".into());
        }
        inputs.push(original_snapshot);
        let system = one_table(&mut root, "systems")?;
        for key in ["file", "potentials", "amber_prmtop", "amber_inpcrd"] {
            if let Some(value) = system.get_mut(key) {
                let path = value.as_str().ok_or_else(|| format!("{key} must be a string"))?;
                let path = input.parent().unwrap().join(path);
                let ext = path.extension().and_then(|v| v.to_str()).unwrap_or("");
                let name = format!("{key}.{ext}");
                inputs.push(snapshot(&path, &attempt.join("inputs").join(&name))?);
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
                    inputs.push(snapshot(&source, &attempt.join("inputs").join(&name))?);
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
        let (size, hash) = digest(&generated)?;
        record["generated_input"] = json!({"path":generated,"size":size,"sha256":hash});
        File::open(attempt.join("inputs")).and_then(|f| f.sync_all()).map_err(err)?;
        write_record(&attempt, &record)?;
        let validation = Command::new(&exe)
            .current_dir(&attempt)
            .args(["--validate", "--output-format", "json"])
            .arg(&generated)
            .output()
            .map_err(err)?;
        record["validation"] = json!({"exit_code":validation.status.code(),"stdout":String::from_utf8_lossy(&validation.stdout),"stderr":String::from_utf8_lossy(&validation.stderr)});
        if !validation.status.success() {
            return Err(format!(
                "validation failed: {}",
                String::from_utf8_lossy(&validation.stdout)
            ));
        }
        record["state"] = json!("running");
        record["started_at"] = json!(Utc::now().to_rfc3339());
        write_record(&attempt, &record)?;
        let stdout = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(attempt.join("stdout.json"))
            .map_err(err)?;
        let stderr = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(attempt.join("stderr.log"))
            .map_err(err)?;
        let status = Command::new(&exe)
            .current_dir(&attempt)
            .args(["--output-format", "json"])
            .arg(&generated)
            .stdout(Stdio::from(stdout))
            .stderr(Stdio::from(stderr))
            .status()
            .map_err(err)?;
        record["exit_code"] = json!(status.code());
        let report: Json =
            serde_json::from_slice(&fs::read(attempt.join("stdout.json")).map_err(err)?)
                .map_err(err)?;
        record["result"] = report.clone();
        if !status.success() || report["status"] != "ok" {
            return Err("simulation process failed; see result and stderr.log".into());
        }
        let completed = report["completed_steps"].as_u64().ok_or("missing completed steps")?;
        record["completed_steps"] = json!(completed);
        record["physical_time_fs"] = report["physical_time_fs"].clone();
        if completed != steps as u64 {
            return Err("simulation stopped before the requested step count".into());
        }
        for (name, kind) in &output_names {
            let path = attempt.join("outputs").join(name);
            let file = File::open(&path).map_err(err)?;
            file.sync_all().map_err(err)?;
            if kind.eq_ignore_ascii_case("analysis") {
                require_analysis_finalized(&path)?;
            }
            let (size, hash) = digest(&path)?;
            record["outputs"]
                .as_array_mut()
                .unwrap()
                .push(json!({"path":path,"type":kind,"size":size,"sha256":hash}));
        }
        for name in ["stdout.json", "stderr.log"] {
            File::open(attempt.join(name)).and_then(|f| f.sync_all()).map_err(err)?;
        }
        File::open(attempt.join("outputs")).and_then(|f| f.sync_all()).map_err(err)?;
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
