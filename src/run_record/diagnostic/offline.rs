// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Bounded analysis of a verified, single controlled trajectory segment.

use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Arg, ArgMatches};
use gumol_core::System;
use gumol_sim::analysis::{resolve, AnalysisPlan, ObservableKind, ResolvedAnalysis};
use gumol_sim::output::{AnalysisOutput, Output};
use serde_json::{json, Value as Json};

use super::super::{require_analysis_finalized, write_record};
use super::{err, hash, result, verify_data, walk_segment, FileIdentity, Source, TrajectorySpec};

const MAX_SELECTION_BYTES: u64 = 1024 * 1024;
const MAX_TRAJECTORY_BYTES: u64 = 128 * 1024 * 1024;
const MAX_REPORT_BYTES: u64 = 128 * 1024 * 1024;
const MAX_RECORD_BYTES: u64 = 4 * 1024 * 1024;

pub fn analysis_command() -> clap::Command {
    clap::Command::new("offline-analysis")
        .about("Analyze a verified controlled Amber trajectory in a new directory")
        .arg(Arg::new("attempt").long("attempt").required(true).value_name("DIRECTORY"))
        .arg(Arg::new("selections").long("selections").required(true).value_name("FILE"))
        .arg(Arg::new("output").long("output").required(true).value_name("NEW_DIRECTORY"))
        .arg(Arg::new("record-sha256").long("record-sha256").value_name("SHA256"))
        .arg(Arg::new("selections-sha256").long("selections-sha256").value_name("SHA256"))
        .arg(
            Arg::new("accept-stored-coordinates")
                .long("accept-stored-coordinates")
                .action(clap::ArgAction::SetTrue)
                .help(
                    "Accept no molecule unwrapping and non-periodic SASA for affected observables",
                ),
        )
}

pub fn verify_analysis_command() -> clap::Command {
    clap::Command::new("verify-offline-analysis")
        .about("Verify a completed offline analysis and its recorded inputs")
        .arg(Arg::new("analysis").long("analysis").required(true).value_name("DIRECTORY"))
        .arg(Arg::new("record-sha256").long("record-sha256").value_name("SOURCE_SHA256"))
        .arg(
            Arg::new("analysis-record-sha256")
                .long("analysis-record-sha256")
                .value_name("SHA256"),
        )
        .arg(Arg::new("selections-sha256").long("selections-sha256").value_name("SHA256"))
}

fn read_bounded(path: &Path, limit: u64) -> Result<Vec<u8>, String> {
    let mut bytes = Vec::new();
    File::open(path)
        .map_err(err)?
        .take(limit + 1)
        .read_to_end(&mut bytes)
        .map_err(err)?;
    if bytes.len() as u64 > limit {
        return Err(format!("file exceeds the {limit}-byte limit"));
    }
    Ok(bytes)
}

fn check_pin(expected: Option<&String>, actual: &str, label: &str) -> Result<bool, String> {
    let Some(expected) = expected else {
        return Ok(false);
    };
    if expected.len() != 64
        || !expected.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
    {
        return Err(format!("{label} digest must be 64 lowercase hexadecimal characters"));
    }
    if expected != actual {
        return Err(format!("{label} differs from supplied digest"));
    }
    Ok(true)
}

fn write_new(path: &Path, bytes: &[u8]) -> Result<FileIdentity, String> {
    let mut file = OpenOptions::new().write(true).create_new(true).open(path).map_err(err)?;
    file.write_all(bytes).map_err(err)?;
    file.sync_all().map_err(err)?;
    let identity = FileIdentity::capture(path)?;
    if identity.size != bytes.len() as u64 || identity.sha256 != hash(bytes) {
        return Err(format!("snapshot differs after writing: '{}'", path.display()));
    }
    Ok(identity)
}

fn file_record(identity: &FileIdentity) -> Json {
    json!({"path":identity.path,"size":identity.size,"sha256":identity.sha256})
}

fn check_report_times(timestep_fs: f64, steps: u64, frequency: u64) -> Result<(), String> {
    let mut time_fs = 0.0;
    let mut previous_reported_time = 0.0;
    for step in 1..=steps {
        time_fs += timestep_fs;
        if step % frequency == 0 {
            let reported: f64 = format!("{:.8}", time_fs / 1000.0).parse().map_err(err)?;
            if !reported.is_finite() || reported <= previous_reported_time {
                return Err("trajectory times cannot be distinguished in the analysis report's eight-decimal ps format".into());
            }
            previous_reported_time = reported;
        }
    }
    Ok(())
}

fn check_report(
    path: &Path,
    plan: &AnalysisPlan,
    source: &Source,
    spec: &TrajectorySpec,
) -> Result<(), String> {
    require_analysis_finalized(path)?;
    let names: Vec<_> = plan
        .observables
        .iter()
        .filter(|observable| !matches!(observable.kind, ObservableKind::Rmsf { .. }))
        .map(|observable| observable.name.as_str())
        .collect();
    let mut expected_header = String::from("# step time_ps");
    for name in &names {
        expected_header.push(' ');
        expected_header.push_str(name);
    }
    let mut started = false;
    let mut samples_finished = false;
    let mut samples = 0u64;
    let mut time_fs = 0.0;
    let reader = BufReader::new(File::open(path).map_err(err)?);
    for line in reader.lines() {
        let line = line.map_err(err)?;
        if line.starts_with("# step time_ps") {
            if started || line != expected_header {
                return Err("analysis report header mismatch".into());
            }
            started = true;
        } else if started && !samples_finished {
            if line.starts_with('#') {
                samples_finished = true;
                continue;
            }
            let columns: Vec<_> = line.split_whitespace().collect();
            if columns.len() != names.len() + 2 {
                return Err("analysis report sample has incorrect columns".into());
            }
            samples += 1;
            for _ in 0..spec.frequency {
                time_fs += source.settings.timestep_fs;
            }
            if columns[0].parse::<u64>().map_err(err)? != samples * spec.frequency
                || columns[1] != format!("{:.8}", time_fs / 1000.0)
            {
                return Err("analysis report sample step or time differs from the segment".into());
            }
            for value in &columns[2..] {
                if !value.parse::<f64>().map_err(err)?.is_finite() {
                    return Err("analysis report contains a non-finite sample".into());
                }
            }
        } else if started && samples_finished && !line.starts_with('#') && !line.trim().is_empty() {
            let last = line.split_whitespace().last().ok_or("invalid analysis summary row")?;
            if !last.parse::<f64>().map_err(err)?.is_finite() {
                return Err("analysis report contains a non-finite summary".into());
            }
        }
    }
    if !started || !samples_finished || samples != source.requested_steps / spec.frequency {
        return Err("analysis report sample count differs from the segment".into());
    }
    Ok(())
}

fn prepare_analysis(
    selection_bytes: &[u8],
    source: &Source,
    spec: &TrajectorySpec,
    accept_stored: bool,
) -> Result<(AnalysisPlan, System, ResolvedAnalysis), String> {
    let plan =
        gumol_input::parse_analysis_strict(std::str::from_utf8(selection_bytes).map_err(err)?)
            .map_err(err)?;
    if plan.selections.len() > 128 || plan.observables.len() > 128 {
        return Err("offline analysis supports at most 128 selections and 128 observables".into());
    }
    for name in plan
        .selections
        .iter()
        .map(|selection| selection.name.as_str())
        .chain(plan.observables.iter().map(|observable| observable.name.as_str()))
    {
        if name.is_empty()
            || !name.bytes().all(|byte| byte.is_ascii_alphanumeric() || b"_-.".contains(&byte))
        {
            return Err(
                "analysis names must use only ASCII letters, digits, underscore, hyphen or period"
                    .into(),
            );
        }
    }
    let scale = plan.timestep_fs.abs().max(source.settings.timestep_fs.abs()).max(1e-12);
    if (plan.timestep_fs - source.settings.timestep_fs).abs() / scale > 1e-9 {
        return Err("analysis timestep differs from the recorded MD timestep".into());
    }
    let requires_stored_coordinates = plan.observables.iter().any(|observable| {
        matches!(
            observable.kind,
            ObservableKind::Rmsd { .. }
                | ObservableKind::Rmsf { .. }
                | ObservableKind::Rg { .. }
                | ObservableKind::Sasa { .. }
        )
    });
    if requires_stored_coordinates && !accept_stored {
        return Err("RMSD, RMSF, Rg and SASA require --accept-stored-coordinates; this path does not unwrap molecules or apply periodic SASA occlusion".into());
    }
    // The existing text format writes time_ps to eight decimal places. Reject
    // intervals that would be ambiguous after that required rounding.
    check_report_times(source.settings.timestep_fs, source.requested_steps, spec.frequency)?;
    let reconstructed =
        source.recipe.reconstruct(&source.topology, &source.coordinates).map_err(err)?;
    let system = reconstructed.system().clone();
    let resolved = resolve(&plan, &system).map_err(err)?;
    Ok((plan, system, resolved))
}

fn analysis(args: &ArgMatches) -> Result<Json, String> {
    let attempt = fs::canonicalize(args.get_one::<String>("attempt").unwrap()).map_err(err)?;
    let capture_path = attempt.join("capture.json");
    let expected_record = args.get_one::<String>("record-sha256").map(String::as_str);
    let verified = verify_data(&attempt, &capture_path, expected_record)?;
    if !verified.integrated || verified.payload["version"] != 3 {
        return Err("offline analysis requires a completed controlled run with one recorded trajectory segment".into());
    }
    let source = &verified.source;
    let spec = source.trajectory.as_ref().ok_or("missing verified trajectory specification")?;
    let segment = verified.payload.get("segment").ok_or("missing verified segment")?;
    let selections_path =
        fs::canonicalize(args.get_one::<String>("selections").unwrap()).map_err(err)?;
    let selection_bytes = read_bounded(&selections_path, MAX_SELECTION_BYTES)?;
    let selection_hash = hash(&selection_bytes);
    let selection_pinned =
        check_pin(args.get_one::<String>("selections-sha256"), &selection_hash, "selections")?;
    let (plan, mut system, resolved) = prepare_analysis(
        &selection_bytes,
        source,
        spec,
        args.get_flag("accept-stored-coordinates"),
    )?;
    let requested = PathBuf::from(args.get_one::<String>("output").unwrap());
    let parent = requested
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let parent = fs::canonicalize(parent).map_err(err)?;
    if parent.starts_with(&attempt) {
        return Err("analysis output directory must be outside the run attempt".into());
    }
    let destination = parent.join(requested.file_name().ok_or("invalid output directory")?);
    fs::create_dir(&destination).map_err(err)?;
    File::open(&parent).and_then(|file| file.sync_all()).map_err(err)?;
    let mut record = json!({
        "schema_version":1, "kind":"offline-analysis", "state":"prepared", "failure":null,
        "source":{"attempt":attempt,"record_sha256":source.record_sha256,"record_digest_matched":verified.pinned,
            "capture_sha256":verified.capture_sha256,"input_bundle_sha256":source.bundle_sha256,
            "recipe_sha256":source.recipe.sha256().map_err(err)?,"topology_sha256":hash(&source.topology),
            "coordinates_sha256":hash(&source.coordinates),
            "run_id":source.run_id,"attempt_id":source.attempt_id,"segment":segment},
        "selections":{"source":selections_path,"size":selection_bytes.len(),"sha256":selection_hash,
            "digest_matched":selection_pinned},
        "resolved_selections":resolved.selections,
        "coordinate_policy":"stored-coordinates-no-unwrapping; sasa-occlusion-nonperiodic",
        "stored_coordinate_policy_accepted":args.get_flag("accept-stored-coordinates"),
        "time_source":"verified fixed-step schedule, with TRR timestamps checked to format tolerance",
        "reference":"first-trajectory-frame", "trajectory_snapshot":null,"report":null,
    });
    write_record(&destination, &record)?;
    let work = (|| -> Result<(), String> {
        let selection_identity = write_new(&destination.join("selections.toml"), &selection_bytes)?;
        record["selections"]["snapshot"] = file_record(&selection_identity);
        let source_path = attempt.join("outputs").join(&spec.name);
        let trajectory_bytes = read_bounded(&source_path, MAX_TRAJECTORY_BYTES)?;
        let trajectory_identity =
            write_new(&destination.join("trajectory.trr"), &trajectory_bytes)?;
        record["trajectory_snapshot"] = file_record(&trajectory_identity);
        let report_path = destination.join("analysis.txt.tmp");
        drop(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&report_path)
                .map_err(err)?,
        );
        let mut output = AnalysisOutput::new(&report_path, plan.clone()).map_err(err)?;
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| output.setup(&system)))
            .map_err(|_| "analysis setup failed".to_owned())?;
        let mut frames = 0u64;
        walk_segment(
            &trajectory_identity.path,
            spec,
            source,
            segment,
            &verified.bundle,
            |frame, time| {
                for (index, position) in frame.positions().iter().enumerate() {
                    system.particles_mut().position[index] = (*position).into();
                }
                let velocities = frame.velocities().ok_or("trajectory frame lacks velocities")?;
                for (index, velocity) in velocities.iter().enumerate() {
                    system.particles_mut().velocity[index] = [
                        velocity[0] / 1000.0,
                        velocity[1] / 1000.0,
                        velocity[2] / 1000.0,
                    ]
                    .into();
                }
                system.step = frame.step() as u64;
                system.set_simulation_time_fs(Some(time));
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    output.write_with_time(&system, Some(time))
                }))
                .map_err(|_| format!("analysis failed at step {}", system.step))?;
                frames += 1;
                if fs::metadata(&report_path).map_err(err)?.len() > MAX_REPORT_BYTES {
                    return Err("analysis report exceeds the 128 MiB limit".into());
                }
                Ok(())
            },
        )?;
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| output.finish(&system)))
            .map_err(|_| "analysis report finalization failed".to_owned())?;
        drop(output);
        File::open(&report_path).and_then(|file| file.sync_all()).map_err(err)?;
        check_report(&report_path, &plan, source, spec)?;
        let report_identity = FileIdentity::capture(&report_path)?;
        if report_identity.size > MAX_REPORT_BYTES {
            return Err("analysis report exceeds the 128 MiB limit".into());
        }
        trajectory_identity.verify()?;
        selection_identity.verify()?;
        let rechecked = verify_data(&attempt, &capture_path, Some(&source.record_sha256))?;
        if rechecked.capture_sha256 != verified.capture_sha256 {
            return Err("source capture changed during analysis".into());
        }
        report_identity.verify()?;
        let final_report = destination.join("analysis.txt");
        fs::hard_link(&report_path, &final_report).map_err(err)?;
        fs::remove_file(&report_path).map_err(err)?;
        File::open(&destination).and_then(|file| file.sync_all()).map_err(err)?;
        let published = FileIdentity::capture(&final_report)?;
        if published.size != report_identity.size || published.sha256 != report_identity.sha256 {
            return Err("published analysis report differs from finalized bytes".into());
        }
        record["report"] = file_record(&published);
        record["frames_analyzed"] = json!(frames);
        record["state"] = json!("completed");
        Ok(())
    })();
    if let Err(message) = &work {
        record["state"] = json!("failed");
        record["failure"] = json!(message);
    }
    write_record(&destination, &record)?;
    work.map_err(|message| {
        format!("{message}; analysis record: {}", destination.join("record.json").display())
    })?;
    Ok(
        json!({"record":destination.join("record.json"),"report":destination.join("analysis.txt"),
        "frames_analyzed":record["frames_analyzed"],"record_sha256":source.record_sha256,
        "selections_sha256":selection_hash,"record_digest_matched":verified.pinned,"selections_digest_matched":selection_pinned}),
    )
}

pub fn analysis_run(args: &ArgMatches) -> ExitCode {
    result("offline-analysis", analysis(args))
}

fn check_recorded_file(
    directory: &Path,
    metadata: &Json,
    name: &str,
    limit: u64,
) -> Result<(FileIdentity, Vec<u8>), String> {
    let path = directory.join(name);
    let canonical = fs::canonicalize(&path).map_err(err)?;
    let recorded = metadata["path"].as_str().ok_or("missing recorded file path")?;
    if canonical.parent() != Some(directory)
        || fs::canonicalize(recorded).map_err(err)? != canonical
    {
        return Err(format!("recorded {name} path is outside the analysis directory"));
    }
    let bytes = read_bounded(&canonical, limit)?;
    let identity = FileIdentity {
        path: canonical,
        size: bytes.len() as u64,
        sha256: hash(&bytes),
    };
    if metadata["size"].as_u64() != Some(identity.size)
        || metadata["sha256"].as_str() != Some(&identity.sha256)
    {
        return Err(format!("recorded {name} differs from its file identity"));
    }
    Ok((identity, bytes))
}

fn verify_analysis(args: &ArgMatches) -> Result<Json, String> {
    let directory = fs::canonicalize(args.get_one::<String>("analysis").unwrap()).map_err(err)?;
    let record_path = directory.join("record.json");
    if fs::canonicalize(&record_path).map_err(err)?.parent() != Some(directory.as_path()) {
        return Err("analysis record is outside the analysis directory".into());
    }
    let record_bytes = read_bounded(&record_path, MAX_RECORD_BYTES)?;
    let record_hash = hash(&record_bytes);
    let analysis_pinned = check_pin(
        args.get_one::<String>("analysis-record-sha256"),
        &record_hash,
        "analysis record",
    )?;
    let record: Json = serde_json::from_slice(&record_bytes).map_err(err)?;
    if record["schema_version"] != 1
        || record["kind"] != "offline-analysis"
        || record["state"] != "completed"
        || !record["failure"].is_null()
    {
        return Err("expected a completed version 1 offline analysis record".into());
    }
    let source_record = record["source"]["record_sha256"]
        .as_str()
        .ok_or("missing source record digest")?;
    let source_pinned =
        check_pin(args.get_one::<String>("record-sha256"), source_record, "source record")?;
    let attempt =
        fs::canonicalize(record["source"]["attempt"].as_str().ok_or("missing source attempt")?)
            .map_err(err)?;
    if directory.starts_with(&attempt) {
        return Err("analysis directory is inside the source attempt".into());
    }
    let verified = verify_data(&attempt, &attempt.join("capture.json"), Some(source_record))?;
    if !verified.integrated || verified.payload["version"] != 3 {
        return Err("source has no integrated trajectory segment".into());
    }
    let source = &verified.source;
    let spec = source.trajectory.as_ref().ok_or("missing trajectory specification")?;
    let segment = verified.payload.get("segment").ok_or("missing source segment")?;
    if record["source"]["capture_sha256"] != verified.capture_sha256
        || record["source"]["input_bundle_sha256"] != source.bundle_sha256
        || record["source"]["recipe_sha256"] != source.recipe.sha256().map_err(err)?
        || record["source"]["topology_sha256"] != hash(&source.topology)
        || record["source"]["coordinates_sha256"] != hash(&source.coordinates)
        || record["source"]["run_id"] != source.run_id
        || record["source"]["attempt_id"] != source.attempt_id
        || record["source"]["segment"] != *segment
    {
        return Err("analysis source metadata differs from the verified run".into());
    }
    let (selection_identity, selection_bytes) = check_recorded_file(
        &directory,
        &record["selections"]["snapshot"],
        "selections.toml",
        MAX_SELECTION_BYTES,
    )?;
    if record["selections"]["size"].as_u64() != Some(selection_identity.size)
        || record["selections"]["sha256"] != selection_identity.sha256
    {
        return Err("selection metadata differs from its snapshot".into());
    }
    let selection_pinned = check_pin(
        args.get_one::<String>("selections-sha256"),
        &selection_identity.sha256,
        "selections",
    )?;
    let accept_stored = record["stored_coordinate_policy_accepted"]
        .as_bool()
        .ok_or("missing coordinate policy acknowledgement")?;
    if record["coordinate_policy"] != "stored-coordinates-no-unwrapping; sasa-occlusion-nonperiodic"
        || record["reference"] != "first-trajectory-frame"
        || record["time_source"]
            != "verified fixed-step schedule, with TRR timestamps checked to format tolerance"
    {
        return Err("unsupported offline analysis policy".into());
    }
    let (plan, _, resolved) = prepare_analysis(&selection_bytes, source, spec, accept_stored)?;
    if record["resolved_selections"] != json!(resolved.selections) {
        return Err("recorded selections differ from the reconstructed Amber topology".into());
    }
    let (trajectory_identity, _) = check_recorded_file(
        &directory,
        &record["trajectory_snapshot"],
        "trajectory.trr",
        MAX_TRAJECTORY_BYTES,
    )?;
    walk_segment(
        &trajectory_identity.path,
        spec,
        source,
        segment,
        &verified.bundle,
        |_, _| Ok(()),
    )?;
    let (report_identity, _) =
        check_recorded_file(&directory, &record["report"], "analysis.txt", MAX_REPORT_BYTES)?;
    check_report(&report_identity.path, &plan, source, spec)?;
    if record["frames_analyzed"].as_u64() != Some(source.requested_steps / spec.frequency) {
        return Err("recorded analysis frame count differs from the segment".into());
    }
    selection_identity.verify()?;
    trajectory_identity.verify()?;
    report_identity.verify()?;
    if hash(&read_bounded(&record_path, MAX_RECORD_BYTES)?) != record_hash {
        return Err("analysis record changed during verification".into());
    }
    Ok(
        json!({"analysis_record_sha256":record_hash,"analysis_record_digest_matched":analysis_pinned,
        "source_record_sha256":source_record,"source_record_digest_matched":source_pinned,
        "selections_sha256":selection_identity.sha256,"selections_digest_matched":selection_pinned,
        "frames_analyzed":record["frames_analyzed"],"verification":"file-integrity-and-component-consistency-only"}),
    )
}

pub fn verify_analysis_run(args: &ArgMatches) -> ExitCode {
    result("verify-offline-analysis", verify_analysis(args))
}

#[cfg(test)]
mod tests {
    use super::check_report_times;

    #[test]
    fn rejects_times_that_collapse_in_the_text_report() {
        assert!(check_report_times(1.0, 4, 2).is_ok());
        assert!(check_report_times(1e-7, 4, 1).is_err());
    }
}
