// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Bounded analysis of a verified, single controlled trajectory segment.

use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Arg, ArgMatches};
use gumol_core::{System, UnitCell};
use gumol_sim::analysis::{
    resolve, AnalysisPlan, ObservableKind, ResolvedAnalysis, ResolvedScalar, WholeMolecule,
};
use gumol_sim::output::{AnalysisOutput, Output};
use serde_json::{json, Value as Json};

use super::super::{require_analysis_finalized, write_record};
use super::{err, hash, result, verify_data, walk_segment, FileIdentity, Source, TrajectorySpec};

#[path = "offline_assembly.rs"]
mod assembly;

const MAX_SELECTION_BYTES: u64 = 1024 * 1024;
const MAX_POLICY_BYTES: u64 = 1024 * 1024;
const MAX_TRAJECTORY_BYTES: u64 = 128 * 1024 * 1024;
const MAX_REPORT_BYTES: u64 = 128 * 1024 * 1024;
const MAX_RECORD_BYTES: u64 = 4 * 1024 * 1024;

// AnalysisOutput currently reports write failures with panics. Preserve the
// useful text in the structured error without assuming every panic has text.
fn analysis_panic(context: &str, payload: Box<dyn std::any::Any + Send>) -> String {
    let detail = payload
        .downcast_ref::<String>()
        .map(String::as_str)
        .or_else(|| payload.downcast_ref::<&str>().copied());
    match detail {
        Some(detail) if !detail.is_empty() => format!("{context}: {detail}"),
        _ => context.to_owned(),
    }
}

fn recheck_source(
    attempt: &Path,
    capture: &Path,
    record_sha256: &str,
    capture_sha256: &str,
) -> Result<(), String> {
    let rechecked = verify_data(attempt, capture, Some(record_sha256))?;
    if rechecked.capture_sha256 != capture_sha256 {
        return Err("source capture changed during offline analysis or verification".into());
    }
    Ok(())
}

pub fn analysis_command() -> clap::Command {
    clap::Command::new("offline-analysis")
        .about("Analyze a verified controlled Amber trajectory in a new directory")
        .arg(Arg::new("attempt").long("attempt").required(true).value_name("DIRECTORY"))
        .arg(Arg::new("selections").long("selections").required(true).value_name("FILE"))
        .arg(Arg::new("output").long("output").required(true).value_name("NEW_DIRECTORY"))
        .arg(Arg::new("record-sha256").long("record-sha256").value_name("SHA256"))
        .arg(Arg::new("selections-sha256").long("selections-sha256").value_name("SHA256"))
        .arg(Arg::new("whole-molecule-max-bond").long("whole-molecule-max-bond")
            .value_name("ANGSTROM").value_parser(clap::value_parser!(f64))
            .conflicts_with("accept-stored-coordinates")
            .help("Reconstruct one bonded molecule with an explicit maximum bond length in angstrom"))
        .arg(Arg::new("assembly-policy").long("assembly-policy").value_name("FILE")
            .conflicts_with_all(["whole-molecule-max-bond", "accept-stored-coordinates"])
            .help("Reconstruct an explicitly linked assembly from a versioned JSON policy"))
        .arg(Arg::new("assembly-policy-sha256").long("assembly-policy-sha256")
            .value_name("SHA256").requires("assembly-policy"))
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
        .arg(
            Arg::new("assembly-policy-sha256")
                .long("assembly-policy-sha256")
                .value_name("SHA256"),
        )
}

pub fn verified_cell_series_command() -> clap::Command {
    clap::Command::new("verified-cell-series")
        .about("Export cell vectors from a verified fixed-cell offline trajectory")
        .arg(Arg::new("analysis").long("analysis").required(true).value_name("DIRECTORY"))
        .arg(
            Arg::new("record-sha256")
                .long("record-sha256")
                .required(true)
                .value_name("SHA256"),
        )
        .arg(
            Arg::new("analysis-record-sha256")
                .long("analysis-record-sha256")
                .required(true)
                .value_name("SHA256"),
        )
        .arg(Arg::new("selections-sha256").long("selections-sha256").value_name("SHA256"))
        .arg(
            Arg::new("assembly-policy-sha256")
                .long("assembly-policy-sha256")
                .value_name("SHA256"),
        )
}

pub fn verified_variable_cell_series_command() -> clap::Command {
    verified_cell_series_command()
        .name("verified-variable-cell-series")
        .about("Export cells from a verified experimental variable-cell trajectory")
}

pub fn verified_large_variable_cell_series_command() -> clap::Command {
    verified_cell_series_command()
        .name("verified-large-variable-cell-series")
        .about("Export cells from a verified larger variable-cell engineering smoke capture")
}

enum Reconstruction {
    Whole(WholeMolecule),
    Assembly(assembly::PreparedAssembly),
}

impl Reconstruction {
    fn coordinates(&self, system: &System) -> Result<Vec<gumol_core::Vector3D>, String> {
        match self {
            Self::Whole(policy) => policy.coordinates(system).map_err(err),
            Self::Assembly(policy) => policy.policy.coordinates(system).map_err(err),
        }
    }

    fn annotation(&self, policy_hash: Option<&str>) -> Result<String, String> {
        match self {
            Self::Whole(policy) => Ok(AnalysisOutput::whole_molecule_annotation(policy)),
            Self::Assembly(policy) => Ok(AnalysisOutput::assembly_annotation(
                policy.root_atom,
                policy.component_count,
                policy_hash.ok_or("missing assembly policy hash")?,
            )),
        }
    }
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
    annotation: Option<&str>,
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
    let mut policy_seen = false;
    let mut samples_finished = false;
    let mut samples = 0u64;
    let mut time_fs = 0.0;
    let reader = BufReader::new(File::open(path).map_err(err)?);
    for line in reader.lines() {
        let line = line.map_err(err)?;
        if line.starts_with("# coordinate_policy ") {
            if started || policy_seen || annotation.is_none_or(|expected| line != expected) {
                return Err(
                    "analysis report coordinate policy annotation differs from its record".into()
                );
            }
            policy_seen = true;
        }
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
    if policy_seen != annotation.is_some() {
        return Err("analysis report coordinate policy annotation is missing".into());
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
    whole_max_bond: Option<f64>,
    assembly_bytes: Option<&[u8]>,
) -> Result<(AnalysisPlan, System, ResolvedAnalysis, Option<Reconstruction>), String> {
    if (whole_max_bond.is_some() && assembly_bytes.is_some())
        || (accept_stored && (whole_max_bond.is_some() || assembly_bytes.is_some()))
    {
        return Err("coordinate policies cannot be combined".into());
    }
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
    if requires_stored_coordinates
        && !accept_stored
        && whole_max_bond.is_none()
        && assembly_bytes.is_none()
    {
        return Err("RMSD, RMSF, Rg and SASA require --accept-stored-coordinates; this path does not unwrap molecules or apply periodic SASA occlusion".into());
    }
    if (whole_max_bond.is_some() || assembly_bytes.is_some())
        && plan.observables.iter().any(|observable| {
            !matches!(
                observable.kind,
                ObservableKind::Rmsd { .. }
                    | ObservableKind::Rmsf { .. }
                    | ObservableKind::Rg { .. }
            )
        })
    {
        return Err("reconstruction modes support RMSD, RMSF and Rg only; analyze other observables separately".into());
    }
    // The existing text format writes time_ps to eight decimal places. Reject
    // intervals that would be ambiguous after that required rounding.
    check_report_times(source.settings.timestep_fs, source.requested_steps, spec.frequency)?;
    let reconstructed =
        source.recipe.reconstruct(&source.topology, &source.coordinates).map_err(err)?;
    let system = reconstructed.system().clone();
    let resolved = resolve(&plan, &system).map_err(err)?;
    let whole = if let Some(max_bond) = whole_max_bond {
        let mut selected = Vec::new();
        for scalar in &resolved.scalars {
            match scalar {
                ResolvedScalar::Rmsd { indices, .. } | ResolvedScalar::Rg { indices, .. } => {
                    selected.extend_from_slice(indices)
                }
                _ => return Err("unsupported scalar in whole-molecule mode".into()),
            }
        }
        for fluctuation in &resolved.fluctuations {
            selected.extend_from_slice(&fluctuation.indices);
        }
        Some(Reconstruction::Whole(
            WholeMolecule::new(&system, &selected, max_bond).map_err(err)?,
        ))
    } else if let Some(bytes) = assembly_bytes {
        Some(Reconstruction::Assembly(assembly::prepare(bytes, &system, &resolved)?))
    } else {
        None
    };
    Ok((plan, system, resolved, whole))
}

fn whole_metadata(whole: &WholeMolecule) -> Json {
    json!({"version":1,"cell":"fixed-orthorhombic","method":"bonded-component-per-frame",
        "max_bond_angstrom_bits":format!("{:016x}", whole.max_bond().to_bits()),
        "molecule_id":whole.molecule_id(),"atom_indices":whole.atom_indices()})
}

fn analysis(args: &ArgMatches) -> Result<Json, String> {
    let attempt = fs::canonicalize(args.get_one::<String>("attempt").unwrap()).map_err(err)?;
    let capture_path = attempt.join("capture.json");
    let expected_record = args.get_one::<String>("record-sha256").map(String::as_str);
    let verified = verify_data(&attempt, &capture_path, expected_record)?;
    if !verified.integrated || !matches!(verified.payload["version"].as_u64(), Some(3..=6)) {
        return Err("offline analysis requires a completed controlled run with one recorded trajectory segment".into());
    }
    let source = &verified.source;
    if source.variable_cell
        && (!args.get_flag("accept-stored-coordinates")
            || args.get_one::<f64>("whole-molecule-max-bond").is_some()
            || args.get_one::<String>("assembly-policy").is_some())
    {
        return Err(
            "experimental variable-cell analysis requires explicitly accepted stored coordinates"
                .into(),
        );
    }
    let spec = source.trajectory.as_ref().ok_or("missing verified trajectory specification")?;
    let segment = verified.payload.get("segment").ok_or("missing verified segment")?;
    let selections_path =
        fs::canonicalize(args.get_one::<String>("selections").unwrap()).map_err(err)?;
    let selection_bytes = read_bounded(&selections_path, MAX_SELECTION_BYTES)?;
    let selection_hash = hash(&selection_bytes);
    let selection_pinned =
        check_pin(args.get_one::<String>("selections-sha256"), &selection_hash, "selections")?;
    let assembly_source = args
        .get_one::<String>("assembly-policy")
        .map(|path| {
            let path = fs::canonicalize(path).map_err(err)?;
            let bytes = read_bounded(&path, MAX_POLICY_BYTES)?;
            let digest = hash(&bytes);
            let pinned = check_pin(
                args.get_one::<String>("assembly-policy-sha256"),
                &digest,
                "assembly policy",
            )?;
            Ok::<_, String>((path, bytes, digest, pinned))
        })
        .transpose()?;
    let (plan, mut system, resolved, reconstruction) = prepare_analysis(
        &selection_bytes,
        source,
        spec,
        args.get_flag("accept-stored-coordinates"),
        args.get_one::<f64>("whole-molecule-max-bond").copied(),
        assembly_source.as_ref().map(|(_, bytes, _, _)| bytes.as_slice()),
    )?;
    let policy_hash = assembly_source.as_ref().map(|(_, _, digest, _)| digest.as_str());
    let annotation = reconstruction
        .as_ref()
        .map(|policy| policy.annotation(policy_hash))
        .transpose()?;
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
        "schema_version":if source.variable_cell {4} else {match &reconstruction {Some(Reconstruction::Assembly(_)) => 3, Some(Reconstruction::Whole(_)) => 2, None => 1}}, "kind":"offline-analysis", "state":"prepared", "failure":null,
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
    if source.variable_cell {
        record["cell_policy"] = json!("variable-positive-orthorhombic-per-frame-v1");
    }
    match &reconstruction {
        Some(Reconstruction::Whole(policy)) => {
            record["coordinate_policy"] = json!("whole-molecule-orthorhombic-v1");
            record["reconstruction"] = whole_metadata(policy);
        }
        Some(Reconstruction::Assembly(policy)) => {
            let (path, bytes, digest, pinned) =
                assembly_source.as_ref().ok_or("missing assembly policy")?;
            record["coordinate_policy"] = json!("anchored-assembly-orthorhombic-v1");
            record["reconstruction"] = policy.metadata.clone();
            record["assembly_policy"] =
                json!({"source":path,"size":bytes.len(),"sha256":digest,"digest_matched":pinned});
        }
        None => {}
    }
    write_record(&destination, &record)?;
    let work = (|| -> Result<(), String> {
        let selection_identity = write_new(&destination.join("selections.toml"), &selection_bytes)?;
        record["selections"]["snapshot"] = file_record(&selection_identity);
        let policy_identity = if let Some((_, bytes, _, _)) = &assembly_source {
            let identity = write_new(&destination.join("assembly-policy.json"), bytes)?;
            record["assembly_policy"]["snapshot"] = file_record(&identity);
            Some(identity)
        } else {
            None
        };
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
        if let Some(policy) = &reconstruction {
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| match policy {
                Reconstruction::Whole(policy) => output.note_whole_molecule(policy),
                Reconstruction::Assembly(policy) => output.note_assembly(
                    policy.root_atom,
                    policy.component_count,
                    policy_hash.expect("assembly policy hash"),
                ),
            }))
            .map_err(|payload| analysis_panic("analysis policy annotation failed", payload))?;
        }
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| output.setup(&system)))
            .map_err(|payload| analysis_panic("analysis setup failed", payload))?;
        let mut frames = 0u64;
        walk_segment(
            &trajectory_identity.path,
            spec,
            source,
            segment,
            &verified.bundle,
            |frame, time| {
                if source.variable_cell {
                    let cell = frame.cell().matrix();
                    system.cell = UnitCell::ortho(cell[0][0], cell[1][1], cell[2][2]);
                }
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
                if let Some(policy) = &reconstruction {
                    let coordinates = policy.coordinates(&system)?;
                    for (index, &position) in coordinates.iter().enumerate() {
                        system.particles_mut().position[index] = position;
                    }
                }
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    output.write_with_time(&system, Some(time))
                }))
                .map_err(|payload| {
                    analysis_panic(&format!("analysis failed at step {}", system.step), payload)
                })?;
                frames += 1;
                if fs::metadata(&report_path).map_err(err)?.len() > MAX_REPORT_BYTES {
                    return Err("analysis report exceeds the 128 MiB limit".into());
                }
                Ok(())
            },
        )?;
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| output.finish(&system)))
            .map_err(|payload| analysis_panic("analysis report finalization failed", payload))?;
        drop(output);
        File::open(&report_path).and_then(|file| file.sync_all()).map_err(err)?;
        check_report(&report_path, &plan, source, spec, annotation.as_deref())?;
        let report_identity = FileIdentity::capture(&report_path)?;
        if report_identity.size > MAX_REPORT_BYTES {
            return Err("analysis report exceeds the 128 MiB limit".into());
        }
        trajectory_identity.verify()?;
        selection_identity.verify()?;
        if let Some(identity) = &policy_identity {
            identity.verify()?;
        }
        recheck_source(&attempt, &capture_path, &source.record_sha256, &verified.capture_sha256)?;
        report_identity.verify()?;
        let final_report = destination.join("analysis.txt");
        fs::hard_link(&report_path, &final_report).map_err(err)?;
        fs::remove_file(&report_path).map_err(err)?;
        File::open(&destination).and_then(|file| file.sync_all()).map_err(err)?;
        let published = FileIdentity::capture(&final_report)?;
        if published.size != report_identity.size || published.sha256 != report_identity.sha256 {
            return Err("published analysis report differs from finalized bytes".into());
        }
        // Narrow the window between the pre-publication checks and the
        // completed record. These checks are sequential, not a file lock.
        recheck_source(&attempt, &capture_path, &source.record_sha256, &verified.capture_sha256)?;
        trajectory_identity.verify()?;
        selection_identity.verify()?;
        if let Some(identity) = &policy_identity {
            identity.verify()?;
        }
        published.verify()?;
        record["report"] = file_record(&published);
        record["frames_analyzed"] = json!(frames);
        record["state"] = json!("completed");
        Ok(())
    })();
    if let Err(message) = &work {
        record["state"] = json!("failed");
        record["failure"] = json!(message);
    }
    if let Err(record_error) = write_record(&destination, &record) {
        return match &work {
            Err(message) => Err(format!(
                "{message}; failed to persist analysis record: {record_error}; analysis record: {}",
                destination.join("record.json").display()
            )),
            Ok(()) => Err(record_error),
        };
    }
    work.map_err(|message| {
        format!("{message}; analysis record: {}", destination.join("record.json").display())
    })?;
    let mut response = json!({"record":destination.join("record.json"),"report":destination.join("analysis.txt"),
        "frames_analyzed":record["frames_analyzed"],"record_sha256":source.record_sha256,
        "selections_sha256":selection_hash,"record_digest_matched":verified.pinned,"selections_digest_matched":selection_pinned});
    if let Some((_, _, digest, pinned)) = &assembly_source {
        response["assembly_policy_sha256"] = json!(digest);
        response["assembly_policy_digest_matched"] = json!(pinned);
    }
    Ok(response)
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
    if (record["schema_version"] != 1
        && record["schema_version"] != 2
        && record["schema_version"] != 3
        && record["schema_version"] != 4)
        || record["kind"] != "offline-analysis"
        || record["state"] != "completed"
        || !record["failure"].is_null()
    {
        return Err("expected a completed supported offline analysis record".into());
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
    if !verified.integrated || !matches!(verified.payload["version"].as_u64(), Some(3..=6)) {
        return Err("source has no integrated trajectory segment".into());
    }
    let source = &verified.source;
    if source.variable_cell != (record["schema_version"] == 4)
        || (source.variable_cell
            && record["cell_policy"] != "variable-positive-orthorhombic-per-frame-v1")
    {
        return Err("offline analysis cell policy differs from source".into());
    }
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
    if source.variable_cell && !accept_stored {
        return Err("variable-cell analysis requires stored-coordinate acknowledgement".into());
    }
    if record["reference"] != "first-trajectory-frame"
        || record["time_source"]
            != "verified fixed-step schedule, with TRR timestamps checked to format tolerance"
    {
        return Err("unsupported offline analysis policy".into());
    }
    let mut policy_snapshot = None;
    let mut policy_pinned = false;
    let whole_max_bond = if record["schema_version"] == 2 {
        if record.get("assembly_policy").is_some()
            || args.get_one::<String>("assembly-policy-sha256").is_some()
        {
            return Err("assembly policy is incompatible with version 2".into());
        }
        if accept_stored || record["coordinate_policy"] != "whole-molecule-orthorhombic-v1" {
            return Err("invalid whole-molecule coordinate policy".into());
        }
        let encoded = record["reconstruction"]["max_bond_angstrom_bits"]
            .as_str()
            .ok_or("missing bond bound")?;
        if encoded.len() != 16
            || !encoded.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Err("invalid bond bound encoding".into());
        }
        Some(f64::from_bits(u64::from_str_radix(encoded, 16).map_err(err)?))
    } else if record["schema_version"] == 3 {
        if accept_stored || record["coordinate_policy"] != "anchored-assembly-orthorhombic-v1" {
            return Err("invalid assembly coordinate policy".into());
        }
        if record["assembly_policy"]["digest_matched"].as_bool().is_none()
            || record["assembly_policy"]["source"].as_str().is_none()
        {
            return Err("missing assembly policy metadata".into());
        }
        let (identity, bytes) = check_recorded_file(
            &directory,
            &record["assembly_policy"]["snapshot"],
            "assembly-policy.json",
            MAX_POLICY_BYTES,
        )?;
        if record["assembly_policy"]["size"].as_u64() != Some(identity.size)
            || record["assembly_policy"]["sha256"] != identity.sha256
        {
            return Err("assembly policy metadata differs from its snapshot".into());
        }
        policy_pinned = check_pin(
            args.get_one::<String>("assembly-policy-sha256"),
            &identity.sha256,
            "assembly policy",
        )?;
        policy_snapshot = Some((identity, bytes));
        None
    } else {
        if record["coordinate_policy"]
            != "stored-coordinates-no-unwrapping; sasa-occlusion-nonperiodic"
            || record.get("reconstruction").is_some()
            || record.get("assembly_policy").is_some()
            || args.get_one::<String>("assembly-policy-sha256").is_some()
        {
            return Err("unsupported stored-coordinate policy".into());
        }
        None
    };
    let (plan, mut system, resolved, reconstruction) = prepare_analysis(
        &selection_bytes,
        source,
        spec,
        accept_stored,
        whole_max_bond,
        policy_snapshot.as_ref().map(|(_, bytes)| bytes.as_slice()),
    )?;
    if let Some(policy) = &reconstruction {
        let metadata = match policy {
            Reconstruction::Whole(policy) => whole_metadata(policy),
            Reconstruction::Assembly(policy) => policy.metadata.clone(),
        };
        if record["reconstruction"] != metadata {
            return Err("reconstruction policy differs from the verified topology".into());
        }
    }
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
        |frame, _| {
            if let Some(policy) = &reconstruction {
                for (index, position) in frame.positions().iter().enumerate() {
                    system.particles_mut().position[index] = (*position).into();
                }
                let _ = policy.coordinates(&system)?;
            }
            Ok(())
        },
    )?;
    let (report_identity, _) =
        check_recorded_file(&directory, &record["report"], "analysis.txt", MAX_REPORT_BYTES)?;
    let policy_hash = policy_snapshot.as_ref().map(|(identity, _)| identity.sha256.as_str());
    let annotation = reconstruction
        .as_ref()
        .map(|policy| policy.annotation(policy_hash))
        .transpose()?;
    check_report(&report_identity.path, &plan, source, spec, annotation.as_deref())?;
    if record["frames_analyzed"].as_u64() != Some(source.requested_steps / spec.frequency) {
        return Err("recorded analysis frame count differs from the segment".into());
    }
    recheck_source(
        &attempt,
        &attempt.join("capture.json"),
        source_record,
        &verified.capture_sha256,
    )?;
    selection_identity.verify()?;
    if let Some((identity, _)) = &policy_snapshot {
        identity.verify()?;
    }
    trajectory_identity.verify()?;
    report_identity.verify()?;
    if hash(&read_bounded(&record_path, MAX_RECORD_BYTES)?) != record_hash {
        return Err("analysis record changed during verification".into());
    }
    let mut response = json!({"analysis_record_sha256":record_hash,"analysis_record_digest_matched":analysis_pinned,
        "source_record_sha256":source_record,"source_record_digest_matched":source_pinned,
        "selections_sha256":selection_identity.sha256,"selections_digest_matched":selection_pinned,
        "frames_analyzed":record["frames_analyzed"],"verification":"file-integrity-and-component-consistency-only"});
    if let Some((identity, _)) = &policy_snapshot {
        response["assembly_policy_sha256"] = json!(identity.sha256);
        response["assembly_policy_digest_matched"] = json!(policy_pinned);
    }
    Ok(response)
}

pub fn verify_analysis_run(args: &ArgMatches) -> ExitCode {
    result("verify-offline-analysis", verify_analysis(args))
}

fn verified_cell_series(
    args: &ArgMatches,
    variable: bool,
    larger_smoke: bool,
) -> Result<Json, String> {
    let before = verify_analysis(args)?;
    if before["source_record_digest_matched"] != true
        || before["analysis_record_digest_matched"] != true
    {
        return Err("independently supplied source and analysis record digests are required".into());
    }
    let directory = fs::canonicalize(args.get_one::<String>("analysis").unwrap()).map_err(err)?;
    let record_path = directory.join("record.json");
    let bytes = read_bounded(&record_path, MAX_RECORD_BYTES)?;
    let analysis_hash = hash(&bytes);
    let _ = check_pin(
        args.get_one::<String>("analysis-record-sha256"),
        &analysis_hash,
        "analysis record",
    )?;
    let record: Json = serde_json::from_slice(&bytes).map_err(err)?;
    let source_hash = record["source"]["record_sha256"]
        .as_str()
        .ok_or("missing source record digest")?;
    let _ = check_pin(args.get_one::<String>("record-sha256"), source_hash, "source record")?;
    let attempt =
        fs::canonicalize(record["source"]["attempt"].as_str().ok_or("missing source attempt")?)
            .map_err(err)?;
    let verified = verify_data(&attempt, &attempt.join("capture.json"), Some(source_hash))?;
    if !verified.integrated
        || if variable {
            verified.payload["version"] != if larger_smoke { 6 } else { 5 }
                || !verified.source.variable_cell
                || verified.source.larger_smoke != larger_smoke
                || record["schema_version"] != 4
                || record["cell_policy"] != "variable-positive-orthorhombic-per-frame-v1"
        } else {
            !matches!(verified.payload["version"].as_u64(), Some(3 | 4))
                || verified.source.variable_cell
        }
    {
        return Err("source has no integrated trajectory segment".into());
    }
    let source = &verified.source;
    let spec = source.trajectory.as_ref().ok_or("missing trajectory specification")?;
    let segment = verified.payload.get("segment").ok_or("missing source segment")?;
    let (identity, _) = check_recorded_file(
        &directory,
        &record["trajectory_snapshot"],
        "trajectory.trr",
        MAX_TRAJECTORY_BYTES,
    )?;
    let mut frames = Vec::new();
    walk_segment(&identity.path, spec, source, segment, &verified.bundle, |frame, time_fs| {
        let cell = frame.cell().matrix();
        for (i, row) in cell.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                if !value.is_finite()
                    || (i == j && *value <= 0.0)
                    || (i != j && value.abs() > 1e-10)
                {
                    return Err("cell export requires a finite positive orthorhombic cell".into());
                }
            }
        }
        frames.push(json!({"step":frame.step(),"time_ps":time_fs / 1000.0,
            "a_angstrom":cell[0],"b_angstrom":cell[1]}));
        Ok(())
    })?;
    identity.verify()?;
    if hash(&read_bounded(&record_path, MAX_RECORD_BYTES)?) != analysis_hash {
        return Err("analysis record changed during cell export".into());
    }
    let after = verify_analysis(args)?;
    if before != after {
        return Err("analysis verification changed during cell export".into());
    }
    let mut detail = json!({"kind":if larger_smoke {"verified-large-variable-cell-series"} else if variable {"verified-variable-cell-series"} else {"verified-fixed-cell-series"},"version":if larger_smoke {3} else if variable {2} else {1},
        "verification":"file-integrity-and-component-consistency-only",
        "source":{"run_id":source.run_id,"attempt_id":source.attempt_id,
            "record_sha256":source_hash,"record_digest_matched":true,
            "analysis_record_sha256":analysis_hash,"analysis_record_digest_matched":true,
            "capture_sha256":verified.capture_sha256,"trajectory_sha256":identity.sha256},
        "time_source":"verified-fixed-step-schedule","cell_units":"angstrom",
        "cell_mode":if variable {"variable-orthorhombic"} else {"fixed-orthorhombic"},"frame_count":frames.len(),"frames":frames});
    if variable {
        detail["source"]["execution_profile"] = source.record["experimental_variable_cell"].clone();
        detail["source"]["cell_trace_policy"] = json!("capture-per-frame-binary64-v1");
    }
    Ok(detail)
}

pub fn verified_cell_series_run(args: &ArgMatches) -> ExitCode {
    result("verified-cell-series", verified_cell_series(args, false, false))
}

pub fn verified_variable_cell_series_run(args: &ArgMatches) -> ExitCode {
    let operation = "verified-variable-cell-series";
    match verified_cell_series(args, true, false) {
        Ok(detail) => {
            println!(
                "{}",
                json!({"schema_version":2,"operation":operation,"status":"ok","detail":detail})
            );
            ExitCode::SUCCESS
        }
        Err(message) => {
            println!(
                "{}",
                json!({"schema_version":2,"operation":operation,"status":"error","message":message,"exit_code":3})
            );
            ExitCode::from(3)
        }
    }
}

pub fn verified_large_variable_cell_series_run(args: &ArgMatches) -> ExitCode {
    let operation = "verified-large-variable-cell-series";
    match verified_cell_series(args, true, true) {
        Ok(detail) => {
            println!(
                "{}",
                json!({"schema_version":3,"operation":operation,"status":"ok","detail":detail})
            );
            ExitCode::SUCCESS
        }
        Err(message) => {
            println!(
                "{}",
                json!({"schema_version":3,"operation":operation,"status":"error","message":message,"exit_code":3})
            );
            ExitCode::from(3)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{analysis_panic, check_report_times};

    #[test]
    fn rejects_times_that_collapse_in_the_text_report() {
        assert!(check_report_times(1.0, 4, 2).is_ok());
        assert!(check_report_times(1e-7, 4, 1).is_err());
    }

    #[test]
    fn retains_textual_panic_detail_and_handles_other_payloads() {
        assert_eq!(
            analysis_panic("analysis failed", Box::new("No space left")),
            "analysis failed: No space left"
        );
        assert_eq!(
            analysis_panic("analysis failed", Box::new(String::from("disk error"))),
            "analysis failed: disk error"
        );
        assert_eq!(analysis_panic("analysis failed", Box::new(42_u32)), "analysis failed");
    }
}
