// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::process::ExitCode;
use std::time::Instant;

use backtrace::Backtrace;
use chrono::offset::Local;
use chrono::Duration;
use clap::{Arg, ArgMatches, Command};
use log::{error, info, warn};

use gumol::input::Input;
use gumol_sim::pdb::error_json;
use gumol_sim::radiation::advanced::cmap::error_json as cmap_error_json;
use gumol_sim::radiation::advanced::dosimetry::{
    error_json as dose_error_json, evaluate_settings, simulation_json,
};
use gumol_sim::radiation::advanced::ionization::{
    error_json as ionize_error_json, ionize, report_json as ionize_report_json,
    track_json as ionize_track_json, view_pdb as ionize_view_pdb,
};
use gumol_sim::radiation::run_radiation_report;

mod cmap_cmd;
mod dose_cmd;
mod ionize_cmd;
mod pdb_cmd;
mod run_record;
mod viz_handoff;

fn parse_args() -> Result<ArgMatches, clap::Error> {
    Command::new("gumol")
        .version(gumol::VERSION)
        .about("GPU-accelerated molecular simulation engine for radiation damage studies")
        .arg(
            Arg::new("input.toml")
                .required(true)
                .value_name("INPUT.toml")
                .help("Simulation input file"),
        )
        .arg(
            Arg::new("gpu")
                .short('g')
                .long("gpu")
                .action(clap::ArgAction::SetTrue)
                .help("Enable GPU acceleration (requires CUDA-capable GPU and the 'gpu' feature)"),
        )
        .arg(
            Arg::new("require-gpu")
                .long("require-gpu")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("validate")
                .help("Require actual CUDA force execution; fail instead of falling back to CPU"),
        )
        .arg(
            Arg::new("require-gpu-coulomb")
                .long("require-gpu-coulomb")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("validate")
                .help("Require a real-space Coulomb kernel on the device; fail if it does not run"),
        )
        .arg(
            Arg::new("no-gpu-pme")
                .long("no-gpu-pme")
                .action(clap::ArgAction::SetTrue)
                .help("Keep PME reciprocal mesh on CPU for deterministic bit-exact GPU replay"),
        )
        .arg(
            Arg::new("validate")
                .long("validate")
                .action(clap::ArgAction::SetTrue)
                .help("Validate input and referenced files without running or creating outputs"),
        )
        .arg(
            Arg::new("view")
                .long("view")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("validate")
                .help("Validate and open the completed trajectory in gumol-viz"),
        )
        .arg(
            Arg::new("viz-executable")
                .long("viz-executable")
                .requires("view")
                .help("Path to gumol-viz (default: search PATH)"),
        )
        .arg(
            Arg::new("view-output")
                .long("view-output")
                .requires("view")
                .help("Select a configured trajectory output"),
        )
        .arg(
            Arg::new("view-play")
                .long("view-play")
                .action(clap::ArgAction::SetTrue)
                .requires("view")
                .conflicts_with("view-screenshot")
                .help("Start trajectory playback"),
        )
        .arg(
            Arg::new("view-screenshot")
                .long("view-screenshot")
                .requires("view")
                .help("Capture a screenshot instead of opening an interactive viewer"),
        )
        .arg(
            Arg::new("view-topology")
                .long("view-topology")
                .requires("view")
                .help("Topology file for DCD trajectories"),
        )
        .arg(
            Arg::new("view-timeout")
                .long("view-timeout")
                .requires("view")
                .value_parser(clap::value_parser!(u64).range(1..))
                .help("Viewer validation and screenshot timeout in seconds (default: 60)"),
        )
        .arg(
            Arg::new("output-format")
                .long("output-format")
                .value_name("FORMAT")
                .value_parser(["text", "json"])
                .default_value("text")
                .global(true)
                .help("Final status format; JSON is emitted as one object on stdout"),
        )
        .arg(
            Arg::new("steps")
                .long("steps")
                .value_name("N")
                .value_parser(clap::value_parser!(usize))
                .help("Override the number of simulation steps from the input"),
        )
        .arg(
            Arg::new("save-checkpoint")
                .long("save-checkpoint")
                .value_name("PATH")
                .conflicts_with("validate")
                .help("Atomically write a checksummed engine checkpoint after the run completes"),
        )
        .arg(
            Arg::new("resume-checkpoint")
                .long("resume-checkpoint")
                .value_name("PATH")
                .conflicts_with("validate")
                .help("Restore a checksummed engine checkpoint before stepping the simulation"),
        )
        .arg(
            Arg::new("no-radiation")
                .long("no-radiation")
                .action(clap::ArgAction::SetTrue)
                .help("Skip the optional pre-simulation radiation report"),
        )
        .arg(
            Arg::new("quiet")
                .short('q')
                .long("quiet")
                .action(clap::ArgAction::SetTrue)
                .global(true)
                .help("Suppress informational logs"),
        )
        .subcommand(pdb_cmd::command())
        .subcommand(cmap_cmd::command())
        .subcommand(dose_cmd::command())
        .subcommand(ionize_cmd::command())
        .subcommand(run_record::command())
        .subcommand(run_record::capture_command())
        .subcommand(run_record::verify_command())
        .subcommand(run_record::analysis_command())
        .subcommand(run_record::verify_analysis_command())
        .subcommand(run_record::verified_cell_series_command())
        .subcommand(run_record::verified_variable_cell_series_command())
        .subcommand(run_record::verified_large_variable_cell_series_command())
        .subcommand_negates_reqs(true)
        .try_get_matches()
}

fn main() -> ExitCode {
    let args = match parse_args() {
        Ok(args) => args,
        Err(error) => {
            // Parsing can fail before ArgMatches exists (including strict-GPU
            // conflicts). Preserve the single-object JSON contract for errors.
            let raw: Vec<_> = std::env::args_os().skip(1).take_while(|a| a != "--").collect();
            let json_requested = raw.iter().any(|a| a == "--output-format=json")
                || raw.windows(2).any(|a| a[0] == "--output-format" && a[1] == "json");
            let pdb = raw.iter().any(|arg| arg == "pdb");
            let cmap = raw.iter().any(|arg| arg == "cmap");
            let dose = raw.iter().any(|arg| arg == "dose");
            let ionize = raw.iter().any(|arg| arg == "ionize");
            if error.exit_code() != 0 && json_requested && pdb {
                println!("{}", error_json("arguments", "", &error.to_string(), 2));
                return ExitCode::from(2);
            }
            if error.exit_code() != 0 && json_requested && cmap {
                println!("{}", cmap_error_json("arguments", "", &error.to_string(), 2));
                return ExitCode::from(2);
            }
            if error.exit_code() != 0 && json_requested && dose {
                println!("{}", dose_error_json("arguments", "", &error.to_string(), 2));
                return ExitCode::from(2);
            }
            if error.exit_code() != 0 && json_requested && ionize {
                println!("{}", ionize_error_json("arguments", "", &error.to_string(), 2));
                return ExitCode::from(2);
            }
            if error.exit_code() != 0 && json_requested {
                return report_error(true, 2, "arguments", "", &error.to_string());
            }
            let _ = error.print();
            return ExitCode::from(error.exit_code() as u8);
        }
    };
    if let Some(matches) = args.subcommand_matches("pdb") {
        let json = pdb_json(matches);
        let quiet = pdb_quiet(matches);
        if json || quiet {
            gumol_input::setup_agent_logger(quiet);
        }
        return pdb_cmd::run(matches);
    }
    if let Some(matches) = args.subcommand_matches("cmap") {
        let json = pdb_json(matches);
        let quiet = pdb_quiet(matches);
        if json || quiet {
            gumol_input::setup_agent_logger(quiet);
        }
        return cmap_cmd::run(matches);
    }
    if let Some(matches) = args.subcommand_matches("dose") {
        let json = pdb_json(matches);
        let quiet = pdb_quiet(matches);
        if json || quiet {
            gumol_input::setup_agent_logger(quiet);
        }
        return dose_cmd::run(matches);
    }
    if let Some(matches) = args.subcommand_matches("ionize") {
        let json = pdb_json(matches);
        let quiet = pdb_quiet(matches);
        if json || quiet {
            gumol_input::setup_agent_logger(quiet);
        }
        return ionize_cmd::run(matches);
    }
    if let Some(matches) = args.subcommand_matches("isolated-run") {
        if matches.get_flag("capture-final") {
            gumol_input::setup_agent_logger(args.get_flag("quiet"));
        }
        return run_record::run(matches);
    }
    if let Some(matches) = args.subcommand_matches("diagnostic-capture") {
        gumol_input::setup_agent_logger(args.get_flag("quiet"));
        return run_record::capture_run(matches);
    }
    if let Some(matches) = args.subcommand_matches("verify-diagnostic") {
        gumol_input::setup_agent_logger(args.get_flag("quiet"));
        return run_record::verify_run(matches);
    }
    if let Some(matches) = args.subcommand_matches("offline-analysis") {
        gumol_input::setup_agent_logger(args.get_flag("quiet"));
        return run_record::analysis_run(matches);
    }
    if let Some(matches) = args.subcommand_matches("verify-offline-analysis") {
        gumol_input::setup_agent_logger(args.get_flag("quiet"));
        return run_record::verify_analysis_run(matches);
    }
    if let Some(matches) = args.subcommand_matches("verified-cell-series") {
        gumol_input::setup_agent_logger(args.get_flag("quiet"));
        return run_record::verified_cell_series_run(matches);
    }
    if let Some(matches) = args.subcommand_matches("verified-variable-cell-series") {
        gumol_input::setup_agent_logger(args.get_flag("quiet"));
        return run_record::verified_variable_cell_series_run(matches);
    }
    if let Some(matches) = args.subcommand_matches("verified-large-variable-cell-series") {
        gumol_input::setup_agent_logger(args.get_flag("quiet"));
        return run_record::verified_large_variable_cell_series_run(matches);
    }
    let json = args.get_one::<String>("output-format").map(String::as_str) == Some("json");
    let quiet = args.get_flag("quiet");

    if json || quiet {
        gumol_input::setup_agent_logger(quiet);
    }

    std::panic::set_hook(Box::new(move |info| {
        if json {
            return;
        }
        // Just in case no logger was created yet (very early panic), let's
        // create one!
        gumol_input::setup_default_logger();

        let payload = info.payload();
        let message = if let Some(message) = payload.downcast_ref::<&str>() {
            message
        } else if let Some(message) = payload.downcast_ref::<String>() {
            message
        } else {
            "<no message>"
        };

        error!("fatal error: {}", message);
        error!("{:?}", CleanedBacktrace::new());
    }));

    let input = args.get_one::<String>("input.toml").unwrap();
    let require_gpu = args.get_flag("require-gpu");
    let require_gpu_coulomb = args.get_flag("require-gpu-coulomb");
    let use_gpu = args.get_flag("gpu") || require_gpu || require_gpu_coulomb;
    let validate_only = args.get_flag("validate");
    let skip_radiation = args.get_flag("no-radiation");
    let steps_override = args.get_one::<usize>("steps").copied();
    let save_checkpoint = args.get_one::<String>("save-checkpoint").cloned();
    let resume_checkpoint = args.get_one::<String>("resume-checkpoint").cloned();

    let parsed_input = match Input::new(input) {
        Ok(parsed_input) => parsed_input,
        Err(err) => {
            return report_error(json, 3, "input", input, &err.to_string());
        }
    };

    let viewer = if args.get_flag("view") {
        let paths = match parsed_input.viewer_outputs() {
            Ok(paths) => paths,
            Err(err) => return report_error(json, 3, "configuration", input, &err.to_string()),
        };
        let cwd = match std::env::current_dir() {
            Ok(cwd) => cwd,
            Err(err) => return report_error(json, 3, "viewer", input, &err.to_string()),
        };
        let output = match viz_handoff::select(
            paths,
            args.get_one::<String>("view-output").map(String::as_str),
            &cwd,
        ) {
            Ok(path) => path,
            Err(err) => return report_error(json, 3, "viewer", input, &err),
        };
        let exe = match viz_handoff::discover(std::ffi::OsStr::new(
            args.get_one::<String>("viz-executable")
                .map(String::as_str)
                .unwrap_or("gumol-viz"),
        )) {
            Ok(path) => path,
            Err(err) => return report_error(json, 3, "viewer", input, &err),
        };
        Some((exe, output))
    } else {
        None
    };

    let config = catch_unwind(AssertUnwindSafe(|| {
        if validate_only {
            parsed_input.validate()
        } else {
            parsed_input.read()
        }
    }));
    let config = match config {
        Ok(config) => config,
        Err(payload) => {
            return report_error(json, 3, "configuration", input, panic_message(payload.as_ref()))
        }
    };
    let mut config = match config {
        Ok(config) => config,
        Err(err) => {
            return report_error(json, 3, "configuration", input, &err.to_string());
        }
    };

    if let Some(steps) = steps_override {
        config.nsteps = steps;
    }

    let atoms = config.system.size();
    let has_radiation = config.radiation.is_some();
    let dosimetry_report = match config.dosimetry.as_ref() {
        Some(settings) => match evaluate_settings(settings) {
            Ok(report) => Some(report),
            Err(error) => {
                return report_error(
                    json,
                    error.exit_code(),
                    error.phase(),
                    input,
                    &error.to_string(),
                )
            }
        },
        None => None,
    };
    let dosimetry_json = dosimetry_report
        .as_ref()
        .map_or_else(String::new, |report| format!(",\"dosimetry\":{}", simulation_json(report)));

    if validate_only {
        if json {
            println!(
                "{{\"schema_version\":3,\"status\":\"ok\",\"operation\":\"validate\",\"input\":{},\"version\":{},\"atoms\":{},\"steps\":{},\"radiation\":{}{}}}",
                json_string(input),
                json_string(gumol::VERSION),
                atoms,
                config.nsteps,
                has_radiation,
                dosimetry_json
            );
        } else if !quiet {
            println!(
                "Input valid: {} atoms, {} steps, radiation={}",
                atoms, config.nsteps, has_radiation
            );
        }
        return ExitCode::SUCCESS;
    }

    if let Some(settings) = config.ionization.clone() {
        let topology = match parsed_input.pdb_topology() {
            Some(topology) => topology,
            None => {
                return report_error(
                    json,
                    3,
                    "configuration",
                    input,
                    "[ionization] requires pdb_reader = \"native\"",
                )
            }
        };
        let ion_started = Instant::now();
        let ion_settings = settings.to_settings();
        let outcome = match ionize(&config.system, &topology, &ion_settings) {
            Ok(outcome) => outcome,
            Err(error) => {
                return report_error(
                    json,
                    error.exit_code(),
                    error.phase(),
                    input,
                    &error.to_string(),
                )
            }
        };
        let ion_elapsed = ion_started.elapsed().as_millis();
        if let Some(path) = &settings.report {
            let text = ionize_report_json(input, &ion_settings, &outcome, ion_elapsed);
            if let Err(error) = std::fs::write(path, text) {
                return report_error(json, 4, "execution", input, &error.to_string());
            }
        }
        if let Some(path) = &settings.view {
            match ionize_view_pdb(&config.system, &topology, &outcome.hits) {
                Ok(text) => {
                    if let Err(error) = std::fs::write(path, text) {
                        return report_error(json, 4, "execution", input, &error.to_string());
                    }
                }
                Err(error) => {
                    return report_error(
                        json,
                        error.exit_code(),
                        error.phase(),
                        input,
                        &error.to_string(),
                    )
                }
            }
        }
        if let Some(path) = &settings.track {
            if let Err(error) = std::fs::write(path, ionize_track_json(&outcome)) {
                return report_error(json, 4, "execution", input, &error.to_string());
            }
        }
        if let Some(path) = &settings.charged_pdb {
            match gumol_sim::radiation::advanced::ionization::charged_pdb(
                &config.system,
                &topology,
                &outcome.charge_deltas,
            ) {
                Ok(text) => {
                    if let Err(error) = std::fs::write(path, text) {
                        return report_error(json, 4, "execution", input, &error.to_string());
                    }
                }
                Err(error) => {
                    return report_error(
                        json,
                        error.exit_code(),
                        error.phase(),
                        input,
                        &error.to_string(),
                    )
                }
            }
        }
        if settings.apply_charges {
            gumol_sim::radiation::advanced::ionization::apply_charge_deltas(
                &mut config.system,
                &outcome.charge_deltas,
            );
        }
    }

    // Set up GPU acceleration if requested
    // NOTE: This must come AFTER input.read() so the logger is initialized
    let no_gpu_pme = args.get_flag("no-gpu-pme");
    let gpu_session = if use_gpu {
        match setup_gpu_acceleration(
            &mut config.system,
            config.gpu_profile.as_deref(),
            require_gpu,
            require_gpu_coulomb,
            !no_gpu_pme,
        ) {
            Ok(session) => session,
            Err(message) => {
                let phase = if require_gpu_coulomb {
                    "execution"
                } else {
                    "gpu"
                };
                return report_error(json, 4, phase, input, &message);
            }
        }
    } else {
        info!("Using CPU-only computation");
        GpuSession::default()
    };

    info!("Running gumol version {}", gumol::VERSION);

    if !skip_radiation {
        if let Some(ref rad) = config.radiation {
            if let Err(err) = run_radiation_report(rad, &config.system) {
                return report_error(json, 4, "radiation", input, &err.to_string());
            }
        }
    }
    if let Some(report) = &dosimetry_report {
        info!(
            "dosimetry assurance={} absorbed_dose_rate_gy_per_day={:.6e} table_sha256={}",
            report.assurance_name(),
            report.absorbed_dose_rate_gy_per_day.unwrap_or(0.0),
            report.table_sha256.as_deref().unwrap_or("none")
        );
    }

    let checkpoint_digests = if save_checkpoint.is_some() || resume_checkpoint.is_some() {
        match cli_checkpoint_digests(input) {
            Ok(digests) => Some(digests),
            Err(message) => return report_error(json, 3, "checkpoint", input, &message),
        }
    } else {
        None
    };

    if let Some(path) = resume_checkpoint.as_deref() {
        let (input_sha, bundle_sha) = checkpoint_digests.as_ref().expect("digests computed");
        let checkpoint = match gumol_sim::recovery::CliCheckpoint::read_file(path) {
            Ok(checkpoint) => checkpoint,
            Err(message) => return report_error(json, 3, "checkpoint", input, &message),
        };
        if let Err(err) = config.simulation.restore_cli_checkpoint(
            &checkpoint,
            &mut config.system,
            input_sha,
            bundle_sha,
        ) {
            return report_error(json, 3, "checkpoint", input, &err.to_string());
        }
    }

    let start = Local::now();
    let timer = Instant::now();
    info!(
        "Simulation started the {} at {}",
        start.format("%Y-%m-%d"),
        start.format("%H:%M:%S")
    );
    info!(" "); // Skip a line

    let run = catch_unwind(AssertUnwindSafe(|| {
        config.simulation.try_run(&mut config.system, config.nsteps)
    }));
    match run {
        Ok(Ok(())) => {}
        Ok(Err(error)) => {
            let phase = match &error {
                gumol_sim::SimulationError::Validation(_) => "configuration",
                gumol_sim::SimulationError::Force(gumol_core::ForceError::GpuFallback {
                    ..
                }) => "gpu",
                gumol_sim::SimulationError::Force(gumol_core::ForceError::GpuCoulombFallback {
                    ..
                }) => "execution",
                gumol_sim::SimulationError::Force(gumol_core::ForceError::Provider(_))
                | gumol_sim::SimulationError::Integration(_) => "simulation",
                gumol_sim::SimulationError::Checkpoint(_) => "checkpoint",
            };
            return report_error(json, 4, phase, input, &error.to_string());
        }
        Err(payload) => {
            let message = panic_message(payload.as_ref());
            return report_error(json, 4, "simulation", input, message);
        }
    }

    if let Some(path) = save_checkpoint.as_deref() {
        let (input_sha, bundle_sha) = checkpoint_digests.as_ref().expect("digests computed");
        let checkpoint =
            match config.simulation.capture_cli_checkpoint(&config.system, input_sha, bundle_sha) {
                Ok(checkpoint) => checkpoint,
                Err(err) => return report_error(json, 4, "checkpoint", input, &err.to_string()),
            };
        if let Err(message) = checkpoint.write_file_atomic(path) {
            return report_error(json, 4, "checkpoint", input, &message);
        }
    }

    let (gpu_calls, gpu_fallbacks, gpu_errors) = gpu_session.snapshot();
    let (coulomb_calls, coulomb_fallbacks, coulomb_errors) = gpu_session.coulomb_snapshot();
    if require_gpu && gpu_calls == 0 {
        return report_error(
            json,
            4,
            "gpu",
            input,
            "GPU required but no CUDA force evaluation completed",
        );
    }
    if require_gpu_coulomb && (coulomb_calls == 0 || coulomb_errors > 0) {
        let message = if coulomb_errors > 0 {
            "GPU Coulomb required but a CUDA error occurred during Coulomb evaluation"
        } else {
            "GPU Coulomb required but no Coulomb kernel completed"
        };
        return report_error(json, 4, "execution", input, message);
    }
    #[cfg(feature = "step-profiling")]
    if std::env::var_os("GUMOL_PRINT_PROFILE").is_some() {
        let wall = timer.elapsed().as_secs_f64();
        let mut entries: Vec<_> = gumol_core::profiling::take().into_iter().collect();
        entries.sort_by(|a, b| b.1 .1.cmp(&a.1 .1));
        eprintln!("=== STEP PROFILE (wall={wall:.4}s) ===");
        for (name, (calls, dur)) in entries {
            let secs = dur.as_secs_f64();
            eprintln!(
                "  {name:<36} calls={calls:<6} total={secs:.4}s ({:.3} ms/call, {:.1}%)",
                secs * 1000.0 / calls.max(1) as f64,
                100.0 * secs / wall.max(1e-9),
            );
        }
    }
    let end = Local::now();
    info!(
        "\nSimulation ended the {} at {}",
        end.format("%Y-%m-%d"),
        end.format("%H:%M:%S")
    );
    let elapsed = end.signed_duration_since(start);
    info!("Simulation ran for {}", format_elapsed(elapsed));

    let physical_time = config
        .simulation
        .physical_time_fs()
        .map_or_else(|| "null".into(), |t| t.to_string());
    let cascade_report = config.simulation.cascade_report().map_or_else(|| "null".into(), |r| {
        format!("{{\"completed\":{},\"total_steps\":{},\"physical_time_fs\":{},\"equilibration_steps\":{},\"ballistic_steps\":{},\"thermal_spike_steps\":{},\"relaxation_steps\":{},\"frenkel_pairs\":{}}}",
            r.completed, r.total_steps, r.physical_time_fs, r.equilibration_steps, r.ballistic_steps,
            r.thermal_spike_steps, r.relaxation_steps, r.damage.frenkel_pairs)
    });
    let completed_steps = config.simulation.completed_steps();
    drop(config.simulation);
    if let Some((exe, output)) = viewer {
        if let Err(err) = viz_handoff::handoff(
            &exe,
            &output,
            args.get_one::<String>("view-topology").map(String::as_str),
            args.get_flag("view-play"),
            args.get_one::<String>("view-screenshot").map(String::as_str),
            std::time::Duration::from_secs(*args.get_one::<u64>("view-timeout").unwrap_or(&60)),
        ) {
            return report_error(json, 4, "viewer", input, &err);
        }
    }
    if json {
        println!(
            "{{\"schema_version\":3,\"status\":\"ok\",\"operation\":\"run\",\"input\":{},\"version\":{},\"atoms\":{},\"steps\":{},\"radiation\":{},\"gpu_requested\":{},\"gpu_active\":{},\"gpu_force_calls\":{},\"gpu_fallback_calls\":{},\"gpu_errors\":{},\"gpu_coulomb_calls\":{},\"gpu_coulomb_fallback_calls\":{},\"gpu_coulomb_errors\":{},\"gpu_coulomb_active\":{},\"elapsed_ms\":{},\"completed_steps\":{},\"physical_time_fs\":{},\"cascade_report\":{}{}}}",
            json_string(input),
            json_string(gumol::VERSION),
            atoms,
            config.nsteps,
            has_radiation && !skip_radiation,
            use_gpu,
            gpu_calls > 0,
            gpu_calls,
            gpu_fallbacks,
            gpu_errors,
            coulomb_calls,
            coulomb_fallbacks,
            coulomb_errors,
            coulomb_calls > 0,
            timer.elapsed().as_millis(),
            completed_steps,
            physical_time,
            cascade_report,
            dosimetry_json
        );
    }
    ExitCode::SUCCESS
}

fn pdb_json(matches: &ArgMatches) -> bool {
    matches
        .subcommand()
        .and_then(|(_, sub)| sub.get_one::<String>("output-format"))
        .map(String::as_str)
        == Some("json")
}

fn pdb_quiet(matches: &ArgMatches) -> bool {
    matches.subcommand().is_some_and(|(_, sub)| sub.get_flag("quiet"))
}

fn report_error(json: bool, code: u8, phase: &str, input: &str, message: &str) -> ExitCode {
    if json {
        println!(
            "{{\"schema_version\":3,\"status\":\"error\",\"phase\":{},\"input\":{},\"message\":{},\"exit_code\":{}}}",
            json_string(phase),
            json_string(input),
            json_string(message),
            code
        );
    } else {
        // Input parsing can fail before a logger exists; stderr is reliable in
        // every phase and keeps automation from receiving a silent failure.
        eprintln!("[error] {phase} failed: {message}");
    }
    ExitCode::from(code)
}

fn panic_message(payload: &(dyn std::any::Any + Send)) -> &str {
    payload
        .downcast_ref::<&str>()
        .copied()
        .or_else(|| payload.downcast_ref::<String>().map(String::as_str))
        .unwrap_or("simulation panicked")
}

fn json_string(value: &str) -> String {
    let mut escaped = String::with_capacity(value.len() + 2);
    escaped.push('"');
    for character in value.chars() {
        match character {
            '"' => escaped.push_str("\\\""),
            '\\' => escaped.push_str("\\\\"),
            '\n' => escaped.push_str("\\n"),
            '\r' => escaped.push_str("\\r"),
            '\t' => escaped.push_str("\\t"),
            c if c.is_control() => escaped.push_str(&format!("\\u{:04x}", c as u32)),
            c => escaped.push(c),
        }
    }
    escaped.push('"');
    escaped
}

#[derive(Default)]
struct GpuSession {
    #[cfg(feature = "gpu")]
    stats: Option<std::sync::Arc<gumol_gpu::GpuExecutionStats>>,
}

impl GpuSession {
    fn snapshot(&self) -> (u64, u64, u64) {
        #[cfg(feature = "gpu")]
        if let Some(stats) = &self.stats {
            return stats.snapshot();
        }
        (0, 0, 0)
    }

    fn coulomb_snapshot(&self) -> (u64, u64, u64) {
        #[cfg(feature = "gpu")]
        if let Some(stats) = &self.stats {
            return stats.coulomb_snapshot();
        }
        (0, 0, 0)
    }
}

/// Set up an optional CUDA provider; defaults to actual device detection.
#[cfg(feature = "gpu")]
fn setup_gpu_acceleration(
    system: &mut gumol_core::System,
    profile_name: Option<&str>,
    strict: bool,
    require_coulomb: bool,
    gpu_pme: bool,
) -> Result<GpuSession, String> {
    use gumol_gpu::{
        check_gpu_compatibility, coulomb_gpu_compatible, GpuAccelerator, GpuForceProvider,
        GpuProfile,
    };
    let accelerator = match profile_name {
        Some(name) => match GpuProfile::from_name(name) {
            Some(profile) => GpuAccelerator::with_profile(profile),
            None if strict => return Err(format!("Unknown GPU profile '{name}'")),
            None => {
                warn!("Unknown GPU profile '{name}'; detecting the actual device");
                GpuAccelerator::new()
            }
        },
        None => GpuAccelerator::new(),
    };
    match accelerator {
        Ok(mut accelerator) => {
            if !gpu_pme {
                accelerator.set_gpu_pme(false);
            }
            let compat = check_gpu_compatibility(system, accelerator.profile());
            let coulomb_ok = coulomb_gpu_compatible(system);
            if strict && !compat.compatible {
                let reason = compat.reason.as_deref().unwrap_or("incompatible system");
                return Err(format!("GPU required: {reason}"));
            }
            if require_coulomb && !coulomb_ok {
                return Err(
                    "GPU Coulomb required but no device kernel applies (no Coulomb solver or an unsupported solver)"
                        .into(),
                );
            }
            if !compat.compatible && !coulomb_ok {
                let reason = compat.reason.as_deref().unwrap_or("incompatible system");
                warn!("GPU pair forces unavailable: {reason}");
                return Ok(GpuSession::default());
            }
            if !compat.compatible {
                let reason = compat.reason.as_deref().unwrap_or("incompatible system");
                warn!("GPU pair forces unavailable: {reason}; Coulomb can still use the device");
            }
            info!(
                "GPU provider initialized: {} ({})",
                accelerator.device_info(),
                accelerator.profile().name
            );
            let provider = GpuForceProvider::new(accelerator).with_strict_mode(strict);
            let stats = provider.stats();
            system.set_force_provider(std::sync::Arc::new(provider));
            Ok(GpuSession { stats: Some(stats) })
        }
        Err(error) => {
            if strict || require_coulomb {
                return Err(error.to_string());
            }
            warn!("GPU initialization failed: {error}; using CPU");
            Ok(GpuSession::default())
        }
    }
}

#[cfg(not(feature = "gpu"))]
fn setup_gpu_acceleration(
    _system: &mut gumol_core::System,
    _profile_name: Option<&str>,
    strict: bool,
    require_coulomb: bool,
    _gpu_pme: bool,
) -> Result<GpuSession, String> {
    let message = "Gumol was built without CUDA support; build with --features gpu";
    if strict || require_coulomb {
        return Err(message.into());
    }
    warn!("{message}; using CPU");
    Ok(GpuSession::default())
}

fn format_elapsed(elapsed: Duration) -> String {
    if elapsed.num_weeks() > 0 {
        let h = elapsed.num_hours() % 24;
        let d = elapsed.num_days() % 7;
        let w = elapsed.num_weeks();
        format!("{} weeks {} days {}h", w, d, h)
    } else if elapsed.num_days() > 0 {
        let m = elapsed.num_minutes() % 60;
        let h = elapsed.num_hours() % 24;
        let d = elapsed.num_days();
        format!("{} days {}h {}min", d, h, m)
    } else if elapsed.num_hours() > 0 {
        let s = elapsed.num_seconds() % 60;
        let m = elapsed.num_minutes() % 60;
        let h = elapsed.num_hours();
        format!("{}h {}min {}s", h, m, s)
    } else {
        let s = elapsed.num_seconds() % 60;
        let m = elapsed.num_minutes();
        format!("{}min {}s", m, s)
    }
}

fn cli_checkpoint_digests(input: &str) -> Result<(String, String), String> {
    use sha2::{Digest, Sha256};

    let bytes = std::fs::read(input).map_err(|error| {
        format!("cannot read input file '{input}' for checkpoint digest: {error}")
    })?;
    let input_sha = format!("{:x}", Sha256::digest(&bytes));
    let mut bundle = Sha256::new();
    bundle.update(b"gumol-cli-checkpoint-bundle-v1\0");
    bundle.update(&bytes);
    // Include referenced local structure/potential files when present so edits invalidate stale checkpoints.
    if let Ok(text) = std::str::from_utf8(&bytes) {
        if let Ok(table) = text.parse::<toml::Table>() {
            let base = std::path::Path::new(input)
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or_else(|| std::path::Path::new("."));
            if let Some(systems) = table.get("systems").and_then(|v| v.as_array()) {
                for sys in systems {
                    for key in ["file", "potentials", "amber_prmtop", "amber_inpcrd"] {
                        if let Some(rel) = sys.get(key).and_then(|v| v.as_str()) {
                            let resolved = base.join(rel);
                            if let Ok(file_bytes) = std::fs::read(&resolved) {
                                bundle.update(key.as_bytes());
                                bundle.update(b"\0");
                                bundle.update(Sha256::digest(&file_bytes));
                            }
                        }
                    }
                }
            }
        }
    }
    Ok((input_sha, format!("{:x}", bundle.finalize())))
}

struct CleanedBacktrace {
    inner: Backtrace,
}

impl CleanedBacktrace {
    fn new() -> CleanedBacktrace {
        CleanedBacktrace {
            inner: Backtrace::new(),
        }
    }
}

impl std::fmt::Debug for CleanedBacktrace {
    fn fmt(&self, fmt: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(fmt, "stack backtrace:")?;

        let mut skipped_backtrace_generation = false;
        'outer: for frame in self.inner.frames() {
            for symbol in frame.symbols() {
                let name = if let Some(name) = symbol.name() {
                    // Use Display to get demangled name
                    format!("{}", name)
                } else {
                    "<unknown>".to_string()
                };

                if !skipped_backtrace_generation {
                    if name.starts_with("std::panicking::begin_panic") {
                        skipped_backtrace_generation = true;
                    }
                    continue 'outer;
                }

                if name.starts_with("std::rt::lang_start::") {
                    break 'outer;
                }

                write!(fmt, "\n - {}", name)?;
                if let (Some(file), Some(line)) = (symbol.filename(), symbol.lineno()) {
                    write!(fmt, "\n    at {}:{}", file.display(), line)?;
                }
            }
        }

        Ok(())
    }
}
