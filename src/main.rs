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
use gumol_sim::radiation::run_radiation_report;

fn parse_args() -> ArgMatches {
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
            Arg::new("validate")
                .long("validate")
                .action(clap::ArgAction::SetTrue)
                .help("Validate input and referenced files without running or creating outputs"),
        )
        .arg(
            Arg::new("output-format")
                .long("output-format")
                .value_name("FORMAT")
                .value_parser(["text", "json"])
                .default_value("text")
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
                .help("Suppress informational logs"),
        )
        .get_matches()
}

fn main() -> ExitCode {
    let args = parse_args();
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
    let use_gpu = args.get_flag("gpu");
    let validate_only = args.get_flag("validate");
    let skip_radiation = args.get_flag("no-radiation");
    let steps_override = args.get_one::<usize>("steps").copied();

    let parsed_input = match Input::new(input) {
        Ok(parsed_input) => parsed_input,
        Err(err) => {
            return report_error(json, 3, "input", input, &err.to_string());
        }
    };

    let config = if validate_only {
        parsed_input.validate()
    } else {
        parsed_input.read()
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

    if validate_only {
        if json {
            println!(
                "{{\"schema_version\":1,\"status\":\"ok\",\"operation\":\"validate\",\"input\":{},\"version\":{},\"atoms\":{},\"steps\":{},\"radiation\":{}}}",
                json_string(input),
                json_string(gumol::VERSION),
                atoms,
                config.nsteps,
                has_radiation
            );
        } else if !quiet {
            println!(
                "Input valid: {} atoms, {} steps, radiation={}",
                atoms, config.nsteps, has_radiation
            );
        }
        return ExitCode::SUCCESS;
    }

    // Set up GPU acceleration if requested
    // NOTE: This must come AFTER input.read() so the logger is initialized
    let gpu_active = if use_gpu {
        setup_gpu_acceleration(&mut config.system, config.gpu_profile.as_deref())
    } else {
        info!("Using CPU-only computation");
        false
    };

    info!("Running gumol version {}", gumol::VERSION);

    if !skip_radiation {
        if let Some(ref rad) = config.radiation {
            if let Err(err) = run_radiation_report(rad, &config.system) {
                return report_error(json, 4, "radiation", input, &err.to_string());
            }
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
        config.simulation.run(&mut config.system, config.nsteps);
    }));
    if let Err(payload) = run {
        let message = panic_message(payload.as_ref());
        return report_error(json, 4, "simulation", input, message);
    }

    let end = Local::now();
    info!(
        "\nSimulation ended the {} at {}",
        end.format("%Y-%m-%d"),
        end.format("%H:%M:%S")
    );
    let elapsed = end.signed_duration_since(start);
    info!("Simulation ran for {}", format_elapsed(elapsed));

    if json {
        println!(
            "{{\"schema_version\":1,\"status\":\"ok\",\"operation\":\"run\",\"input\":{},\"version\":{},\"atoms\":{},\"steps\":{},\"radiation\":{},\"gpu_requested\":{},\"gpu_active\":{},\"elapsed_ms\":{}}}",
            json_string(input),
            json_string(gumol::VERSION),
            atoms,
            config.nsteps,
            has_radiation && !skip_radiation,
            use_gpu,
            gpu_active,
            timer.elapsed().as_millis()
        );
    }
    ExitCode::SUCCESS
}

fn report_error(json: bool, code: u8, phase: &str, input: &str, message: &str) -> ExitCode {
    if json {
        println!(
            "{{\"schema_version\":1,\"status\":\"error\",\"phase\":{},\"input\":{},\"message\":{},\"exit_code\":{}}}",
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

/// Set up GPU acceleration if available and the 'gpu' feature is enabled.
#[cfg(feature = "gpu")]
fn setup_gpu_acceleration(system: &mut gumol_core::System, profile_name: Option<&str>) -> bool {
    use gumol_gpu::{check_gpu_compatibility, GpuAccelerator, GpuForceProvider, GpuProfile};

    const DEFAULT_PROFILE: &str = "gtx_1050";

    let profile = match profile_name {
        Some(name) => match GpuProfile::from_name(name) {
            Some(profile) => profile,
            None => {
                warn!(
                    "Unknown GPU profile '{name}'; falling back to '{DEFAULT_PROFILE}'. \
                     Known profiles: {}",
                    GpuProfile::available_names().join(", ")
                );
                GpuProfile::from_name(DEFAULT_PROFILE).unwrap_or_else(GpuProfile::gtx_1050)
            }
        },
        None => {
            info!(
                "No [gpu] profile in input; using default '{DEFAULT_PROFILE}' \
                 (set [gpu] profile = \"...\" to override)"
            );
            GpuProfile::from_name(DEFAULT_PROFILE).unwrap_or_else(GpuProfile::gtx_1050)
        }
    };

    if GpuAccelerator::is_available() {
        match GpuAccelerator::with_profile(profile) {
            Ok(accelerator) => {
                let compat = check_gpu_compatibility(system, accelerator.profile());
                if !compat.compatible {
                    warn!(
                        "GPU requested but pair interactions are not GPU-accelerated for this system: {}. \
                         Non-bonded pair forces will use the CPU path (same as --gpu off for pairs).",
                        compat.reason.as_deref().unwrap_or("unknown")
                    );
                }
                info!(
                    "GPU acceleration enabled: {} ({})",
                    accelerator.device_info(),
                    accelerator.profile().name
                );
                system.set_force_provider(std::sync::Arc::new(GpuForceProvider::new(accelerator)));
                true
            }
            Err(err) => {
                warn!("Failed to initialize GPU accelerator: {}. Using CPU instead.", err);
                false
            }
        }
    } else {
        warn!("GPU acceleration requested but no CUDA device available. Using CPU instead.");
        false
    }
}

/// Stub for non-GPU builds - will log a warning and continue with CPU.
#[cfg(not(feature = "gpu"))]
fn setup_gpu_acceleration(_system: &mut gumol_core::System, profile_name: Option<&str>) -> bool {
    if profile_name.is_some() {
        warn!("GPU profile in input is ignored when gumol is built without the 'gpu' feature.");
    }
    warn!("GPU acceleration requested but gumol was not built with the 'gpu' feature.");
    warn!("Build with: cargo build --release --features gpu");
    info!("Using CPU-only computation");
    false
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
