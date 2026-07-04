// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use std::process;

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
        .arg(Arg::new("input.toml").required(true).help("Simulation input file"))
        .arg(
            Arg::new("gpu")
                .short('g')
                .long("gpu")
                .action(clap::ArgAction::SetTrue)
                .help("Enable GPU acceleration (requires CUDA-capable GPU and the 'gpu' feature)"),
        )
        .get_matches()
}

fn main() {
    std::panic::set_hook(Box::new(|info| {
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

    let args = parse_args();

    let input = args.get_one::<String>("input.toml").unwrap();
    let use_gpu = args.get_flag("gpu");

    let input = match Input::new(input) {
        Ok(input) => input,
        Err(err) => {
            error!("invalid input file: {}", err);
            process::exit(1);
        }
    };

    let mut config = match input.read() {
        Ok(config) => config,
        Err(err) => {
            error!("bad input file: {}", err);
            process::exit(1);
        }
    };

    // Set up GPU acceleration if requested
    // NOTE: This must come AFTER input.read() so the logger is initialized
    if use_gpu {
        setup_gpu_acceleration(&mut config.system, config.gpu_profile.as_deref());
    } else {
        info!("Using CPU-only computation");
    }

    info!("Running gumol version {}", gumol::VERSION);

    if let Some(ref rad) = config.radiation {
        if let Err(err) = run_radiation_report(rad, &config.system) {
            error!("radiation phase failed: {err}");
            process::exit(1);
        }
    }

    let start = Local::now();
    info!(
        "Simulation started the {} at {}",
        start.format("%Y-%m-%d"),
        start.format("%H:%M:%S")
    );
    info!(" "); // Skip a line

    config.simulation.run(&mut config.system, config.nsteps);

    let end = Local::now();
    info!(
        "\nSimulation ended the {} at {}",
        end.format("%Y-%m-%d"),
        end.format("%H:%M:%S")
    );
    let elapsed = end.signed_duration_since(start);
    info!("Simulation ran for {}", format_elapsed(elapsed));
}

/// Set up GPU acceleration if available and the 'gpu' feature is enabled.
#[cfg(feature = "gpu")]
fn setup_gpu_acceleration(system: &mut gumol_core::System, profile_name: Option<&str>) {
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
            }
            Err(err) => {
                warn!("Failed to initialize GPU accelerator: {}. Using CPU instead.", err);
            }
        }
    } else {
        warn!("GPU acceleration requested but no CUDA device available. Using CPU instead.");
    }
}

/// Stub for non-GPU builds - will log a warning and continue with CPU.
#[cfg(not(feature = "gpu"))]
fn setup_gpu_acceleration(_system: &mut gumol_core::System, profile_name: Option<&str>) {
    if profile_name.is_some() {
        warn!("GPU profile in input is ignored when gumol is built without the 'gpu' feature.");
    }
    warn!("GPU acceleration requested but gumol was not built with the 'gpu' feature.");
    warn!("Build with: cargo build --release --features gpu");
    info!("Using CPU-only computation");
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
