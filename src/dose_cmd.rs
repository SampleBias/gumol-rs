// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! `gumol dose` computes a reference-checked absorbed dose or compares fixtures.

use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use clap::{Arg, ArgMatches, Command};

use gumol_sim::radiation::advanced::dosimetry::{
    self, compare_json, compute, compute_json, error_json, file_json, verify_locked_tables,
    CompareReport, DoseQuery,
};

pub fn command() -> Command {
    Command::new("dose")
        .about("Reference-checked absorbed dose from a pinned stopping-power table")
        .subcommand_required(true)
        .arg_required_else_help(true)
        .subcommand(compute_command())
        .subcommand(compare_command())
}

pub fn run(matches: &ArgMatches) -> ExitCode {
    match matches.subcommand() {
        Some(("compute", args)) => run_compute(args),
        Some(("compare", args)) => run_compare(args),
        _ => ExitCode::from(2),
    }
}

fn run_compute(args: &ArgMatches) -> ExitCode {
    let json = json_mode(args);
    let quiet = args.get_flag("quiet");
    let started = Instant::now();
    let spectrum = args.get_one::<String>("spectrum").map(PathBuf::from);
    let input = spectrum
        .as_ref()
        .map(|path| path.display().to_string())
        .or_else(|| args.get_one::<String>("preset").cloned())
        .unwrap_or_default();
    let query = DoseQuery {
        spectrum,
        material: args.get_one::<String>("material").cloned(),
        user_table: args.get_one::<String>("table").map(PathBuf::from),
        quadrature: args.get_one::<usize>("quadrature").copied().unwrap_or(200),
        equivalent: args.get_flag("equivalent"),
        preset: args.get_one::<String>("preset").cloned(),
        exploratory: args.get_one::<String>("estimator").map(String::as_str) == Some("exploratory"),
        attestation: args.get_one::<String>("attestation").map(PathBuf::from),
        validate_only: args.get_flag("validate"),
    };
    if let Some(estimator) = args.get_one::<String>("estimator") {
        if estimator != "exploratory" {
            return fail(json, "input", &input, "dose --estimator must be 'exploratory'", 3);
        }
    }
    let report = match compute(&query) {
        Ok(report) => report,
        Err(error) => {
            return fail(json, error.phase(), &input, &error.to_string(), error.exit_code())
        }
    };
    let elapsed = started.elapsed().as_millis();
    if let Some(output) = args.get_one::<String>("output") {
        if !query.validate_only {
            let text = file_json(&input, &report, elapsed);
            if let Err(err) = fs::write(output, text) {
                return fail(json, "execution", &input, &err.to_string(), 4);
            }
        }
    }
    if json {
        println!("{}", compute_json(&input, &report, elapsed));
    } else if !quiet {
        match report.absorbed_dose_rate_gy_per_day {
            Some(value) => {
                println!("dose compute: {} {value:.6e} Gy/day", report.assurance_name());
            }
            None => println!("dose compute: {} (not integrated)", report.assurance_name()),
        }
    }
    ExitCode::SUCCESS
}

fn run_compare(args: &ArgMatches) -> ExitCode {
    let json = json_mode(args);
    let quiet = args.get_flag("quiet");
    let started = Instant::now();
    if args.get_flag("validate") {
        if let Err(error) = verify_locked_tables() {
            return fail(json, error.phase(), "", &error.to_string(), error.exit_code());
        }
        if json {
            println!(
                "{}",
                compare_json(
                    &CompareReport {
                        failures: 0,
                        max_relative_error: 0.0
                    },
                    started.elapsed().as_millis()
                )
            );
        }
        return ExitCode::SUCCESS;
    }
    match dosimetry::compare_fixtures() {
        Ok(report) => {
            let elapsed = started.elapsed().as_millis();
            if json {
                println!("{}", compare_json(&report, elapsed));
            } else if !quiet {
                println!(
                    "dose compare: {} failures, max relative error {:.3e}",
                    report.failures, report.max_relative_error
                );
            }
            if report.failures == 0 {
                ExitCode::SUCCESS
            } else {
                ExitCode::from(4)
            }
        }
        Err(error) => fail(json, error.phase(), "", &error.to_string(), error.exit_code()),
    }
}

fn fail(json: bool, phase: &str, input: &str, message: &str, code: u8) -> ExitCode {
    if json {
        println!("{}", error_json(phase, input, message, code));
    } else {
        eprintln!("[error] {phase} failed: {message}");
    }
    ExitCode::from(code)
}

fn json_mode(args: &ArgMatches) -> bool {
    args.get_one::<String>("output-format").map(String::as_str) == Some("json")
}

fn compute_command() -> Command {
    Command::new("compute")
        .about("Integrate fluence times mass stopping power")
        .arg(Arg::new("spectrum").long("spectrum").value_name("FILE"))
        .arg(Arg::new("material").long("material").value_name("NAME"))
        .arg(Arg::new("table").long("table").value_name("FILE"))
        .arg(
            Arg::new("quadrature")
                .long("quadrature")
                .value_name("N")
                .value_parser(clap::value_parser!(usize)),
        )
        .arg(Arg::new("equivalent").long("equivalent").action(clap::ArgAction::SetTrue))
        .arg(Arg::new("estimator").long("estimator").value_name("exploratory"))
        .arg(Arg::new("preset").long("preset").value_name("NAME"))
        .arg(Arg::new("attestation").long("attestation").value_name("FILE"))
        .arg(Arg::new("output").long("output").value_name("FILE"))
        .arg(Arg::new("validate").long("validate").action(clap::ArgAction::SetTrue))
}

fn compare_command() -> Command {
    Command::new("compare")
        .about("Run the shipped dose comparison fixtures")
        .arg(Arg::new("validate").long("validate").action(clap::ArgAction::SetTrue))
}
