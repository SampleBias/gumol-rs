// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! `gumol ionize` assigns direct ionizations on a native PDB structure.

use std::fs;
use std::process::ExitCode;
use std::time::Instant;

use clap::{Arg, ArgMatches, Command};
use gumol_core::Vector3D;
use gumol_sim::pdb::{read_pdb_path, ReadOptions};
use gumol_sim::radiation::advanced::ionization::{
    self, error_json, ionize, read_dose_citation, report_json, stdout_json, track_json, view_pdb,
    IonizeSettings,
};

pub fn command() -> Command {
    Command::new("ionize")
        .about("Assign direct ionizations on a protein and report indirect water yields")
        .arg(Arg::new("structure").long("structure").value_name("FILE").required(true))
        .arg(
            Arg::new("particle")
                .long("particle")
                .value_name("NAME")
                .required(true)
                .value_parser(["proton", "alpha", "electron", "gamma"]),
        )
        .arg(
            Arg::new("energy-mev")
                .long("energy-mev")
                .value_name("MEV")
                .required(true)
                .allow_hyphen_values(true)
                .value_parser(clap::value_parser!(f64)),
        )
        .arg(
            Arg::new("seed")
                .long("seed")
                .value_name("N")
                .value_parser(clap::value_parser!(u64))
                .required_unless_present("deterministic"),
        )
        .arg(Arg::new("deterministic").long("deterministic").action(clap::ArgAction::SetTrue))
        .arg(
            Arg::new("w-ev")
                .long("w-ev")
                .value_name("EV")
                .value_parser(clap::value_parser!(f64))
                .default_value("30"),
        )
        .arg(
            Arg::new("radius")
                .long("radius")
                .value_name("ANGSTROM")
                .value_parser(clap::value_parser!(f64))
                .default_value("3"),
        )
        .arg(
            Arg::new("direction")
                .long("direction")
                .value_name("X,Y,Z")
                .allow_hyphen_values(true),
        )
        .arg(Arg::new("entry").long("entry").value_name("X,Y,Z").allow_hyphen_values(true))
        .arg(Arg::new("apply-charges").long("apply-charges").action(clap::ArgAction::SetTrue))
        .arg(
            Arg::new("charged-pdb")
                .long("charged-pdb")
                .value_name("FILE")
                .required_if_eq("apply-charges", "true"),
        )
        .arg(Arg::new("report").long("report").value_name("FILE"))
        .arg(Arg::new("view").long("view").value_name("FILE"))
        .arg(Arg::new("track").long("track").value_name("FILE"))
        .arg(Arg::new("dose").long("dose").value_name("FILE"))
        .arg(
            Arg::new("events")
                .long("events")
                .value_name("N")
                .value_parser(clap::value_parser!(usize))
                .default_value("1"),
        )
        .arg(Arg::new("no-indirect").long("no-indirect").action(clap::ArgAction::SetTrue))
        .arg(Arg::new("validate").long("validate").action(clap::ArgAction::SetTrue))
}

pub fn run(matches: &ArgMatches) -> ExitCode {
    let json = matches.get_one::<String>("output-format").map(String::as_str) == Some("json");
    let quiet = matches.get_flag("quiet");
    let started = Instant::now();
    let input = matches.get_one::<String>("structure").expect("structure is required");
    if matches.get_one::<String>("charged-pdb").is_some() && !matches.get_flag("apply-charges") {
        return fail(json, "input", input, "--charged-pdb requires --apply-charges", 3);
    }
    let structure = match read_pdb_path(std::path::Path::new(input), ReadOptions::default()) {
        Ok(structure) => structure,
        Err(error) => return fail(json, "input", input, &error.to_string(), 3),
    };
    let direction = match optional_vec(matches, "direction") {
        Ok(direction) => direction,
        Err(message) => return fail(json, "input", input, &message, 3),
    };
    let entry = match optional_vec(matches, "entry") {
        Ok(entry) => entry,
        Err(message) => return fail(json, "input", input, &message, 3),
    };
    let dose = match matches.get_one::<String>("dose") {
        Some(path) => match fs::read_to_string(path) {
            Ok(text) => match read_dose_citation(&text) {
                Ok(citation) => Some(citation),
                Err(error) => {
                    return fail(json, error.phase(), input, &error.to_string(), error.exit_code())
                }
            },
            Err(error) => return fail(json, "input", input, &error.to_string(), 3),
        },
        None => None,
    };
    let settings = IonizeSettings {
        particle: matches.get_one::<String>("particle").expect("particle").clone(),
        energy_mev: *matches.get_one::<f64>("energy-mev").expect("energy"),
        seed: matches.get_one::<u64>("seed").copied(),
        deterministic: matches.get_flag("deterministic"),
        w_ev: *matches.get_one::<f64>("w-ev").expect("w"),
        radius_angstrom: *matches.get_one::<f64>("radius").expect("radius"),
        direction,
        entry,
        events: *matches.get_one::<usize>("events").expect("events"),
        indirect: !matches.get_flag("no-indirect"),
        dose,
        validate_only: matches.get_flag("validate"),
    };
    let outcome = match ionize(&structure.system, &structure.topology, &settings) {
        Ok(outcome) => outcome,
        Err(error) => {
            return fail(json, error.phase(), input, &error.to_string(), error.exit_code())
        }
    };
    let elapsed = started.elapsed().as_millis();
    if !settings.validate_only {
        if let Some(path) = matches.get_one::<String>("report") {
            let text = report_json(input, &settings, &outcome, elapsed);
            if let Err(error) = fs::write(path, text) {
                return fail(json, "execution", input, &error.to_string(), 4);
            }
        }
        if let Some(path) = matches.get_one::<String>("view") {
            match view_pdb(&structure.system, &structure.topology, &outcome.hits) {
                Ok(text) => {
                    if let Err(error) = fs::write(path, text) {
                        return fail(json, "execution", input, &error.to_string(), 4);
                    }
                }
                Err(error) => {
                    return fail(json, error.phase(), input, &error.to_string(), error.exit_code())
                }
            }
        }
        if let Some(path) = matches.get_one::<String>("track") {
            if let Err(error) = fs::write(path, track_json(&outcome)) {
                return fail(json, "execution", input, &error.to_string(), 4);
            }
        }
        if matches.get_flag("apply-charges") {
            let path = matches.get_one::<String>("charged-pdb").expect("required with the flag");
            match ionization::charged_pdb(
                &structure.system,
                &structure.topology,
                &outcome.charge_deltas,
            ) {
                Ok(text) => {
                    if let Err(error) = fs::write(path, text) {
                        return fail(json, "execution", input, &error.to_string(), 4);
                    }
                }
                Err(error) => {
                    return fail(json, error.phase(), input, &error.to_string(), error.exit_code())
                }
            }
        }
    }
    if json {
        println!("{}", stdout_json(input, &settings, &outcome, elapsed));
    } else if !quiet {
        match outcome.direct {
            Some(direct) => println!(
                "ionize: {} direct ionizations ({} backbone, {} side chain, {} unassigned)",
                direct.ionizations, direct.backbone, direct.side_chain, direct.unassigned
            ),
            None => println!("ionize: validated {input}"),
        }
    }
    ExitCode::SUCCESS
}

fn optional_vec(matches: &ArgMatches, name: &str) -> Result<Option<Vector3D>, String> {
    let Some(text) = matches.get_one::<String>(name) else {
        return Ok(None);
    };
    let parts: Vec<_> = text.split(',').map(str::trim).collect();
    if parts.len() != 3 {
        return Err(format!("--{name} must be x,y,z"));
    }
    let mut values = [0.0; 3];
    for (index, part) in parts.iter().enumerate() {
        values[index] = part
            .parse()
            .map_err(|_| format!("--{name} component '{part}' is not a number"))?;
    }
    Ok(Some(Vector3D::new(values[0], values[1], values[2])))
}

fn fail(json: bool, phase: &str, input: &str, message: &str, code: u8) -> ExitCode {
    if json {
        println!("{}", error_json(phase, input, message, code));
    } else {
        eprintln!("[error] {phase} failed: {message}");
    }
    ExitCode::from(code)
}
