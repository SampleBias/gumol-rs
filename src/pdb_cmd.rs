// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! `gumol pdb` reads a residue topology, writes it back, or builds an extended peptide.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

use clap::{Arg, ArgMatches, Command};

use gumol_sim::pdb::{
    self, build_peptide, error_json, read_pdb_path, success_json, topology_sidecar, write_pdb,
    PeptideRequest, ReadOptions, WriteOptions,
};

pub fn command() -> Command {
    Command::new("pdb")
        .about("Read a residue-faithful PDB, write one, or build an extended peptide")
        .subcommand_required(true)
        .arg_required_else_help(true)
        .subcommand(validate_command())
        .subcommand(write_command())
        .subcommand(peptide_command())
}

pub fn run(matches: &ArgMatches) -> ExitCode {
    match matches.subcommand() {
        Some(("validate", args)) => validate(args),
        Some(("write", args)) => write(args),
        Some(("peptide", args)) => peptide(args),
        _ => ExitCode::from(2),
    }
}

fn validate(args: &ArgMatches) -> ExitCode {
    let path = args.get_one::<String>("structure").expect("structure is required");
    let json = json_mode(args);
    let started = Instant::now();
    match read_pdb_path(Path::new(path), ReadOptions::default()) {
        Ok(structure) => {
            let summary = structure.summary();
            if json {
                println!(
                    "{}",
                    success_json("pdb-validate", path, &summary, started.elapsed().as_millis(), "")
                );
            } else if !args.get_flag("quiet") {
                println!(
                    "{} atoms, {} residues, {} bonds ({})",
                    summary.atoms,
                    summary.residues,
                    summary.bonds,
                    summary.bond_source.as_str()
                );
            }
            ExitCode::SUCCESS
        }
        Err(err) => fail(json, "input", path, &err.to_string(), 3),
    }
}

fn write(args: &ArgMatches) -> ExitCode {
    let path = args.get_one::<String>("structure").expect("structure");
    let json = json_mode(args);
    let validate_only = args.get_flag("validate");
    let output = args.get_one::<String>("output");
    if !validate_only && output.is_none() {
        return fail(json, "arguments", path, "pdb write requires --output", 2);
    }
    let started = Instant::now();
    let options = ReadOptions {
        formal_charges: args.get_flag("formal-charges"),
        ..ReadOptions::default()
    };
    let structure = match read_pdb_path(Path::new(path), options) {
        Ok(structure) => structure,
        Err(err) => return fail(json, "input", path, &err.to_string(), 3),
    };
    if !validate_only {
        let destination = output.expect("output");
        let text = match write_pdb(
            &structure,
            WriteOptions {
                conect: args.get_flag("conect"),
            },
        ) {
            Ok(text) => text,
            Err(err) => return fail(json, "execution", path, &err.to_string(), 4),
        };
        if let Err(err) = fs::write(destination, text) {
            return fail(json, "execution", path, &err.to_string(), 4);
        }
        if let Some(sidecar) = args.get_one::<String>("topology-json") {
            if let Err(err) = fs::write(sidecar, topology_sidecar(&structure)) {
                return fail(json, "execution", path, &err.to_string(), 4);
            }
        }
    }
    if json {
        let extra = output
            .map(|path| format!("\"output\":{}", pdb::json_string(path)))
            .unwrap_or_default();
        println!(
            "{}",
            success_json(
                "pdb-write",
                path,
                &structure.summary(),
                started.elapsed().as_millis(),
                &extra
            )
        );
    } else if !args.get_flag("quiet") {
        println!("pdb write checked {path}");
    }
    ExitCode::SUCCESS
}

fn peptide(args: &ArgMatches) -> ExitCode {
    let sequence = args.get_one::<String>("sequence").expect("sequence");
    let conformation = args.get_one::<String>("conformation").expect("conformation");
    let json = json_mode(args);
    let validate_only = args.get_flag("validate");
    let output = args.get_one::<String>("output");
    if !validate_only && output.is_none() {
        return fail(json, "arguments", sequence, "pdb peptide requires --output", 2);
    }
    let started = Instant::now();
    let structure = match build_peptide(&PeptideRequest {
        sequence: sequence.clone(),
        conformation: conformation.clone(),
        box_angstrom: args.get_one::<f64>("box").copied(),
        charged_termini: args.get_flag("charged-termini"),
    }) {
        Ok(structure) => structure,
        Err(err) => return fail(json, "input", sequence, &err.to_string(), 3),
    };
    if !validate_only {
        let destination = output.expect("output");
        let text = match write_pdb(&structure, WriteOptions { conect: false }) {
            Ok(text) => text,
            Err(err) => return fail(json, "execution", sequence, &err.to_string(), 4),
        };
        if let Err(err) = fs::write(destination, text) {
            return fail(json, "execution", sequence, &err.to_string(), 4);
        }
    }
    if json {
        let mut extra = format!(
            "\"sequence\":{},\"conformation\":{},\"side_chains\":\"cb_only\"",
            pdb::json_string(sequence),
            pdb::json_string(conformation),
        );
        if let Some(path) = output {
            let _ = write!(extra, ",\"output\":{}", pdb::json_string(path));
        }
        println!(
            "{}",
            success_json(
                "pdb-peptide",
                sequence,
                &structure.summary(),
                started.elapsed().as_millis(),
                &extra
            )
        );
    } else if !args.get_flag("quiet") {
        println!("peptide {} residues {}", sequence, structure.summary().residues);
    }
    ExitCode::SUCCESS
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

fn validate_command() -> Command {
    Command::new("validate")
        .about("Read a PDB and report the residue topology. Writes nothing")
        .arg(Arg::new("structure").required(true).value_name("FILE").help("PDB file"))
}

fn write_command() -> Command {
    Command::new("write")
        .about("Write a structure PDB with residue names, chain ids, and sequence numbers")
        .arg(Arg::new("structure").long("structure").required(true).value_name("FILE"))
        .arg(
            Arg::new("output")
                .long("output")
                .value_name("FILE")
                .required_unless_present("validate"),
        )
        .arg(Arg::new("topology-json").long("topology-json").value_name("FILE"))
        .arg(
            Arg::new("formal-charges")
                .long("formal-charges")
                .action(clap::ArgAction::SetTrue),
        )
        .arg(Arg::new("conect").long("conect").action(clap::ArgAction::SetTrue))
        .arg(Arg::new("validate").long("validate").action(clap::ArgAction::SetTrue))
}

fn peptide_command() -> Command {
    Command::new("peptide")
        .about("Build an extended peptide. Side chains stop at CB")
        .arg(Arg::new("sequence").long("sequence").required(true).value_name("ACDEF"))
        .arg(
            Arg::new("conformation")
                .long("conformation")
                .required(true)
                .value_parser(["extended"]),
        )
        .arg(
            Arg::new("output")
                .long("output")
                .value_name("FILE")
                .required_unless_present("validate"),
        )
        .arg(
            Arg::new("box")
                .long("box")
                .value_name("ANGSTROM")
                .value_parser(clap::value_parser!(f64)),
        )
        .arg(
            Arg::new("charged-termini")
                .long("charged-termini")
                .action(clap::ArgAction::SetTrue),
        )
        .arg(Arg::new("validate").long("validate").action(clap::ArgAction::SetTrue))
}
