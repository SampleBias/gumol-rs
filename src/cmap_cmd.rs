// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! `gumol cmap check` evaluates a backbone correction and compares its forces.

use std::fs;
use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

use clap::{Arg, ArgMatches, Command};

use gumol_core::units;
use gumol_sim::pdb::{read_pdb_path, write_pdb, ReadOptions, WriteOptions};
use gumol_sim::radiation::advanced::cmap::{
    self, assign, error_json, install, load_grid, max_force_relative_error, residue_energies,
    success_json, CmapRule, CmapSelection,
};

pub fn command() -> Command {
    Command::new("cmap")
        .about("Backbone CMAP correction")
        .subcommand_required(true)
        .arg_required_else_help(true)
        .subcommand(check_command())
}

pub fn run(matches: &ArgMatches) -> ExitCode {
    match matches.subcommand() {
        Some(("check", args)) => check(args),
        _ => ExitCode::from(2),
    }
}

fn check(args: &ArgMatches) -> ExitCode {
    let path = args.get_one::<String>("structure").expect("structure is required");
    let grid_path = args.get_one::<String>("grid").expect("grid is required");
    let json = json_mode(args);
    let quiet = args.get_flag("quiet");
    let validate_only = args.get_flag("validate");
    let started = Instant::now();

    let structure = match read_pdb_path(Path::new(path), ReadOptions::default()) {
        Ok(structure) => structure,
        Err(err) => return fail(json, "input", path, &err.to_string(), 3),
    };
    let grid = match load_grid(Path::new(grid_path)) {
        Ok(grid) => grid,
        Err(err) => return fail(json, "input", path, &err.to_string(), 3),
    };
    let selection = CmapSelection {
        chain: args.get_one::<String>("chain").cloned(),
        sequence: args.get_one::<i32>("residue").copied(),
    };
    // `--chain` and `--residue` filter the report. The one grid still applies
    // to every residue that remains.
    let rules = [CmapRule {
        grid: 0,
        chain: None,
        residue_name: None,
    }];
    let assignment = match assign(&structure.system, &structure.topology, &rules, &selection) {
        Ok(assignment) => assignment,
        Err(err) => return fail(json, "input", path, &err.to_string(), 3),
    };

    let (energy_kj, force_error) = if validate_only {
        (None, None)
    } else {
        let mut system = structure.system.clone();
        install(&mut system, vec![grid], &assignment);
        let energy = system.energy_evaluator().cmap();
        let energy_kj = match units::to(energy, "kJ/mol") {
            Ok(value) => value,
            Err(err) => return fail(json, "execution", path, &err.to_string(), 4),
        };
        let force_error = max_force_relative_error(&system);
        if force_error > 1.0e-4 {
            return fail(
                json,
                "execution",
                path,
                &format!("CMAP force check failed: max relative error {force_error}"),
                4,
            );
        }
        if let Some(output) = args.get_one::<String>("output") {
            let energies = match energies_kj(&system) {
                Ok(energies) => energies,
                Err(err) => return fail(json, "execution", path, &err.to_string(), 4),
            };
            let text = cmap::sidecar(&assignment, &energies);
            if let Err(err) = fs::write(output, text) {
                return fail(json, "execution", path, &err.to_string(), 4);
            }
        }
        if let Some(view) = args.get_one::<String>("view") {
            let energies = match energies_kj(&system) {
                Ok(energies) => energies,
                Err(err) => return fail(json, "execution", path, &err.to_string(), 4),
            };
            let mut view_structure = structure.clone();
            for (residue, energy) in assignment.mapped.iter().zip(energies) {
                if let Some(stored) = view_structure.topology.residues.iter_mut().find(|stored| {
                    stored.chain == residue.chain && stored.sequence == residue.sequence
                }) {
                    for atom in &mut stored.atoms {
                        atom.b_factor = energy;
                    }
                }
            }
            match write_pdb(&view_structure, WriteOptions { conect: false }) {
                Ok(text) => {
                    if let Err(err) = fs::write(view, text) {
                        return fail(json, "execution", path, &err.to_string(), 4);
                    }
                }
                Err(err) => return fail(json, "execution", path, &err.to_string(), 4),
            }
        }
        (Some(energy_kj), Some(force_error))
    };

    if json {
        println!(
            "{}",
            success_json(
                path,
                grid_path,
                assignment.mapped.len(),
                assignment.skipped,
                energy_kj,
                force_error,
                started.elapsed().as_millis(),
            )
        );
    } else if !quiet {
        println!("cmap check: {} mapped, {} skipped", assignment.mapped.len(), assignment.skipped);
    }
    ExitCode::SUCCESS
}

fn energies_kj(system: &gumol_core::System) -> Result<Vec<f64>, String> {
    residue_energies(system)
        .into_iter()
        .map(|energy| units::to(energy, "kJ/mol").map_err(|err| err.to_string()))
        .collect()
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

fn check_command() -> Command {
    Command::new("check")
        .about("Evaluate a CMAP grid on a native PDB and check its Cartesian forces")
        .arg(Arg::new("structure").long("structure").required(true).value_name("FILE"))
        .arg(Arg::new("grid").long("grid").required(true).value_name("FILE"))
        .arg(
            Arg::new("residue")
                .long("residue")
                .value_name("N")
                .value_parser(clap::value_parser!(i32)),
        )
        .arg(Arg::new("chain").long("chain").value_name("ID"))
        .arg(Arg::new("output").long("output").value_name("FILE"))
        .arg(Arg::new("view").long("view").value_name("FILE"))
        .arg(Arg::new("validate").long("validate").action(clap::ArgAction::SetTrue))
}
