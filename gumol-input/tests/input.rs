// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
#![allow(clippy::needless_return)]

use std::fs::File;
use std::io::prelude::*;
use std::path::{Path, PathBuf};
use std::{fs, io};

use walkdir::WalkDir;

use gumol_core::System;
use gumol_input::{Error, Input, InteractionsInput};

const TESTS_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests");

fn tests_path(relative: &str) -> PathBuf {
    PathBuf::from(TESTS_DIR).join(relative)
}

fn dummy_input_path() -> PathBuf {
    tests_path("simulation/good/md.toml")
}

fn parse_good_simulation(relative: &str) {
    let path = tests_path(relative);
    let content = read_fixture(&path);
    let _cleanup = TestsCleanup;
    let input = Input::from_str(path, &content).expect("valid TOML and input version");
    input.read().expect("simulation input should parse");
}

fn read_fixture(path: &Path) -> String {
    let mut content = String::new();
    File::open(path)
        .and_then(|mut file| file.read_to_string(&mut content))
        .unwrap_or_else(|err| panic!("could not read '{}': {err}", path.display()));
    content
}

fn get_error_message(content: &str) -> String {
    for line in content.lines() {
        let line = line.trim();
        if let Some(message) = line.strip_prefix("#^ ") {
            return message.into();
        }
    }

    panic!("no error message found; add one with the '#^ <message>' syntax");
}

fn assert_config_error<T>(result: Result<T, Error>, expected: &str) {
    match result {
        Err(Error::Config(reason)) => assert_eq!(reason, expected),
        Err(other) => panic!("expected Config error '{expected}', got {other}"),
        Ok(_) => panic!("expected Config error '{expected}', input parsed successfully"),
    }
}

fn run_bad_fixtures(root: &str) {
    let dir = tests_path(root);
    for entry in WalkDir::new(&dir).into_iter().map(Result::unwrap) {
        if !entry.file_type().is_file() {
            continue;
        }
        if entry.path().extension().is_none_or(|ext| ext != "toml") {
            continue;
        }

        let path = entry.path();
        let relative = path.strip_prefix(TESTS_DIR).expect("fixture under tests/");
        let content = read_fixture(path);
        if !content.contains("#^ ") {
            continue;
        }
        let case_count = content.split("+++").count();

        for (index, test_case) in content.split("+++").enumerate() {
            let label = if case_count > 1 {
                format!("{} ({}/{})", relative.display(), index + 1, case_count)
            } else {
                relative.display().to_string()
            };
            let message = get_error_message(test_case);
            let result =
                Input::from_str(dummy_input_path(), test_case).and_then(|input| input.read());

            assert_config_error(result, &message);
            let _ = label;
        }
    }
}

fn run_interactions_good(root: &str) {
    let dir = tests_path(root);
    for entry in WalkDir::new(&dir).into_iter().map(Result::unwrap) {
        if !entry.file_type().is_file() {
            continue;
        }
        if entry.path().extension().is_none_or(|ext| ext != "toml") {
            continue;
        }

        let path = entry.path();
        let relative = path.strip_prefix(TESTS_DIR).expect("fixture under tests/");
        let content = read_fixture(path);
        let case_count = content.split("+++").count();

        for (index, test_case) in content.split("+++").enumerate() {
            let label = if case_count > 1 {
                format!("{} ({}/{})", relative.display(), index + 1, case_count)
            } else {
                relative.display().to_string()
            };

            let mut system = System::new();
            let input = InteractionsInput::from_str(test_case)
                .unwrap_or_else(|err| panic!("{label}: valid interactions TOML: {err}"));
            input
                .read(&mut system)
                .unwrap_or_else(|err| panic!("{label}: interactions should parse: {err}"));
        }
    }
}

fn run_interactions_bad(root: &str) {
    let dir = tests_path(root);
    for entry in WalkDir::new(&dir).into_iter().map(Result::unwrap) {
        if !entry.file_type().is_file() {
            continue;
        }
        if entry.path().extension().is_none_or(|ext| ext != "toml") {
            continue;
        }

        let path = entry.path();
        let relative = path.strip_prefix(TESTS_DIR).expect("fixture under tests/");
        let content = read_fixture(path);
        let case_count = content.split("+++").count();

        for (index, test_case) in content.split("+++").enumerate() {
            let label = if case_count > 1 {
                format!("{} ({}/{})", relative.display(), index + 1, case_count)
            } else {
                relative.display().to_string()
            };
            let message = get_error_message(test_case);

            let mut system = System::new();
            let result = InteractionsInput::from_str(test_case)
                .and_then(|input| input.read(&mut system))
                .map_err(|err| err);

            match result {
                Err(Error::Config(reason)) => {
                    assert_eq!(reason, message, "{label}");
                }
                other => panic!("{label}: expected Config error '{message}', got {other:?}"),
            }
        }
    }
}

macro_rules! good_simulation_test {
    ($name:ident, $path:expr) => {
        #[test]
        fn $name() {
            parse_good_simulation($path);
        }
    };
}

good_simulation_test!(good_logging, "simulation/good/logging.toml");
good_simulation_test!(good_mc, "simulation/good/mc.toml");
good_simulation_test!(good_md, "simulation/good/md.toml");
good_simulation_test!(good_md_1, "simulation/good/md-1.toml");
good_simulation_test!(good_md_2, "simulation/good/md-2.toml");
good_simulation_test!(good_md_3, "simulation/good/md-3.toml");
good_simulation_test!(good_md_4, "simulation/good/md-4.toml");
good_simulation_test!(good_min, "simulation/good/min.toml");
good_simulation_test!(good_potentials, "simulation/good/potentials.toml");
good_simulation_test!(good_radiation, "simulation/good/radiation.toml");
good_simulation_test!(good_cascade, "simulation/good/cascade.toml");
good_simulation_test!(good_system, "simulation/good/system.toml");

#[test]
fn simulation_bad_fixtures() {
    run_bad_fixtures("simulation/bad");
}

#[test]
fn interactions_good_fixtures() {
    run_interactions_good("interactions/good");
}

#[test]
fn interactions_bad_fixtures() {
    run_interactions_bad("interactions/bad");
}

#[test]
fn radiation_block_disabled_with_options() {
    let path = tests_path("simulation/good/radiation.toml");
    let content = read_fixture(&path);
    let _cleanup = TestsCleanup;

    let config = Input::from_str(path, &content)
        .and_then(|input| input.read())
        .expect("radiation fixture should parse");

    let radiation = config.radiation.expect("radiation block should be present");
    assert!(!radiation.enabled);
    assert_eq!(radiation.environment.as_deref(), Some("mars_surface"));
    assert_eq!(radiation.sample_events, 4);
    assert_eq!(radiation.seed, 99);
    assert_eq!(radiation.cell_length_angstrom, Some(12.0));
}

#[test]
fn radiation_enabled_requires_environment() {
    let content = r#"
[input]
version = 1

[[systems]]
file = "../CO2.xyz"

[[simulations]]
nsteps = 1

[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"

[radiation]
enabled = true
"#;

    let _cleanup = TestsCleanup;
    let result = Input::from_str(dummy_input_path(), content).and_then(|input| input.read());
    assert_config_error(
        result,
        "radiation.enabled = true requires 'environment' (e.g. mars_surface)",
    );
}

#[test]
fn missing_simulations_section() {
    let path = tests_path("simulation/bad/missing-simulations.toml");
    let content = read_fixture(&path);
    let message = get_error_message(&content);

    let result = Input::from_str(path, &content).and_then(|input| input.read());
    assert_config_error(result, &message);
}

#[test]
fn bad_potential_in_system() {
    let path = tests_path("simulation/bad/bad-potential.toml");
    let content = read_fixture(&path);
    let message = get_error_message(&content);
    let _cleanup = TestsCleanup;

    let result = Input::from_str(path, &content).and_then(|input| input.read());
    assert_config_error(result, &message);
}

#[test]
fn bad_units_in_timestep() {
    let path = tests_path("simulation/bad/bad-units.toml");
    let content = read_fixture(&path);
    let _cleanup = TestsCleanup;

    let result = Input::from_str(path, &content).and_then(|input| input.read());
    match result {
        Err(Error::Unit(_)) => {}
        Err(other) => panic!("expected Unit parse error, got {other}"),
        Ok(_) => panic!("expected Unit parse error, input parsed successfully"),
    }
}

#[test]
fn cascade_settings_parsed() {
    let path = tests_path("simulation/good/cascade.toml");
    let content = read_fixture(&path);
    let _cleanup = TestsCleanup;

    let config = Input::from_str(path, &content)
        .and_then(|input| input.read())
        .expect("cascade fixture should parse");

    let cascade = config.cascade.expect("cascade settings should be present");
    assert_eq!(cascade.config.max_cascade_steps, 10);
    assert_eq!(cascade.config.output_frequency, 5);
    assert_eq!(cascade.particle.as_deref(), Some("Fe"));
    assert_eq!(cascade.config.damage_threshold, 0.5);
    assert_eq!(config.gpu_profile.as_deref(), Some("gtx_1050"));
    assert!(config.system.get_force_capping().is_some());
}

#[test]
fn cascade_draft_fixture_aliases() {
    let path = tests_path("simulation/good/cascade-draft.toml");
    let content = read_fixture(&path);
    let _cleanup = TestsCleanup;

    let config = Input::from_str(path, &content)
        .and_then(|input| input.read())
        .expect("cascade draft fixture should parse with alias keys");

    let cascade = config.cascade.expect("cascade settings should be present");
    assert_eq!(cascade.config.max_cascade_steps, 50_000);
    assert!((cascade.config.pka.energy_ev() - 10_000.0).abs() < 1e-6);
    assert_eq!(cascade.particle.as_deref(), Some("Fe"));
    assert!(config.radiation.is_none());
}

#[cfg(feature = "pme")]
#[test]
fn pme_coulomb_solver_parses_in_toml() {
    let content = r#"
[input]
version = 1

[coulomb]
pme = {cutoff = "9 A", spacing = "1.0 A", order = 6, alpha = "0.35 A^-1"}
"#;
    let mut system = System::new();
    let input = InteractionsInput::from_str(content).expect("valid PME TOML");
    input.read(&mut system).expect("PME coulomb solver should parse");
    assert!(system.coulomb_potential().is_some());
}

/// Cleanup temporary files after the tests
struct TestsCleanup;
impl Drop for TestsCleanup {
    fn drop(&mut self) {
        const REMOVE: &[&str] = &[
            "energy.dat",
            "filename.xyz",
            "cell.dat",
            "properties.dat",
            "file.log",
            "custom.dat",
            "stress.dat",
            "forces.xyz",
            "cascade_out.pdb",
        ];

        for file in REMOVE {
            if let Err(err) = fs::remove_file(file) {
                match err.kind() {
                    io::ErrorKind::NotFound => {}
                    _ => panic!("io error in cleanup code: {err}"),
                }
            }
        }
    }
}
