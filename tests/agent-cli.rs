// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::fs;
use std::process::Command;

fn fixture() -> String {
    format!("{}/tests/data/md-helium/nve-verlet.toml", env!("CARGO_MANIFEST_DIR"))
}

#[test]
fn validate_emits_one_json_status_object() {
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--validate", "--output-format", "json", &fixture()])
        .output()
        .expect("run gumol");

    assert!(output.status.success(), "stderr: {}", String::from_utf8_lossy(&output.stderr));
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"status\":\"ok\""));
    assert!(stdout.contains("\"operation\":\"validate\""));
    assert!(stdout.contains("\"atoms\":125"));
}

#[test]
fn invalid_input_has_json_error_and_stable_exit_code() {
    let missing = format!("{}/does-not-exist.toml", env!("CARGO_MANIFEST_DIR"));
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--validate", "--output-format", "json", &missing])
        .output()
        .expect("run gumol");

    assert_eq!(output.status.code(), Some(3));
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"status\":\"error\""));
    assert!(stdout.contains("\"phase\":\"input\""));
    assert!(stdout.contains("\"exit_code\":3"));
}

#[test]
fn invalid_arguments_keep_the_single_json_object_contract() {
    for arguments in [
        vec!["--require-gpu", "--validate", "--output-format", "json"],
        vec!["--unknown-option", "--output-format=json"],
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(arguments)
            .arg(fixture())
            .output()
            .expect("run gumol");
        assert_eq!(output.status.code(), Some(2));
        let stdout = String::from_utf8(output.stdout).unwrap();
        assert_eq!(stdout.lines().count(), 1);
        assert!(stdout.contains("\"schema_version\":2"));
        assert!(stdout.contains("\"phase\":\"arguments\""));
    }
}

#[test]
fn validate_does_not_create_configured_outputs() {
    let directory = tempfile::tempdir().unwrap();
    let output_path = directory.path().join("must-not-exist.dat");
    let input_path = directory.path().join("validate.toml");
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let input = format!(
        r#"[input]
version = 1

[[systems]]
file = "{structure}"
cell = 10

[[simulations]]
nsteps = 1
outputs = [{{type = "Energy", file = "{}", frequency = 1}}]

[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#,
        output_path.display()
    );
    fs::write(&input_path, input).unwrap();

    let status = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--validate", "--quiet"])
        .arg(&input_path)
        .status()
        .expect("run gumol");

    assert!(status.success());
    assert!(!output_path.exists());
}

#[test]
fn step_override_supports_fast_agent_smoke_runs() {
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "--steps",
            "0",
            "--no-radiation",
            "--output-format",
            "json",
            &fixture(),
        ])
        .output()
        .expect("run gumol");

    assert!(output.status.success(), "stderr: {}", String::from_utf8_lossy(&output.stderr));
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"operation\":\"run\""));
    assert!(stdout.contains("\"steps\":0"));
    assert!(stdout.contains("\"schema_version\":2"));
    assert!(stdout.contains("\"gpu_active\":false"));
    assert!(stdout.contains("\"gpu_force_calls\":0"));
    assert!(stdout.contains("\"gpu_fallback_calls\":0"));
}

#[cfg(not(feature = "gpu"))]
#[test]
fn require_gpu_fails_instead_of_reporting_a_successful_cpu_run() {
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "--require-gpu",
            "--steps",
            "0",
            "--output-format",
            "json",
            &fixture(),
        ])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(4));
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"schema_version\":2"));
    assert!(stdout.contains("\"phase\":\"gpu\""));
    assert!(stdout.contains("\"status\":\"error\""));
}

#[test]
fn gpu_requirement_cannot_be_confused_with_input_validation() {
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--require-gpu", "--validate", &fixture()])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
}
