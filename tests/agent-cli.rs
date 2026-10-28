// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::fs;
use std::process::Command;

fn fixture() -> String {
    format!("{}/tests/data/md-helium/nve-verlet.toml", env!("CARGO_MANIFEST_DIR"))
}

#[test]
fn validation_rejects_bad_configuration_without_touching_outputs() {
    let dir = tempfile::tempdir().unwrap();
    let destination = dir.path().join("keep.dat");
    let logfile = dir.path().join("keep.log");
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    for (steps, frequency, typ, extra, timestep) in [
        ("-1", "1", "Energy", "", "1 fs"),
        ("1", "0", "Energy", "", "1 fs"),
        ("1", "-1", "Energy", "", "1 fs"),
        ("1", "1", "Unknown", "", "1 fs"),
        ("1", "1", "Custom", ", template = '{broken'", "1 fs"),
        ("1", "1", "Energy", "", "-1 fs"),
        ("1", "1", "Energy", "", "1e999 fs"),
    ] {
        fs::write(&destination, "preserve output").unwrap();
        fs::write(&logfile, "preserve log").unwrap();
        let config = format!(
            r#"[input]
version = 1
[log]
target = "{}"
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = {steps}
outputs = [{{type = "{typ}", file = "{}", frequency = {frequency}{extra}}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "{timestep}"
"#,
            logfile.display(),
            destination.display()
        );
        let input = dir.path().join("input.toml");
        fs::write(&input, config).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["--validate", "--output-format", "json"])
            .arg(&input)
            .output()
            .unwrap();
        assert_eq!(
            result.status.code(),
            Some(3),
            "case {steps}/{frequency}/{typ}/{timestep}: {:?}",
            result
        );
        let stdout = String::from_utf8(result.stdout).unwrap();
        assert_eq!(stdout.lines().count(), 1);
        assert!(stdout.contains("\"status\":\"error\""));
        assert_eq!(fs::read_to_string(&destination).unwrap(), "preserve output");
        assert_eq!(fs::read_to_string(&logfile).unwrap(), "preserve log");
    }
}

#[test]
fn cascade_step_override_limits_actual_integration() {
    let input = format!("{}/tests/data/cascade/smoke.toml", env!("CARGO_MANIFEST_DIR"));
    for steps in [0, 1, 3] {
        let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "--steps",
                &steps.to_string(),
                "--output-format",
                "json",
                &input,
            ])
            .output()
            .unwrap();
        assert!(result.status.success(), "{:?}", result);
        let stdout = String::from_utf8(result.stdout).unwrap();
        assert!(stdout.contains(&format!("\"completed_steps\":{steps}")), "{stdout}");
        assert!(stdout.contains("\"physical_time_fs\":"), "{stdout}");
        assert!(stdout.contains("\"completed\":false"), "{stdout}");
        if steps == 0 {
            assert!(stdout.contains("\"physical_time_fs\":0"), "{stdout}");
        }
    }
}

#[test]
fn physical_time_distinguishes_md_from_monte_carlo() {
    for (path, expected_time) in [
        (fixture(), "2"),
        (format!("{}/tests/data/mc-helium/nvt.toml", env!("CARGO_MANIFEST_DIR")), "null"),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["--steps", "2", "--output-format", "json", &path])
            .output()
            .unwrap();
        assert!(result.status.success(), "{:?}", result);
        let stdout = String::from_utf8(result.stdout).unwrap();
        assert_eq!(stdout.lines().count(), 1);
        assert!(stdout.contains("\"completed_steps\":2"), "{stdout}");
        assert!(stdout.contains(&format!("\"physical_time_fs\":{expected_time},")), "{stdout}");
        assert!(stdout.contains("\"cascade_report\":null"), "{stdout}");
    }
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
    assert!(stdout.contains("\"schema_version\":3"));
    assert!(!stdout.contains("\"family\""));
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
        vec![
            "--require-gpu-coulomb",
            "--validate",
            "--output-format",
            "json",
        ],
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
        assert!(stdout.contains("\"schema_version\":3"));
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
    assert!(stdout.contains("\"schema_version\":3"));
    assert!(stdout.contains("\"gpu_active\":false"));
    assert!(stdout.contains("\"gpu_force_calls\":0"));
    assert!(stdout.contains("\"gpu_fallback_calls\":0"));
    assert!(stdout.contains("\"gpu_coulomb_calls\":0"));
    assert!(stdout.contains("\"gpu_coulomb_fallback_calls\":0"));
    assert!(stdout.contains("\"gpu_coulomb_errors\":0"));
    assert!(stdout.contains("\"gpu_coulomb_active\":false"));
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
    assert!(stdout.contains("\"schema_version\":3"));
    assert!(stdout.contains("\"phase\":\"gpu\""));
    assert!(stdout.contains("\"status\":\"error\""));
}

#[cfg(not(feature = "gpu"))]
#[test]
fn require_gpu_coulomb_fails_when_the_binary_has_no_cuda() {
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "--require-gpu-coulomb",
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
    assert!(stdout.contains("\"schema_version\":3"));
    assert!(stdout.contains("\"phase\":\"execution\""));
    assert!(stdout.contains("without CUDA"));
}

#[test]
fn pdb_validate_emits_a_tools_object_and_rejects_a_truncated_atom() {
    let directory = tempfile::tempdir().unwrap();
    let pdb = directory.path().join("ala.pdb");
    fs::write(
        &pdb,
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nEND\n",
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["pdb", "validate", "--output-format", "json"])
        .arg(&pdb)
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"schema_version\":1"));
    assert!(stdout.contains("\"family\":\"tools\""));
    assert!(stdout.contains("\"operation\":\"pdb-validate\""));
    assert!(stdout.contains("\"atoms\":1"));
    assert!(stdout.contains("\"bond_source\":\"residue-library\""));

    let broken = directory.path().join("broken.pdb");
    fs::write(&broken, "ATOM short\n").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["pdb", "validate", "--output-format", "json"])
        .arg(&broken)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3));
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"schema_version\":1"));
    assert!(stdout.contains("\"family\":\"tools\""));
    assert!(stdout.contains("\"exit_code\":3"));
}

#[test]
fn pdb_validate_flag_does_not_create_or_change_outputs() {
    let directory = tempfile::tempdir().unwrap();
    let pdb = directory.path().join("ala.pdb");
    let destination = directory.path().join("copy.pdb");
    fs::write(
        &pdb,
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nEND\n",
    )
    .unwrap();
    fs::write(&destination, "preserve").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "pdb",
            "write",
            "--structure",
            pdb.to_str().unwrap(),
            "--output",
            destination.to_str().unwrap(),
            "--validate",
            "--output-format",
            "json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    assert_eq!(fs::read_to_string(&destination).unwrap(), "preserve");
    let peptide = directory.path().join("peptide.pdb");
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "pdb",
            "peptide",
            "--sequence",
            "AA",
            "--conformation",
            "extended",
            "--output",
            peptide.to_str().unwrap(),
            "--validate",
            "--output-format",
            "json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"operation\":\"pdb-peptide\""));
    assert!(stdout.contains("\"side_chains\":\"cb_only\""));
    assert!(!peptide.exists());
}

#[test]
fn native_pdb_reader_validates_inside_a_simulation_input() {
    let directory = tempfile::tempdir().unwrap();
    let pdb = directory.path().join("water.pdb");
    fs::write(
        &pdb,
        "HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O\nEND\n",
    )
    .unwrap();
    let input = directory.path().join("water.toml");
    fs::write(
        &input,
        format!(
            r#"[input]
version = 1
[[systems]]
file = "{}"
pdb_reader = "native"
cell = 20
[[simulations]]
nsteps = 0
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#,
            pdb.display()
        ),
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--validate", "--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"schema_version\":3"));
    assert!(stdout.contains("\"atoms\":1"));
    assert!(!stdout.contains("\"family\""));

    let xyz = directory.path().join("not.xyz");
    fs::write(&xyz, "1\n\nHe 0 0 0\n").unwrap();
    fs::write(
        &input,
        format!(
            r#"[input]
version = 1
[[systems]]
file = "{}"
pdb_reader = "native"
[[simulations]]
nsteps = 0
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#,
            xyz.display()
        ),
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--validate", "--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"schema_version\":3"));
}

#[test]
fn cmap_check_reports_a_force_error_and_validate_does_not_write() {
    let directory = tempfile::tempdir().unwrap();
    let structure = gumol_sim::pdb::build_peptide(&gumol_sim::pdb::PeptideRequest {
        sequence: "ACDEF".to_string(),
        conformation: "extended".to_string(),
        box_angstrom: None,
        charged_termini: false,
    })
    .unwrap();
    let pdb = directory.path().join("peptide.pdb");
    fs::write(
        &pdb,
        gumol_sim::pdb::write_pdb(&structure, gumol_sim::pdb::WriteOptions { conect: false })
            .unwrap(),
    )
    .unwrap();
    let grid = format!("{}/data/advanced/cmap/example.dat", env!("CARGO_MANIFEST_DIR"));
    let output_path = directory.path().join("peptide.cmap.json");
    let view = directory.path().join("peptide-view.pdb");
    fs::write(&output_path, "preserve sidecar").unwrap();
    fs::write(&view, "preserve view").unwrap();

    let validated = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "cmap",
            "check",
            "--validate",
            "--output-format",
            "json",
            "--structure",
        ])
        .arg(&pdb)
        .arg("--grid")
        .arg(&grid)
        .arg("--output")
        .arg(&output_path)
        .arg("--view")
        .arg(&view)
        .output()
        .unwrap();
    assert!(validated.status.success(), "{:?}", validated);
    let stdout = String::from_utf8(validated.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"family\":\"advanced-radiation\""));
    assert!(stdout.contains("\"operation\":\"cmap-check\""));
    assert!(stdout.contains("\"mapped_residues\":3"));
    assert!(stdout.contains("\"skipped_residues\":2"));
    assert!(stdout.contains("\"energy_kj_mol\":null"));
    assert!(stdout.contains("\"max_force_relative_error\":null"));
    assert_eq!(fs::read_to_string(&output_path).unwrap(), "preserve sidecar");
    assert_eq!(fs::read_to_string(&view).unwrap(), "preserve view");

    let checked = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["cmap", "check", "--output-format", "json", "--structure"])
        .arg(&pdb)
        .arg("--grid")
        .arg(&grid)
        .arg("--output")
        .arg(&output_path)
        .arg("--view")
        .arg(&view)
        .output()
        .unwrap();
    assert!(checked.status.success(), "{:?}", checked);
    let stdout = String::from_utf8(checked.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"status\":\"ok\""));
    assert!(!stdout.contains("\"energy_kj_mol\":null"));
    let sidecar = fs::read_to_string(&output_path).unwrap();
    assert!(sidecar.contains("\"phi_deg\""));
    assert!(sidecar.contains("\"energy_kj_mol\""));
    let view_text = fs::read_to_string(&view).unwrap();
    assert!(view_text.contains("ATOM"));
    assert!(view_text.contains("ALA"));
}

#[test]
fn cmap_simulation_runs_one_step_on_schema_3() {
    let directory = tempfile::tempdir().unwrap();
    let structure = gumol_sim::pdb::build_peptide(&gumol_sim::pdb::PeptideRequest {
        sequence: "ACDEF".to_string(),
        conformation: "extended".to_string(),
        box_angstrom: Some(40.0),
        charged_termini: false,
    })
    .unwrap();
    let pdb = directory.path().join("peptide.pdb");
    fs::write(
        &pdb,
        gumol_sim::pdb::write_pdb(&structure, gumol_sim::pdb::WriteOptions { conect: false })
            .unwrap(),
    )
    .unwrap();
    let grid = directory.path().join("flat.dat");
    fs::write(
        &grid,
        "units kJ/mol\nphi_min_deg -180\nphi_step_deg 180\nphi_count 2\npsi_min_deg -180\npsi_step_deg 180\npsi_count 2\n0 0 0 0\n",
    )
    .unwrap();
    let input = directory.path().join("run.toml");
    fs::write(
        &input,
        format!(
            r#"[input]
version = 1
[[systems]]
file = "{}"
pdb_reader = "native"
[[cmap]]
grid = "{}"
[[simulations]]
nsteps = 1
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
integrator = {{type = "Verlet"}}
"#,
            pdb.display(),
            grid.display()
        ),
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--steps", "1", "--no-radiation", "--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"schema_version\":3"));
    assert!(stdout.contains("\"operation\":\"run\""));
    assert!(stdout.contains("\"gpu_coulomb_active\":false"));
    assert!(!stdout.contains("\"family\""));
}

#[test]
fn gpu_requirement_cannot_be_confused_with_input_validation() {
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--require-gpu", "--validate", &fixture()])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
}
