// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::fs;
use std::process::Command;

fn fixture() -> String {
    format!("{}/tests/data/md-helium/nve-verlet.toml", env!("CARGO_MANIFEST_DIR"))
}

#[test]
fn cli_version_matches_the_build_checkout() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut expected = format!("gumol {}", env!("CARGO_PKG_VERSION"));
    if root.join(".git").exists() {
        let output = Command::new("git").current_dir(root).args(["describe", "--always"]).output();
        if let Some(output) = output.ok().filter(|output| output.status.success()) {
            expected.push('-');
            expected.push_str(std::str::from_utf8(&output.stdout).unwrap().trim());
        }
    }
    let version = Command::new(env!("CARGO_BIN_EXE_gumol")).arg("--version").output().unwrap();
    assert!(version.status.success());
    assert_eq!(String::from_utf8(version.stdout).unwrap().trim_end(), expected);
}

#[test]
fn constraint_history_validation_preserves_outputs_and_run_records_all_steps() {
    let dir = tempfile::tempdir().unwrap();
    let input = amber_diagnostic_inputs(dir.path());
    let topology = dir.path().join("system.prmtop");
    let text = fs::read_to_string(&topology).unwrap().replace(
        &format!("{:16.8E}{:16.8E}\n", 12.0, 12.0),
        &format!("{:16.8E}{:16.8E}\n", 12.0, 1.0),
    );
    fs::write(topology, text).unwrap();
    let text = fs::read_to_string(&input).unwrap()
        .replace("nsteps = 2", "nsteps = 2\noutputs = [{type = 'Constraints', file = 'constraints.jsonl', frequency = 1}]")
        .replace("timestep = \"1 fs\"", "timestep = \"1 fs\"\nintegrator = {type = 'VelocityVerlet', constraints = 'hydrogen-bonds'}");
    fs::write(&input, &text).unwrap();
    let history = dir.path().join("constraints.jsonl");
    fs::write(&history, "preserve existing history").unwrap();
    let validate = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(dir.path())
        .args(["--validate", "--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(validate.status.success(), "{}", String::from_utf8_lossy(&validate.stdout));
    let _: serde_json::Value = serde_json::from_slice(&validate.stdout).unwrap();
    assert_eq!(fs::read_to_string(&history).unwrap(), "preserve existing history");
    // A new attempt uses a new destination rather than truncating an old log.
    fs::write(&input, text.replace("constraints.jsonl", "fresh.jsonl")).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(dir.path())
        .args(["--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{} {}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    let _: serde_json::Value = serde_json::from_slice(&run.stdout).unwrap();
    let rows: Vec<serde_json::Value> = fs::read_to_string(dir.path().join("fresh.jsonl"))
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    assert_eq!(rows.len(), 4);
    assert_eq!(rows[0]["constraint_count"], 1);
    assert_eq!(rows[1]["step"], 1);
    assert_eq!(rows[2]["step"], 2);
    assert_eq!(rows[3]["completed_steps"], 2);
    assert_eq!(fs::read_to_string(&history).unwrap(), "preserve existing history");
}

#[test]
fn constraint_history_rejects_sampling_and_unconstrained_integrators_before_writing() {
    let dir = tempfile::tempdir().unwrap();
    let input = amber_diagnostic_inputs(dir.path());
    let original = fs::read_to_string(&input).unwrap();
    for (integrator, frequency) in [
        ("integrator = {type = 'VelocityVerlet', constraints = 'hydrogen-bonds'}\n", 2),
        ("", 1),
    ] {
        let text = original.replace("nsteps = 2", &format!("nsteps = 2\noutputs = [{{type = 'Constraints', file = 'never.jsonl', frequency = {frequency}}}]"))
            .replace("timestep = \"1 fs\"", &format!("timestep = \"1 fs\"\n{integrator}"));
        fs::write(&input, text).unwrap();
        let validate = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .current_dir(dir.path())
            .args(["--validate", "--output-format", "json"])
            .arg(&input)
            .output()
            .unwrap();
        assert!(!validate.status.success());
        let _: serde_json::Value = serde_json::from_slice(&validate.stdout).unwrap();
        assert!(!dir.path().join("never.jsonl").exists());
    }
}

#[test]
fn experimental_molecular_pressure_cli_validates_before_opening_outputs() {
    let dir = tempfile::tempdir().unwrap();
    let input = amber_diagnostic_inputs(dir.path());
    let base = fs::read_to_string(&input).unwrap().replace(
        "nsteps = 2",
        "nsteps = 2\noutputs = [{type = 'Cell', file = 'cell.dat', frequency = 1}]",
    );
    let barostat = "barostat = {type = 'ExperimentalMolecularMonteCarlo', temperature = '300 K', pressure = '1 bar', volume_change = '10 A^3', interval = 1, coupling = 'semi-isotropic', seed = 19}\n";
    let valid = base.replace("timestep = \"1 fs\"", &format!("timestep = \"1 fs\"\n{barostat}"));
    let output = dir.path().join("cell.dat");
    fs::write(&output, "preserve this output").unwrap();
    let run = |text: &str, validate: bool| {
        fs::write(&input, text).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
        command.current_dir(dir.path()).args(["--output-format", "json"]);
        if validate {
            command.arg("--validate");
        }
        command.arg(&input).output().unwrap()
    };
    let result = run(&valid, true);
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let _: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(fs::read_to_string(&output).unwrap(), "preserve this output");
    for invalid in [
        valid.replace("init = \"300 K\"", "init = \"0 K\""),
        valid.replace("temperature = '300 K'", "temperature = '310 K'"),
        valid.replace("interval = 1", "interval = 0"),
        valid.replace("coupling = 'semi-isotropic'", "coupling = 'unknown'"),
        valid.replace("seed = 19", "seed = 19, unexpected = true"),
    ] {
        let result = run(&invalid, false);
        assert!(!result.status.success());
        let _: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
        assert_eq!(fs::read_to_string(&output).unwrap(), "preserve this output");
    }
    let crd = dir.path().join("system.inpcrd");
    let original_crd = fs::read_to_string(&crd).unwrap();
    fs::write(&crd, original_crd.replace("90.0 90.0 90.0", "90.0 90.0 80.0")).unwrap();
    assert!(!run(&valid, false).status.success());
    assert_eq!(fs::read_to_string(&output).unwrap(), "preserve this output");
    fs::write(crd, original_crd).unwrap();
    let result = run(&valid, false);
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let _: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert!(fs::read_to_string(output).unwrap().contains("#"));
}

fn isolated_input(
    structure: &str,
    output: &str,
    velocity_seed: u64,
    thermostat_seed: u64,
) -> String {
    format!(
        r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
velocities = {{init = "300 K", seed = {velocity_seed}}}
[[simulations]]
nsteps = 2
outputs = [{{type = "Trajectory", file = "{output}", frequency = 1}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
thermostat = {{type = "CSVR", temperature = "300 K", timestep = 100, seed = {thermostat_seed}}}
"#
    )
}

fn amber_diagnostic_inputs(dir: &std::path::Path) -> std::path::PathBuf {
    let floats = |values: &[f64]| {
        format!("{}\n", values.iter().map(|value| format!("{value:16.8E}")).collect::<String>())
    };
    let ints = |values: &[i64]| {
        format!("{}\n", values.iter().map(|value| format!("{value:8}")).collect::<String>())
    };
    let topology = format!(
        "%FLAG TITLE\n%FORMAT(20a4)\ntest\n\
         %FLAG CHARGE\n%FORMAT(5E16.8)\n{}\
         %FLAG MASS\n%FORMAT(5E16.8)\n{}\
         %FLAG ATOM_TYPE_INDEX\n%FORMAT(10I8)\n{}\
         %FLAG NONBONDED_PARM_INDEX\n%FORMAT(10I8)\n{}\
         %FLAG BOND_FORCE_CONSTANT\n%FORMAT(5E16.8)\n{}\
         %FLAG BOND_EQUIL_VALUE\n%FORMAT(5E16.8)\n{}\
         %FLAG BONDS_WITHOUT_HYDROGEN\n%FORMAT(10I8)\n{}\
         %FLAG LENNARD_JONES_ACOEF\n%FORMAT(5E16.8)\n{}\
         %FLAG LENNARD_JONES_BCOEF\n%FORMAT(5E16.8)\n{}\
         %FLAG AMBER_ATOM_TYPE\n%FORMAT(20a4)\nCT  CT  \n",
        floats(&[0.0, 0.0]),
        floats(&[12.0, 12.0]),
        ints(&[1, 1]),
        ints(&[1]),
        floats(&[100.0]),
        floats(&[1.0]),
        ints(&[0, 3, 1]),
        floats(&[0.0]),
        floats(&[0.0]),
    );
    fs::write(dir.join("system.prmtop"), topology).unwrap();
    fs::write(dir.join("system.inpcrd"), "bond\n       2\n   0.0000000   0.0000000   0.0000000   1.2000000   0.0000000   0.0000000\n   0.0 0.0 0.0 0.0 0.0 0.0\n   30.0 30.0 30.0 90.0 90.0 90.0\n").unwrap();
    let input = dir.join("amber.toml");
    fs::write(
        &input,
        r#"[input]
version = 1
[[systems]]
amber_prmtop = "system.prmtop"
amber_inpcrd = "system.inpcrd"
velocities = {init = "300 K", seed = 11}
[[simulations]]
nsteps = 2
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
thermostat = {type = "CSVR", temperature = "300 K", timestep = 100, seed = 17}
"#,
    )
    .unwrap();
    input
}

fn amber_diagnostic_fixture(dir: &std::path::Path) -> std::path::PathBuf {
    let input = amber_diagnostic_inputs(dir);
    let attempt = dir.join("attempt");
    let run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--run-id",
            "amber",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(input)
        .output()
        .unwrap();
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stdout));
    attempt
}

fn amber_assembly_fixture(dir: &std::path::Path) -> std::path::PathBuf {
    let floats = |values: &[f64]| {
        format!("{}\n", values.iter().map(|value| format!("{value:16.8E}")).collect::<String>())
    };
    let ints = |values: &[i64]| {
        format!("{}\n", values.iter().map(|value| format!("{value:8}")).collect::<String>())
    };
    let topology = format!(
        "%FLAG TITLE\n%FORMAT(20a4)\ntest\n\
         %FLAG CHARGE\n%FORMAT(5E16.8)\n{}\
         %FLAG MASS\n%FORMAT(5E16.8)\n{}\
         %FLAG ATOM_TYPE_INDEX\n%FORMAT(10I8)\n{}\
         %FLAG NONBONDED_PARM_INDEX\n%FORMAT(10I8)\n{}\
         %FLAG BOND_FORCE_CONSTANT\n%FORMAT(5E16.8)\n{}\
         %FLAG BOND_EQUIL_VALUE\n%FORMAT(5E16.8)\n{}\
         %FLAG BONDS_WITHOUT_HYDROGEN\n%FORMAT(10I8)\n{}\
         %FLAG LENNARD_JONES_ACOEF\n%FORMAT(5E16.8)\n{}\
         %FLAG LENNARD_JONES_BCOEF\n%FORMAT(5E16.8)\n{}\
         %FLAG AMBER_ATOM_TYPE\n%FORMAT(20a4)\nCT  CT  CT  CT  \n",
        floats(&[0.0; 4]),
        floats(&[12.0; 4]),
        ints(&[1; 4]),
        ints(&[1]),
        floats(&[100.0]),
        floats(&[1.0]),
        ints(&[0, 3, 1, 6, 9, 1]),
        floats(&[0.0]),
        floats(&[0.0]),
    );
    fs::write(dir.join("system.prmtop"), topology).unwrap();
    fs::write(dir.join("system.inpcrd"), "assembly\n       4\n  14.6000000 0.0 0.0  -14.6000000 0.0 0.0  -14.2000000 0.5 0.0  -13.4000000 0.5 0.0\n  0.0 0.0 0.0  0.0 0.0 0.0  0.0 0.0 0.0  0.0 0.0 0.0\n  30.0 30.0 30.0 90.0 90.0 90.0\n").unwrap();
    let input = dir.join("assembly.toml");
    fs::write(&input, "[input]\nversion = 1\n[[systems]]\namber_prmtop = 'system.prmtop'\namber_inpcrd = 'system.inpcrd'\nvelocities = {init = '300 K', seed = 11}\n[[simulations]]\nnsteps = 2\noutputs = [{type = 'Trajectory', file = 'assembly.trr', frequency = 1}]\n[simulations.propagator]\ntype = 'MolecularDynamics'\ntimestep = '0.1 fs'\nthermostat = {type = 'CSVR', temperature = '300 K', timestep = 100, seed = 17}\n").unwrap();
    let attempt = dir.join("assembly-attempt");
    let run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "assembly",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{} {}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    attempt
}

#[test]
fn experimental_variable_amber_capture_feeds_verified_offline_analysis() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let _ = amber_assembly_fixture(dir.path());
    let topology_path = dir.path().join("system.prmtop");
    let topology = fs::read_to_string(&topology_path).unwrap();
    let old_mass = format!("{:16.8E}{:16.8E}{:16.8E}{:16.8E}", 12.0, 12.0, 12.0, 12.0);
    let new_mass = format!("{:16.8E}{:16.8E}{:16.8E}{:16.8E}", 12.0, 1.0, 12.0, 1.0);
    assert!(topology.contains(&old_mass));
    fs::write(&topology_path, topology.replace(&old_mass, &new_mass)).unwrap();
    fs::write(dir.path().join("system.inpcrd"), "dimers\n       4\n  14.6000000 0.0 0.0  -14.4000000 0.0 0.0   5.0 5.0 5.0   6.0 5.0 5.0\n   0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n   30.0 30.0 30.0 90.0 90.0 90.0\n").unwrap();
    let input = dir.path().join("assembly.toml");
    let config = fs::read_to_string(&input).unwrap().replace("nsteps = 2", "nsteps = 100")
        .replace("assembly.trr", "variable.trr")
        .replace("timestep = '0.1 fs'", "timestep = '1 fs'\nintegrator = {type = 'VelocityVerlet', constraints = 'hydrogen-bonds'}");
    fs::write(&input, config).unwrap();
    let attempt = dir.path().join("variable-attempt");
    let run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "--output-format",
            "json",
            "isolated-run",
            "--capture-final",
            "--experimental-variable-cell",
            "--run-id",
            "variable",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{} {}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    let response: serde_json::Value = serde_json::from_slice(&run.stdout).unwrap();
    assert_eq!(response["schema_version"], 1);
    assert_eq!(response["operation"], "isolated-run");
    assert_eq!(response["status"], "ok");
    let record_bytes = fs::read(attempt.join("record.json")).unwrap();
    let record: serde_json::Value = serde_json::from_slice(&record_bytes).unwrap();
    assert_eq!(record["schema_version"], 3);
    assert_eq!(record["capture"]["version"], 5);
    assert_eq!(
        record["outputs"][0]["segment"]["cell_policy"],
        "variable-positive-orthorhombic-v1"
    );
    let source_hash = format!("{:x}", Sha256::digest(&record_bytes));
    let verify = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-diagnostic", "--attempt"])
        .arg(&attempt)
        .arg("--capture")
        .arg(attempt.join("capture.json"))
        .args(["--record-sha256", &source_hash])
        .output()
        .unwrap();
    assert!(verify.status.success(), "{}", String::from_utf8_lossy(&verify.stdout));
    let verified: serde_json::Value = serde_json::from_slice(&verify.stdout).unwrap();
    assert_eq!(
        verified["detail"]["component_scope"],
        "experimental-variable-phase-and-csvr-settings; no integrator state or restart"
    );
    let selections = dir.path().join("variable-selections.toml");
    fs::write(&selections, "timestep = '1 fs'\nblock = '10 fs'\n[[observable]]\nname = 'pair'\nkind = 'distance'\nfirst = 0\nsecond = 1\n").unwrap();
    let output = dir.path().join("variable-analysis");
    let analyze = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["offline-analysis", "--attempt"])
        .arg(&attempt)
        .arg("--selections")
        .arg(&selections)
        .arg("--output")
        .arg(&output)
        .args([
            "--record-sha256",
            &source_hash,
            "--accept-stored-coordinates",
        ])
        .output()
        .unwrap();
    assert!(
        analyze.status.success(),
        "{} {}",
        String::from_utf8_lossy(&analyze.stdout),
        String::from_utf8_lossy(&analyze.stderr)
    );
    let analysis_bytes = fs::read(output.join("record.json")).unwrap();
    let analysis: serde_json::Value = serde_json::from_slice(&analysis_bytes).unwrap();
    assert_eq!(analysis["schema_version"], 4);
    assert_eq!(analysis["cell_policy"], "variable-positive-orthorhombic-per-frame-v1");
    let analysis_hash = format!("{:x}", Sha256::digest(&analysis_bytes));
    let verify_analysis = |source_pin: &str, analysis_pin: &str| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["verify-offline-analysis", "--analysis"])
            .arg(&output)
            .args([
                "--record-sha256",
                source_pin,
                "--analysis-record-sha256",
                analysis_pin,
            ])
            .output()
            .unwrap()
    };
    assert!(verify_analysis(&source_hash, &analysis_hash).status.success());
    assert!(!verify_analysis(&"0".repeat(64), &analysis_hash).status.success());
    assert!(!verify_analysis(&source_hash, &"0".repeat(64)).status.success());
    let mut trajectory =
        chemfiles::Trajectory::open(attempt.join("outputs/variable.trr"), 'r').unwrap();
    let mut first = chemfiles::Frame::new();
    trajectory.read(&mut first).unwrap();
    let mut last = first.clone();
    for _ in 1..100 {
        trajectory.read(&mut last).unwrap();
    }
    let initial_cell = first.cell().matrix()[0][0];
    let last_cell = last.cell().matrix()[0][0];
    assert!((last_cell - initial_cell).abs() > 0.01);
    let mut delta = last.positions()[1][0] - last.positions()[0][0];
    delta -= (delta / last_cell).round() * last_cell;
    let dy = last.positions()[1][1] - last.positions()[0][1];
    let dz = last.positions()[1][2] - last.positions()[0][2];
    let expected_distance = (delta * delta + dy * dy + dz * dz).sqrt();
    let mut stale_delta = last.positions()[1][0] - last.positions()[0][0];
    stale_delta -= (stale_delta / initial_cell).round() * initial_cell;
    let stale_distance = (stale_delta * stale_delta + dy * dy + dz * dz).sqrt();
    assert!((stale_distance - expected_distance).abs() > 0.01);
    let report = fs::read_to_string(output.join("analysis.txt")).unwrap();
    let rows: Vec<Vec<f64>> = report
        .lines()
        .skip_while(|line| !line.starts_with("# step "))
        .skip(1)
        .take_while(|line| !line.starts_with('#'))
        .map(|line| line.split_whitespace().map(|v| v.parse().unwrap()).collect())
        .collect();
    assert_eq!(rows.len(), 100);
    assert!((rows[99][2] - expected_distance).abs() < 1e-6, "{report}");
    let export_variable = |source_pin: &str, analysis_pin: &str| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "--output-format",
                "json",
                "verified-variable-cell-series",
                "--analysis",
            ])
            .arg(&output)
            .args([
                "--record-sha256",
                source_pin,
                "--analysis-record-sha256",
                analysis_pin,
            ])
            .output()
            .unwrap()
    };
    let exported = export_variable(&source_hash, &analysis_hash);
    assert!(exported.status.success(), "{}", String::from_utf8_lossy(&exported.stdout));
    let series: serde_json::Value = serde_json::from_slice(&exported.stdout).unwrap();
    assert_eq!(series["schema_version"], 2);
    assert_eq!(series["operation"], "verified-variable-cell-series");
    assert_eq!(series["detail"]["version"], 2);
    assert_eq!(series["detail"]["cell_mode"], "variable-orthorhombic");
    assert_eq!(series["detail"]["source"]["cell_trace_policy"], "capture-per-frame-binary64-v1");
    assert_eq!(
        series["detail"]["source"]["execution_profile"],
        record["experimental_variable_cell"]
    );
    assert_eq!(series["detail"]["frame_count"], 100);
    assert_eq!(series["detail"]["frames"][0]["step"], 1);
    assert_eq!(series["detail"]["frames"][99]["step"], 100);
    assert!(
        (series["detail"]["frames"][0]["a_angstrom"][0].as_f64().unwrap() - initial_cell).abs()
            < 1e-10
    );
    assert!(
        (series["detail"]["frames"][99]["a_angstrom"][0].as_f64().unwrap() - last_cell).abs()
            < 1e-10
    );
    for bad in [
        export_variable(&"0".repeat(64), &analysis_hash),
        export_variable(&source_hash, &"0".repeat(64)),
    ] {
        assert!(!bad.status.success());
        let error: serde_json::Value = serde_json::from_slice(&bad.stdout).unwrap();
        assert_eq!(error["schema_version"], 2);
        assert_eq!(error["status"], "error");
    }
    // Even when an attacker recomputes the envelope and run-record digests,
    // the final cell and thermostat settings must match independently checked
    // trajectory and configuration data.
    let capture_path = attempt.join("capture.json");
    let original_capture = fs::read(&capture_path).unwrap();
    for field in ["cell", "frame cell", "thermostat"] {
        let mut envelope: serde_json::Value = serde_json::from_slice(&original_capture).unwrap();
        let mut payload: serde_json::Value =
            serde_json::from_str(envelope["payload"].as_str().unwrap()).unwrap();
        let mut bundle: serde_json::Value =
            serde_json::from_str(payload["bundle"].as_str().unwrap()).unwrap();
        if field == "cell" {
            bundle["phase"]["cell_bits"][0][0] =
                serde_json::json!(format!("{:016x}", 100.0f64.to_bits()));
        } else if field == "frame cell" {
            bundle["frame_cells_bits"][0][0][0] =
                serde_json::json!(format!("{:016x}", 100.0f64.to_bits()));
        } else {
            bundle["csvr_random_state"]["tau_bits"] =
                serde_json::json!(format!("{:016x}", 1.0f64.to_bits()));
        }
        payload["bundle"] = serde_json::json!(serde_json::to_string(&bundle).unwrap());
        let encoded_payload = serde_json::to_string(&payload).unwrap();
        envelope["sha256"] =
            serde_json::json!(format!("{:x}", Sha256::digest(encoded_payload.as_bytes())));
        envelope["payload"] = serde_json::json!(encoded_payload);
        let changed_capture = serde_json::to_vec(&envelope).unwrap();
        fs::write(&capture_path, &changed_capture).unwrap();
        let mut changed_record = record.clone();
        changed_record["capture"]["size"] = serde_json::json!(changed_capture.len());
        changed_record["capture"]["sha256"] =
            serde_json::json!(format!("{:x}", Sha256::digest(&changed_capture)));
        let changed_record_bytes = serde_json::to_vec(&changed_record).unwrap();
        fs::write(attempt.join("record.json"), &changed_record_bytes).unwrap();
        let changed_pin = format!("{:x}", Sha256::digest(&changed_record_bytes));
        let checked = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["verify-diagnostic", "--attempt"])
            .arg(&attempt)
            .arg("--capture")
            .arg(&capture_path)
            .args(["--record-sha256", &changed_pin])
            .output()
            .unwrap();
        assert!(!checked.status.success(), "modified {field} was accepted");
        let message = String::from_utf8_lossy(&checked.stdout);
        let expected = match field {
            "cell" => "final trajectory cell",
            "frame cell" => "captured per-frame cell",
            _ => "CSVR thermostat settings",
        };
        assert!(message.contains(expected), "unexpected {field} rejection: {message}");
    }
    fs::write(&capture_path, &original_capture).unwrap();
    fs::write(attempt.join("record.json"), &record_bytes).unwrap();
    let snapshot = output.join("trajectory.trr");
    let original = fs::read(&snapshot).unwrap();
    let mut changed = original.clone();
    changed[0] ^= 1;
    fs::write(&snapshot, changed).unwrap();
    assert!(!verify_analysis(&source_hash, &analysis_hash).status.success());
    assert!(!export_variable(&source_hash, &analysis_hash).status.success());
    fs::write(&snapshot, original).unwrap();
    assert!(verify_analysis(&source_hash, &analysis_hash).status.success());
    for file in [
        attempt.join("capture.json"),
        attempt.join("inputs/amber_prmtop.prmtop"),
        output.join("record.json"),
    ] {
        let saved = fs::read(&file).unwrap();
        let mut changed = saved.clone();
        changed.push(b' ');
        fs::write(&file, changed).unwrap();
        assert!(!verify_analysis(&source_hash, &analysis_hash).status.success());
        assert!(!export_variable(&source_hash, &analysis_hash).status.success());
        fs::write(&file, saved).unwrap();
    }
    let cell_export = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verified-cell-series", "--analysis"])
        .arg(&output)
        .args([
            "--record-sha256",
            &source_hash,
            "--analysis-record-sha256",
            &analysis_hash,
        ])
        .output()
        .unwrap();
    assert!(!cell_export.status.success());
    let fresh_output = dir.path().join("variable-fresh-diagnostic");
    let fresh = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["diagnostic-capture", "--attempt"])
        .arg(&attempt)
        .arg("--output")
        .arg(&fresh_output)
        .args(["--steps", "1"])
        .output()
        .unwrap();
    assert!(!fresh.status.success());
    assert!(!fresh_output.exists());
    let unsupported = dir.path().join("variable-whole");
    let rejected = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["offline-analysis", "--attempt"])
        .arg(&attempt)
        .arg("--selections")
        .arg(&selections)
        .arg("--output")
        .arg(&unsupported)
        .args(["--whole-molecule-max-bond", "2.0"])
        .output()
        .unwrap();
    assert!(!rejected.status.success());
    assert!(!unsupported.exists());
}

#[test]
fn experimental_variable_amber_failure_does_not_publish_a_capture() {
    let dir = tempfile::tempdir().unwrap();
    let _ = amber_diagnostic_fixture(dir.path());
    let topology_path = dir.path().join("system.prmtop");
    let topology = fs::read_to_string(&topology_path).unwrap();
    let old_mass = format!("{:16.8E}{:16.8E}", 12.0, 12.0);
    let new_mass = format!("{:16.8E}{:16.8E}", 12.0, 1.0);
    fs::write(&topology_path, topology.replace(&old_mass, &new_mass)).unwrap();
    let input = dir.path().join("amber.toml");
    let original = fs::read_to_string(&input).unwrap();
    let with_output = original.replace(
        "nsteps = 2",
        "nsteps = 2\noutputs = [{type = 'Trajectory', file = 'variable.trr', frequency = 1}]",
    );
    let invalid_attempt = dir.path().join("invalid-constraints");
    fs::write(&input, &with_output).unwrap();
    let run = |attempt: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "--output-format",
                "json",
                "isolated-run",
                "--capture-final",
                "--experimental-variable-cell",
                "--run-id",
                "failure",
                "--attempt-id",
                "1",
                "--attempt",
            ])
            .arg(attempt)
            .arg(&input)
            .output()
            .unwrap()
    };
    assert!(!run(&invalid_attempt).status.success());
    assert!(!invalid_attempt.join("capture.json").exists());
    let constrained = with_output.replace("timestep = \"1 fs\"", "timestep = \"1 fs\"\nintegrator = {type = 'VelocityVerlet', constraints = 'hydrogen-bonds'}");
    fs::write(&input, constrained).unwrap();
    let attempt = dir.path().join("degenerate-temperature");
    let failed = run(&attempt);
    assert!(!failed.status.success());
    let response: serde_json::Value = serde_json::from_slice(&failed.stdout).unwrap();
    assert_eq!(response["schema_version"], 1);
    assert_eq!(response["status"], "error");
    let record: serde_json::Value =
        serde_json::from_slice(&fs::read(attempt.join("record.json")).unwrap()).unwrap();
    assert_eq!(record["state"], "failed");
    assert!(record["failure"].as_str().unwrap().contains("positive temperature"));
    assert!(!attempt.join("capture.json").exists());
}

#[test]
fn diagnostic_capture_verifies_recorded_bytes_and_detects_tampering() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let attempt = amber_diagnostic_fixture(dir.path());
    let output = dir.path().join("diagnostic");
    let run_capture = |out: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["diagnostic-capture", "--attempt"])
            .arg(&attempt)
            .arg("--output")
            .arg(out)
            .args(["--steps", "2"])
            .output()
            .unwrap()
    };
    let result = run_capture(&output);
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let response: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(response["operation"], "diagnostic-capture");
    assert_eq!(response["status"], "ok");
    let record: serde_json::Value =
        serde_json::from_slice(&fs::read(attempt.join("record.json")).unwrap()).unwrap();
    assert_eq!(response["detail"]["input_bundle_sha256"], record["input_bundle"]["sha256"]);
    let capture = output.join("record.json");
    let original = fs::read(&capture).unwrap();
    let envelope: serde_json::Value = serde_json::from_slice(&original).unwrap();
    let payload: serde_json::Value =
        serde_json::from_str(envelope["payload"].as_str().unwrap()).unwrap();
    assert_eq!(payload["source"]["input_bundle_sha256"], record["input_bundle"]["sha256"]);
    assert_eq!(payload["steps"], 2);
    assert_eq!(payload["velocity_source"], "amber-inpcrd");
    let verify = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["verify-diagnostic", "--attempt"])
            .arg(&attempt)
            .arg("--capture")
            .arg(&capture)
            .output()
            .unwrap()
    };
    let checked = verify();
    assert!(checked.status.success(), "{}", String::from_utf8_lossy(&checked.stdout));
    let checked_json: serde_json::Value = serde_json::from_slice(&checked.stdout).unwrap();
    assert_eq!(
        checked_json["detail"]["verification"],
        "integrity-and-component-consistency-only"
    );
    assert!(!run_capture(&output).status.success());
    assert_eq!(fs::read(&capture).unwrap(), original);

    let mut changed: serde_json::Value = serde_json::from_slice(&original).unwrap();
    changed["payload"] = serde_json::json!("corrupt");
    fs::write(&capture, serde_json::to_vec(&changed).unwrap()).unwrap();
    assert!(!verify().status.success());
    fs::write(&capture, &original).unwrap();
    // Recomputing the outer checksum cannot hide contradictory step metadata.
    let mut changed: serde_json::Value = serde_json::from_slice(&original).unwrap();
    let mut payload: serde_json::Value =
        serde_json::from_str(changed["payload"].as_str().unwrap()).unwrap();
    payload["steps"] = serde_json::json!(3);
    let changed_payload = serde_json::to_string(&payload).unwrap();
    changed["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(changed_payload.as_bytes())));
    changed["payload"] = serde_json::json!(changed_payload);
    fs::write(&capture, serde_json::to_vec(&changed).unwrap()).unwrap();
    assert!(!verify().status.success());
    fs::write(&capture, &original).unwrap();
    let top = attempt.join("inputs/amber_prmtop.prmtop");
    let original_top = fs::read(&top).unwrap();
    let mut altered = original_top.clone();
    altered[0] ^= 1;
    fs::write(&top, &altered).unwrap();
    assert!(!verify().status.success());
    let bad_output = dir.path().join("bad");
    assert!(!run_capture(&bad_output).status.success());
    assert!(!bad_output.exists());
    fs::write(&top, &original_top).unwrap();
    let record_path = attempt.join("record.json");
    let record_bytes = fs::read(&record_path).unwrap();
    let mut altered_record = record.clone();
    altered_record["executable"]["sha256"] = serde_json::json!("0".repeat(64));
    fs::write(&record_path, serde_json::to_vec(&altered_record).unwrap()).unwrap();
    assert!(!verify().status.success());
    let mut altered_record = record.clone();
    altered_record["input_bundle"]["sha256"] = serde_json::json!("0".repeat(64));
    fs::write(&record_path, serde_json::to_vec(&altered_record).unwrap()).unwrap();
    assert!(!run_capture(&bad_output).status.success());
    assert!(!bad_output.exists());
    let mut altered_record = record.clone();
    altered_record["input_verification"]["before_completion"] = serde_json::Value::Null;
    fs::write(&record_path, serde_json::to_vec(&altered_record).unwrap()).unwrap();
    assert!(!verify().status.success());
    fs::write(&record_path, record_bytes).unwrap();
    assert!(verify().status.success());
}

#[test]
fn offline_whole_molecule_mode_reconstructs_wrapped_bonded_coordinates() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let _ = amber_diagnostic_fixture(dir.path());
    let coord = dir.path().join("system.inpcrd");
    fs::write(&coord, "bond\n       2\n  14.6000000 0.0 0.0  -14.2000000 0.0 0.0\n   0.0 0.0 0.0 0.0 0.0 0.0\n   30.0 30.0 30.0 90.0 90.0 90.0\n").unwrap();
    let input = dir.path().join("amber.toml");
    let text = fs::read_to_string(&input).unwrap();
    fs::write(
        &input,
        text.replace("1 fs", "0.1 fs").replace(
            "nsteps = 2",
            "nsteps = 2\noutputs = [{type = 'Trajectory', file = 'wrapped.trr', frequency = 1}]",
        ),
    )
    .unwrap();
    let attempt = dir.path().join("wrapped-attempt");
    let run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "wrapped",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{} {}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    let selections = dir.path().join("whole.toml");
    let text = "timestep = '0.1 fs'\nblock = '1 fs'\n[[selection]]\nname = 'bonded'\nindex = [0, 1]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'bonded'\n[[observable]]\nname = 'rmsd'\nkind = 'rmsd'\nselection = 'bonded'\n[[observable]]\nname = 'rmsf'\nkind = 'rmsf'\nselection = 'bonded'\n";
    fs::write(&selections, text).unwrap();
    let output = dir.path().join("whole-analysis");
    let analyze = |output: &std::path::Path, bound: &str| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["offline-analysis", "--attempt"])
            .arg(&attempt)
            .arg("--selections")
            .arg(&selections)
            .arg("--output")
            .arg(output)
            .args(["--whole-molecule-max-bond", bound])
            .output()
            .unwrap()
    };
    let result = analyze(&output, "2.0");
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let record_path = output.join("record.json");
    let record_bytes = fs::read(&record_path).unwrap();
    let record: serde_json::Value = serde_json::from_slice(&record_bytes).unwrap();
    assert_eq!(record["schema_version"], 2);
    assert_eq!(record["coordinate_policy"], "whole-molecule-orthorhombic-v1");
    assert_eq!(record["reconstruction"]["atom_indices"], serde_json::json!([0, 1]));
    let report = fs::read_to_string(output.join("analysis.txt")).unwrap();
    assert!(report.contains(
        "# coordinate_policy whole-molecule-orthorhombic-v1 molecule 0 max_bond_A 2 atoms 2"
    ));
    let rows: Vec<Vec<f64>> = report
        .lines()
        .skip_while(|line| !line.starts_with("# step "))
        .skip(1)
        .take_while(|line| !line.starts_with('#'))
        .map(|line| line.split_whitespace().map(|value| value.parse().unwrap()).collect())
        .collect();
    assert_eq!(rows.len(), 2);
    // The frame is after one integration step, so compare with that decoded
    // frame rather than the pre-step 1.2 Å input bond.
    let trajectory_path = attempt.join("outputs/wrapped.trr");
    let original_trajectory = fs::read(&trajectory_path).unwrap();
    let mut trajectory = chemfiles::Trajectory::open(&trajectory_path, 'r').unwrap();
    let mut frame = chemfiles::Frame::new();
    trajectory.read(&mut frame).unwrap();
    let a = frame.positions()[0];
    let b = frame.positions()[1];
    assert!((b[0] - a[0]).abs() > 20.0);
    let mut distance2 = 0.0;
    for axis in 0..3 {
        let mut delta = b[axis] - a[axis];
        delta -= (delta / 30.0).round() * 30.0;
        distance2 += delta * delta;
    }
    assert!((rows[0][2] - distance2.sqrt() / 2.0).abs() < 1e-4, "{report}");
    assert!(rows[0][3].abs() < 1e-8);
    let check = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(check.status.success(), "{}", String::from_utf8_lossy(&check.stdout));
    let source_hash =
        format!("{:x}", Sha256::digest(fs::read(attempt.join("record.json")).unwrap()));
    let analysis_hash = format!("{:x}", Sha256::digest(&record_bytes));
    let export = |source_hash: &str, analysis_hash: &str| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "--output-format",
                "json",
                "verified-cell-series",
                "--analysis",
            ])
            .arg(&output)
            .args([
                "--record-sha256",
                source_hash,
                "--analysis-record-sha256",
                analysis_hash,
            ])
            .output()
            .unwrap()
    };
    let exported = export(&source_hash, &analysis_hash);
    assert!(exported.status.success(), "{}", String::from_utf8_lossy(&exported.stdout));
    let data: serde_json::Value = serde_json::from_slice(&exported.stdout).unwrap();
    assert_eq!(data["schema_version"], 1);
    assert_eq!(data["operation"], "verified-cell-series");
    assert_eq!(data["status"], "ok");
    assert_eq!(data["detail"]["cell_mode"], "fixed-orthorhombic");
    assert_eq!(data["detail"]["frame_count"], 2);
    let wrong_mode = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "--output-format",
            "json",
            "verified-variable-cell-series",
            "--analysis",
        ])
        .arg(&output)
        .args([
            "--record-sha256",
            &source_hash,
            "--analysis-record-sha256",
            &analysis_hash,
        ])
        .output()
        .unwrap();
    assert!(!wrong_mode.status.success());
    let wrong_mode_json: serde_json::Value = serde_json::from_slice(&wrong_mode.stdout).unwrap();
    assert_eq!(wrong_mode_json["schema_version"], 2);
    assert_eq!(data["detail"]["source"]["record_sha256"], source_hash);
    assert_eq!(data["detail"]["source"]["analysis_record_sha256"], analysis_hash);
    assert_eq!(data["detail"]["frames"][0]["step"], 1);
    assert!((data["detail"]["frames"][0]["time_ps"].as_f64().unwrap() - 0.0001).abs() < 1e-12);
    for (name, expected) in [
        ("a_angstrom", [30.0, 0.0, 0.0]),
        ("b_angstrom", [0.0, 30.0, 0.0]),
    ] {
        let actual = data["detail"]["frames"][0][name].as_array().unwrap();
        assert_eq!(actual.len(), 3);
        for (value, target) in actual.iter().zip(expected) {
            assert!((value.as_f64().unwrap() - target).abs() < 1e-10);
        }
    }
    let bad_hash = "0".repeat(64);
    assert!(!export(&bad_hash, &analysis_hash).status.success());
    assert!(!export(&source_hash, &bad_hash).status.success());
    let mut altered_record_bytes = record_bytes.clone();
    altered_record_bytes.push(b' ');
    fs::write(&record_path, altered_record_bytes).unwrap();
    assert!(!export(&source_hash, &analysis_hash).status.success());
    fs::write(&record_path, &record_bytes).unwrap();
    let missing = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "--output-format",
            "json",
            "verified-cell-series",
            "--analysis",
        ])
        .arg(&output)
        .output()
        .unwrap();
    assert!(!missing.status.success());
    let _: serde_json::Value = serde_json::from_slice(&missing.stdout).unwrap();
    let snapshot_path = output.join("trajectory.trr");
    let snapshot = fs::read(&snapshot_path).unwrap();
    let mut corrupted = snapshot.clone();
    corrupted[0] ^= 1;
    fs::write(&snapshot_path, corrupted).unwrap();
    assert!(!export(&source_hash, &analysis_hash).status.success());
    fs::write(&snapshot_path, snapshot).unwrap();
    assert!(export(&source_hash, &analysis_hash).status.success());
    assert_eq!(fs::read(&record_path).unwrap(), record_bytes);
    // Even if the report checksum is updated, its annotation must agree with
    // the reconstruction policy recorded separately in the analysis record.
    let altered_report = report.replace("max_bond_A 2 atoms", "max_bond_A 3 atoms");
    assert_ne!(altered_report, report);
    fs::write(output.join("analysis.txt"), &altered_report).unwrap();
    let mut altered = record.clone();
    altered["report"]["size"] = serde_json::json!(altered_report.len());
    altered["report"]["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(altered_report.as_bytes())));
    fs::write(&record_path, serde_json::to_vec(&altered).unwrap()).unwrap();
    let check = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(!check.status.success());
    fs::write(output.join("analysis.txt"), &report).unwrap();
    fs::write(&record_path, &record_bytes).unwrap();
    let mut altered = record.clone();
    altered["reconstruction"]["atom_indices"] = serde_json::json!([0]);
    fs::write(&record_path, serde_json::to_vec(&altered).unwrap()).unwrap();
    let check = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(!check.status.success());
    fs::write(&record_path, &record_bytes).unwrap();
    let mut unknown = record.clone();
    unknown["schema_version"] = serde_json::json!(3);
    fs::write(&record_path, serde_json::to_vec(&unknown).unwrap()).unwrap();
    let check = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(!check.status.success());
    fs::write(&record_path, &record_bytes).unwrap();
    let invalid = dir.path().join("invalid-bound");
    assert!(!analyze(&invalid, "15").status.success());
    assert!(!invalid.exists());
    let failed = dir.path().join("failed-bound");
    assert!(!analyze(&failed, "0.4").status.success());
    let failed_record: serde_json::Value =
        serde_json::from_slice(&fs::read(failed.join("record.json")).unwrap()).unwrap();
    assert_eq!(failed_record["state"], "failed");
    assert!(!failed.join("analysis.txt").exists());
    fs::write(
        &selections,
        format!(
            "{text}\n[[observable]]\nname = 'distance'\nkind = 'distance'\nfirst = 0\nsecond = 1\n"
        ),
    )
    .unwrap();
    let mixed = dir.path().join("mixed");
    assert!(!analyze(&mixed, "2.0").status.success());
    assert!(!mixed.exists());
    assert_eq!(fs::read(trajectory_path).unwrap(), original_trajectory);
}

#[test]
fn offline_assembly_records_verifies_and_rejects_tampering() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let attempt = amber_assembly_fixture(dir.path());
    let selection = dir.path().join("selection.toml");
    let selection_text = "timestep = '0.1 fs'\nblock = '1 fs'\n[[selection]]\nname = 'assembly'\nindex = [0, 1, 2, 3]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'assembly'\n[[observable]]\nname = 'rmsd'\nkind = 'rmsd'\nselection = 'assembly'\n[[observable]]\nname = 'rmsf'\nkind = 'rmsf'\nselection = 'assembly'\n";
    fs::write(&selection, selection_text).unwrap();
    let policy = dir.path().join("policy.json");
    let policy_text = r#"{"policy_schema_version":1,"root_atom":1,"member_representative_atoms":[3,0],"max_bond_angstrom_bits":"4000000000000000","links":[{"first_atom":2,"second_atom":0,"max_distance_angstrom_bits":"4008000000000000"}]}"#;
    fs::write(&policy, policy_text).unwrap();
    let digest = format!("{:x}", Sha256::digest(policy_text.as_bytes()));
    let analyze = |destination: &std::path::Path, pin: Option<&str>| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
        command
            .args(["--output-format", "json", "offline-analysis", "--attempt"])
            .arg(&attempt)
            .arg("--selections")
            .arg(&selection)
            .arg("--assembly-policy")
            .arg(&policy)
            .arg("--output")
            .arg(destination);
        if let Some(pin) = pin {
            command.arg("--assembly-policy-sha256").arg(pin);
        }
        command.output().unwrap()
    };
    let output = dir.path().join("assembly-analysis");
    let result = analyze(&output, Some(&digest));
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let response: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(response["detail"]["assembly_policy_digest_matched"], true);
    assert_eq!(response["detail"]["assembly_policy_sha256"], digest);
    let record_path = output.join("record.json");
    let record_bytes = fs::read(&record_path).unwrap();
    let record: serde_json::Value = serde_json::from_slice(&record_bytes).unwrap();
    assert_eq!(record["schema_version"], 3);
    assert_eq!(record["coordinate_policy"], "anchored-assembly-orthorhombic-v1");
    assert_eq!(record["assembly_policy"]["sha256"], digest);
    assert_eq!(fs::read(output.join("assembly-policy.json")).unwrap(), policy_text.as_bytes());
    assert_eq!(record["reconstruction"]["root_atom"], 1);
    assert_eq!(
        record["reconstruction"]["members"][0]["atom_indices"],
        serde_json::json!([0, 1])
    );
    assert_eq!(
        record["reconstruction"]["members"][1]["bond_pairs"],
        serde_json::json!([[2, 3]])
    );
    assert_eq!(record["reconstruction"]["links"][0]["first_atom"], 0);
    assert_eq!(record["reconstruction"]["links"][0]["second_atom"], 2);
    let report_path = output.join("analysis.txt");
    let report = fs::read_to_string(&report_path).unwrap();
    assert!(report.contains(&format!("# coordinate_policy anchored-assembly-orthorhombic-v1 root_atom 1 components 2 policy_sha256 {digest}")));
    let row = report.lines().skip_while(|line| !line.starts_with("# step ")).nth(1).unwrap();
    let columns: Vec<f64> = row.split_whitespace().map(|value| value.parse().unwrap()).collect();
    let trajectory_path = attempt.join("outputs/assembly.trr");
    let trajectory_bytes = fs::read(&trajectory_path).unwrap();
    let mut trajectory = chemfiles::Trajectory::open(&trajectory_path, 'r').unwrap();
    let mut frame = chemfiles::Frame::new();
    trajectory.read(&mut frame).unwrap();
    let points = frame.positions();
    assert!((points[0][0] - points[2][0]).abs() > 20.0);
    let mut whole = [[0.0; 3]; 4];
    for atom in 0..4 {
        for axis in 0..3 {
            let delta = points[atom][axis] - points[0][axis];
            whole[atom][axis] = points[0][axis] + delta - (delta / 30.0).round() * 30.0;
        }
    }
    let mut center = [0.0; 3];
    for point in &whole {
        for axis in 0..3 {
            center[axis] += point[axis] / 4.0;
        }
    }
    let rg = (whole
        .iter()
        .map(|point| (0..3).map(|axis| (point[axis] - center[axis]).powi(2)).sum::<f64>())
        .sum::<f64>()
        / 4.0)
        .sqrt();
    assert!((columns[2] - rg).abs() < 1e-4, "{report}");
    assert!(columns[3].abs() < 1e-8);
    let verify = |pin: &str| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "--output-format",
                "json",
                "verify-offline-analysis",
                "--analysis",
            ])
            .arg(&output)
            .arg("--assembly-policy-sha256")
            .arg(pin)
            .output()
            .unwrap()
    };
    let verified = verify(&digest);
    assert!(verified.status.success(), "{}", String::from_utf8_lossy(&verified.stdout));
    let response: serde_json::Value = serde_json::from_slice(&verified.stdout).unwrap();
    assert_eq!(response["detail"]["assembly_policy_digest_matched"], true);
    assert!(!verify(&"0".repeat(64)).status.success());
    let mut altered = record.clone();
    altered["reconstruction"]["members"][1]["bond_pairs"] = serde_json::json!([]);
    fs::write(&record_path, serde_json::to_vec(&altered).unwrap()).unwrap();
    assert!(!verify(&digest).status.success());
    fs::write(&record_path, &record_bytes).unwrap();
    let mut unknown = record.clone();
    unknown["schema_version"] = serde_json::json!(4);
    fs::write(&record_path, serde_json::to_vec(&unknown).unwrap()).unwrap();
    assert!(!verify(&digest).status.success());
    fs::write(&record_path, &record_bytes).unwrap();
    let changed_report = report.replace("root_atom 1 components", "root_atom 0 components");
    assert_ne!(report, changed_report);
    fs::write(&report_path, &changed_report).unwrap();
    let mut altered = record.clone();
    altered["report"]["size"] = serde_json::json!(changed_report.len());
    altered["report"]["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(changed_report.as_bytes())));
    fs::write(&record_path, serde_json::to_vec(&altered).unwrap()).unwrap();
    assert!(!verify(&digest).status.success());
    fs::write(&report_path, &report).unwrap();
    fs::write(&record_path, &record_bytes).unwrap();
    // A self-consistent rewrite cannot be authenticated without an external pin.
    let rewritten_policy = policy_text.replace("4008000000000000", "4010000000000000");
    let rewritten_hash = format!("{:x}", Sha256::digest(rewritten_policy.as_bytes()));
    let rewritten_report = report.replace(&digest, &rewritten_hash);
    let mut rewritten_record = record.clone();
    rewritten_record["assembly_policy"]["sha256"] = serde_json::json!(rewritten_hash);
    rewritten_record["assembly_policy"]["snapshot"]["sha256"] = serde_json::json!(rewritten_hash);
    rewritten_record["reconstruction"]["links"][0]["max_distance_angstrom_bits"] =
        serde_json::json!("4010000000000000");
    rewritten_record["report"]["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(rewritten_report.as_bytes())));
    fs::write(output.join("assembly-policy.json"), &rewritten_policy).unwrap();
    fs::write(&report_path, &rewritten_report).unwrap();
    fs::write(&record_path, serde_json::to_vec(&rewritten_record).unwrap()).unwrap();
    let unpinned = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(unpinned.status.success(), "{}", String::from_utf8_lossy(&unpinned.stdout));
    assert!(!verify(&digest).status.success());
    fs::write(output.join("assembly-policy.json"), policy_text).unwrap();
    fs::write(&report_path, &report).unwrap();
    fs::write(&record_path, &record_bytes).unwrap();
    fs::write(output.join("assembly-policy.json"), format!("{policy_text} ")).unwrap();
    assert!(!verify(&digest).status.success());
    fs::write(output.join("assembly-policy.json"), policy_text).unwrap();
    let mut changed_trajectory = trajectory_bytes.clone();
    changed_trajectory[0] ^= 1;
    fs::write(&trajectory_path, &changed_trajectory).unwrap();
    assert!(!verify(&digest).status.success());
    fs::write(&trajectory_path, &trajectory_bytes).unwrap();
    assert!(verify(&digest).status.success());
    fs::write(&policy, "{}\n").unwrap();
    assert!(
        verify(&digest).status.success(),
        "verification uses the recorded policy snapshot"
    );
    fs::write(&policy, policy_text).unwrap();
    let wrong_pin = dir.path().join("bad-pin");
    assert!(!analyze(&wrong_pin, Some(&"0".repeat(64))).status.success());
    assert!(!wrong_pin.exists());
    for (name, invalid) in [
        ("duplicate-key", policy_text.replace("\"root_atom\":1", "\"root_atom\":1,\"root_atom\":1")),
        ("unknown-version", policy_text.replace("\"policy_schema_version\":1", "\"policy_schema_version\":2")),
        ("disconnected", policy_text.replace("[{\"first_atom\":2,\"second_atom\":0,\"max_distance_angstrom_bits\":\"4008000000000000\"}]", "[]")),
        ("invalid-bits", policy_text.replace("4000000000000000", "7ff0000000000000")),
    ] {
        fs::write(&policy, invalid).unwrap();
        let destination = dir.path().join(name);
        assert!(!analyze(&destination, None).status.success(), "{name}");
        assert!(!destination.exists());
    }
    fs::write(&policy, vec![b' '; 1024 * 1024 + 1]).unwrap();
    let oversized = dir.path().join("oversized-policy");
    assert!(!analyze(&oversized, None).status.success());
    assert!(!oversized.exists());
    fs::write(&policy, policy_text).unwrap();
    fs::write(&selection, selection_text.replace("index = [0, 1, 2, 3]", "index = [1, 3]"))
        .unwrap();
    let subset = dir.path().join("subset");
    let subset_result = analyze(&subset, None);
    assert!(
        subset_result.status.success(),
        "{}",
        String::from_utf8_lossy(&subset_result.stdout)
    );
    let subset_response: serde_json::Value = serde_json::from_slice(&subset_result.stdout).unwrap();
    assert_eq!(subset_response["detail"]["assembly_policy_digest_matched"], false);
    fs::write(&selection, selection_text.replace("index = [0, 1, 2, 3]", "index = [0, 1]"))
        .unwrap();
    let missing = dir.path().join("missing-member");
    assert!(!analyze(&missing, None).status.success());
    assert!(!missing.exists());
    fs::write(&selection, format!("{selection_text}\n[[observable]]\nname = 'distance'\nkind = 'distance'\nfirst = 0\nsecond = 2\n")).unwrap();
    let mixed = dir.path().join("mixed-assembly");
    assert!(!analyze(&mixed, None).status.success());
    assert!(!mixed.exists());
    for (name, flag) in [
        ("stored-conflict", "--accept-stored-coordinates"),
        ("whole-conflict", "--whole-molecule-max-bond"),
    ] {
        let destination = dir.path().join(name);
        let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
        command
            .args(["offline-analysis", "--attempt"])
            .arg(&attempt)
            .arg("--selections")
            .arg(&selection)
            .arg("--assembly-policy")
            .arg(&policy)
            .arg("--output")
            .arg(&destination)
            .arg(flag);
        if flag == "--whole-molecule-max-bond" {
            command.arg("2.0");
        }
        assert_eq!(command.output().unwrap().status.code(), Some(2));
        assert!(!destination.exists());
    }
    assert_eq!(fs::read(&trajectory_path).unwrap(), trajectory_bytes);
    assert_eq!(fs::read(&policy).unwrap(), policy_text.as_bytes());
}

#[test]
fn wrapped_assembly_failure_paths_reject_invalid_geometry_and_pins() {
    use sha2::{Digest, Sha256};

    let dir = tempfile::tempdir().unwrap();
    let _ = amber_assembly_fixture(dir.path());
    let attempt = dir.path().join("wrapped-failure-attempt");
    let captured = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--wrap-trajectory",
            "--run-id",
            "wrapped",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(dir.path().join("assembly.toml"))
        .output()
        .unwrap();
    assert!(captured.status.success(), "{}", String::from_utf8_lossy(&captured.stdout));
    let source_bytes = fs::read(attempt.join("record.json")).unwrap();
    let source_hash = format!("{:x}", Sha256::digest(&source_bytes));
    let selections = dir.path().join("wrapped-failure-selections.toml");
    fs::write(&selections, "timestep = '0.1 fs'\n[[selection]]\nname = 'all'\nindex = [0, 1, 2, 3]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'all'\n").unwrap();
    let selections_hash = format!("{:x}", Sha256::digest(fs::read(&selections).unwrap()));
    let policy = dir.path().join("wrapped-failure-policy.json");
    let valid_policy = serde_json::json!({"policy_schema_version":1,"root_atom":0,
        "member_representative_atoms":[0,2],"max_bond_angstrom_bits":"4000000000000000",
        "links":[{"first_atom":0,"second_atom":2,"max_distance_angstrom_bits":"4008000000000000"}]});
    fs::write(&policy, serde_json::to_vec(&valid_policy).unwrap()).unwrap();
    let policy_hash = format!("{:x}", Sha256::digest(fs::read(&policy).unwrap()));
    let analyze = |output: &std::path::Path, policy_pin: &str| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["offline-analysis", "--attempt"])
            .arg(&attempt)
            .arg("--selections")
            .arg(&selections)
            .arg("--assembly-policy")
            .arg(&policy)
            .arg("--output")
            .arg(output)
            .arg("--record-sha256")
            .arg(&source_hash)
            .arg("--selections-sha256")
            .arg(&selections_hash)
            .arg("--assembly-policy-sha256")
            .arg(policy_pin)
            .output()
            .unwrap()
    };
    let good = dir.path().join("wrapped-good-analysis");
    let result = analyze(&good, &policy_hash);
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    let analysis_hash =
        format!("{:x}", Sha256::digest(fs::read(good.join("record.json")).unwrap()));
    let verify = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["verify-offline-analysis", "--analysis"])
            .arg(&good)
            .arg("--record-sha256")
            .arg(&source_hash)
            .arg("--selections-sha256")
            .arg(&selections_hash)
            .arg("--assembly-policy-sha256")
            .arg(&policy_hash)
            .arg("--analysis-record-sha256")
            .arg(&analysis_hash)
            .output()
            .unwrap()
    };
    assert!(verify().status.success());
    for (label, field, expected) in [
        ("bond", "bond", "bond is degenerate or exceeds the declared maximum"),
        ("link", "link", "assembly link is degenerate or exceeds its declared maximum"),
    ] {
        let mut altered = valid_policy.clone();
        if field == "bond" {
            altered["max_bond_angstrom_bits"] = serde_json::json!("3fe0000000000000");
        } else {
            altered["links"][0]["max_distance_angstrom_bits"] =
                serde_json::json!("3fe0000000000000");
        }
        let bytes = serde_json::to_vec(&altered).unwrap();
        let digest = format!("{:x}", Sha256::digest(&bytes));
        fs::write(&policy, bytes).unwrap();
        let output = dir.path().join(format!("wrapped-bad-{label}"));
        let rejected = analyze(&output, &digest);
        assert!(!rejected.status.success());
        let response: serde_json::Value = serde_json::from_slice(&rejected.stdout).unwrap();
        assert!(response["message"].as_str().unwrap().contains(expected));
        let failed: serde_json::Value =
            serde_json::from_slice(&fs::read(output.join("record.json")).unwrap()).unwrap();
        assert_eq!(failed["state"], "failed");
        assert!(!output.join("analysis.txt").exists());
    }
    fs::write(&policy, serde_json::to_vec(&valid_policy).unwrap()).unwrap();
    let bad_pin_output = dir.path().join("wrapped-bad-policy-pin");
    assert!(!analyze(&bad_pin_output, &"0".repeat(64)).status.success());
    assert!(!bad_pin_output.exists());
    let source_trajectory = attempt.join("outputs/assembly.trr");
    let original = fs::read(&source_trajectory).unwrap();
    let mut corrupt = original.clone();
    let position = corrupt.len() / 2;
    corrupt[position] ^= 1;
    fs::write(&source_trajectory, corrupt).unwrap();
    let corrupted_output = dir.path().join("wrapped-corrupt-source");
    assert!(!analyze(&corrupted_output, &policy_hash).status.success());
    assert!(!corrupted_output.exists());
    fs::write(&source_trajectory, original).unwrap();
    let snapshot = good.join("assembly-policy.json");
    let original = fs::read(&snapshot).unwrap();
    fs::write(&snapshot, [original.as_slice(), b" "].concat()).unwrap();
    assert!(!verify().status.success());
    fs::write(&snapshot, original).unwrap();
    assert!(verify().status.success());
}

#[test]
fn wrapped_offline_retry_requires_new_directory_and_completed_record() {
    let dir = tempfile::tempdir().unwrap();
    let _ = amber_assembly_fixture(dir.path());
    let attempt = dir.path().join("retry-wrapped-source");
    let captured = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--wrap-trajectory",
            "--run-id",
            "retry",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(dir.path().join("assembly.toml"))
        .output()
        .unwrap();
    assert!(captured.status.success(), "{}", String::from_utf8_lossy(&captured.stdout));
    let selections = dir.path().join("retry-selections.toml");
    fs::write(&selections, "timestep = '0.1 fs'\n[[selection]]\nname = 'all'\nindex = [0, 1, 2, 3]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'all'\n").unwrap();
    let policy = dir.path().join("retry-policy.json");
    fs::write(&policy, r#"{"policy_schema_version":1,"root_atom":0,"member_representative_atoms":[0,2],"max_bond_angstrom_bits":"4000000000000000","links":[{"first_atom":0,"second_atom":2,"max_distance_angstrom_bits":"4008000000000000"}]}"#).unwrap();
    let analyze = |output: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["offline-analysis", "--attempt"])
            .arg(&attempt)
            .arg("--selections")
            .arg(&selections)
            .arg("--assembly-policy")
            .arg(&policy)
            .arg("--output")
            .arg(output)
            .output()
            .unwrap()
    };
    let baseline = dir.path().join("retry-baseline");
    let result = analyze(&baseline);
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    let completed = fs::read(baseline.join("record.json")).unwrap();
    let report = fs::read(baseline.join("analysis.txt")).unwrap();
    let interrupted = dir.path().join("retry-interrupted");
    fs::create_dir(&interrupted).unwrap();
    let mut prepared: serde_json::Value = serde_json::from_slice(&completed).unwrap();
    prepared["state"] = serde_json::json!("prepared");
    prepared["report"] = serde_json::Value::Null;
    let prepared_bytes = serde_json::to_vec(&prepared).unwrap();
    fs::write(interrupted.join("record.json"), &prepared_bytes).unwrap();
    fs::write(interrupted.join("record.json.tmp"), &completed).unwrap();
    fs::write(interrupted.join("analysis.txt"), &report).unwrap();
    let rejected = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&interrupted)
        .output()
        .unwrap();
    assert!(!rejected.status.success());
    let response: serde_json::Value = serde_json::from_slice(&rejected.stdout).unwrap();
    assert!(response["message"]
        .as_str()
        .unwrap()
        .contains("expected a completed supported offline analysis record"));
    assert!(!analyze(&interrupted).status.success());
    assert_eq!(fs::read(interrupted.join("record.json")).unwrap(), prepared_bytes);
    assert_eq!(fs::read(interrupted.join("record.json.tmp")).unwrap(), completed);
    assert_eq!(fs::read(interrupted.join("analysis.txt")).unwrap(), report);
    let retry = dir.path().join("retry-fresh");
    let result = analyze(&retry);
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    let verified = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&retry)
        .output()
        .unwrap();
    assert!(verified.status.success(), "{}", String::from_utf8_lossy(&verified.stdout));
    assert_eq!(fs::read(retry.join("analysis.txt")).unwrap(), report);
}

#[test]
fn offline_assembly_rejects_later_frame_and_verifier_replays_policy() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let attempt = amber_assembly_fixture(dir.path());
    let selection = dir.path().join("selection.toml");
    fs::write(&selection, "timestep = '0.1 fs'\n[[selection]]\nname = 'all'\nindex = [0,1,2,3]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'all'\n").unwrap();
    let trajectory_path = attempt.join("outputs/assembly.trr");
    let mut trajectory = chemfiles::Trajectory::open(&trajectory_path, 'r').unwrap();
    let mut first = chemfiles::Frame::new();
    let mut second = chemfiles::Frame::new();
    trajectory.read(&mut first).unwrap();
    trajectory.read(&mut second).unwrap();
    let distance = |frame: &chemfiles::Frame, a: usize, b: usize| {
        (0..3)
            .map(|axis| {
                let delta = frame.positions()[b][axis] - frame.positions()[a][axis];
                (delta - (delta / 30.0).round() * 30.0).powi(2)
            })
            .sum::<f64>()
            .sqrt()
    };
    let (a, b, first_distance, second_distance) = [(0, 2), (0, 3), (1, 2), (1, 3)]
        .into_iter()
        .map(|(a, b)| (a, b, distance(&first, a, b), distance(&second, a, b)))
        .find(|(_, _, d1, d2)| d2 - d1 > 1e-7)
        .expect("fixture needs an increasing link");
    let threshold = (first_distance + second_distance) / 2.0;
    let bits = format!("{:016x}", threshold.to_bits());
    let policy_path = dir.path().join("policy.json");
    let make_policy = |link_bits: &str| {
        serde_json::json!({
            "policy_schema_version":1,"root_atom":0,"member_representative_atoms":[0,2],
            "max_bond_angstrom_bits":"4000000000000000",
            "links":[{"first_atom":a,"second_atom":b,"max_distance_angstrom_bits":link_bits}]
        })
    };
    let good_policy = serde_json::to_vec(&make_policy("4008000000000000")).unwrap();
    let bad_policy = serde_json::to_vec(&make_policy(&bits)).unwrap();
    let good_hash = format!("{:x}", Sha256::digest(&good_policy));
    let bad_hash = format!("{:x}", Sha256::digest(&bad_policy));
    fs::write(&policy_path, &good_policy).unwrap();
    let analyze = |destination: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["offline-analysis", "--attempt"])
            .arg(&attempt)
            .arg("--selections")
            .arg(&selection)
            .arg("--assembly-policy")
            .arg(&policy_path)
            .arg("--output")
            .arg(destination)
            .output()
            .unwrap()
    };
    let output = dir.path().join("verified-analysis");
    let result = analyze(&output);
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    fs::write(&policy_path, &bad_policy).unwrap();
    let failed = dir.path().join("later-frame-failure");
    let result = analyze(&failed);
    assert!(!result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    let failed_record: serde_json::Value =
        serde_json::from_slice(&fs::read(failed.join("record.json")).unwrap()).unwrap();
    assert_eq!(failed_record["state"], "failed");
    assert!(failed_record["failure"].as_str().unwrap().contains("assembly link"));
    assert!(!failed.join("analysis.txt").exists());
    let record_path = output.join("record.json");
    let mut record: serde_json::Value =
        serde_json::from_slice(&fs::read(&record_path).unwrap()).unwrap();
    let report_path = output.join("analysis.txt");
    let report = fs::read_to_string(&report_path).unwrap().replace(&good_hash, &bad_hash);
    fs::write(output.join("assembly-policy.json"), &bad_policy).unwrap();
    fs::write(&report_path, &report).unwrap();
    record["assembly_policy"]["size"] = serde_json::json!(bad_policy.len());
    record["assembly_policy"]["sha256"] = serde_json::json!(bad_hash);
    record["assembly_policy"]["snapshot"]["size"] = serde_json::json!(bad_policy.len());
    record["assembly_policy"]["snapshot"]["sha256"] = serde_json::json!(bad_hash);
    record["reconstruction"]["links"][0]["max_distance_angstrom_bits"] = serde_json::json!(bits);
    record["report"]["size"] = serde_json::json!(report.len());
    record["report"]["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(report.as_bytes())));
    fs::write(&record_path, serde_json::to_vec(&record).unwrap()).unwrap();
    let verify = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(!verify.status.success());
    assert!(
        String::from_utf8_lossy(&verify.stdout).contains("assembly link"),
        "{}",
        String::from_utf8_lossy(&verify.stdout)
    );
}

#[test]
fn offline_hbond_uses_bonds_and_elements_from_recorded_amber_topology() {
    let dir = tempfile::tempdir().unwrap();
    let floats = |values: &[f64]| {
        format!("{}\n", values.iter().map(|value| format!("{value:16.8E}")).collect::<String>())
    };
    let ints = |values: &[i64]| {
        format!("{}\n", values.iter().map(|value| format!("{value:8}")).collect::<String>())
    };
    let topology = format!(
        "%FLAG TITLE\n%FORMAT(20a4)\ntest\n\
        %FLAG CHARGE\n%FORMAT(5E16.8)\n{}\
        %FLAG MASS\n%FORMAT(5E16.8)\n{}\
        %FLAG ATOM_TYPE_INDEX\n%FORMAT(10I8)\n{}\
        %FLAG NONBONDED_PARM_INDEX\n%FORMAT(10I8)\n{}\
        %FLAG BOND_FORCE_CONSTANT\n%FORMAT(5E16.8)\n{}\
        %FLAG BOND_EQUIL_VALUE\n%FORMAT(5E16.8)\n{}\
        %FLAG BONDS_INC_HYDROGEN\n%FORMAT(10I8)\n{}\
        %FLAG LENNARD_JONES_ACOEF\n%FORMAT(5E16.8)\n{}\
        %FLAG LENNARD_JONES_BCOEF\n%FORMAT(5E16.8)\n{}\
        %FLAG AMBER_ATOM_TYPE\n%FORMAT(20a4)\nO   H   O   \n\
        %FLAG ATOM_NAME\n%FORMAT(20a4)\nO   H   O   \n\
        %FLAG ATOMIC_NUMBER\n%FORMAT(10I8)\n{}",
        floats(&[0.0, 0.0, 0.0]),
        floats(&[16.0, 1.0, 16.0]),
        ints(&[1, 2, 1]),
        ints(&[1, 2, 2, 3]),
        floats(&[100.0]),
        floats(&[1.0]),
        ints(&[0, 3, 1]),
        floats(&[0.0, 0.0, 0.0]),
        floats(&[0.0, 0.0, 0.0]),
        ints(&[8, 1, 8]),
    );
    fs::write(dir.path().join("system.prmtop"), topology).unwrap();
    fs::write(dir.path().join("system.inpcrd"), "test\n       3\n  0.0 0.0 0.0  1.0 0.0 0.0  2.8 0.1 0.2\n  0.0 0.0 0.0  0.0 0.0 0.0  0.0 0.0 0.0\n  30.0 30.0 30.0 90.0 90.0 90.0\n").unwrap();
    let input = dir.path().join("input.toml");
    fs::write(&input, "[input]\nversion = 1\n[[systems]]\namber_prmtop = 'system.prmtop'\namber_inpcrd = 'system.inpcrd'\nvelocities = {init = '1 K', seed = 11}\n[[simulations]]\nnsteps = 2\noutputs = [{type = 'Trajectory', file = 'segment.trr', frequency = 1}]\n[simulations.propagator]\ntype = 'MolecularDynamics'\ntimestep = '0.01 fs'\nthermostat = {type = 'CSVR', temperature = '1 K', timestep = 100, seed = 17}\n").unwrap();
    let attempt = dir.path().join("attempt");
    let run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "hbond",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{} {}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    let selections = dir.path().join("selections.toml");
    fs::write(&selections, "timestep = '0.01 fs'\nblock = '1 fs'\n[[observable]]\nname = 'hbond'\nkind = 'hbond_occupancy'\ndonor = 0\nhydrogen = 1\nacceptor = 2\n").unwrap();
    let output = dir.path().join("analysis");
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["offline-analysis", "--attempt"])
        .arg(&attempt)
        .arg("--selections")
        .arg(&selections)
        .arg("--output")
        .arg(&output)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let report = fs::read_to_string(output.join("analysis.txt")).unwrap();
    assert!(report.contains("# hbond_occupancy hbond 0 1 2 2 2 1.00000000"), "{report}");
    fs::write(&selections, "timestep = '0.01 fs'\n[[selection]]\nname = 'both'\nindex = [0, 2]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'both'\n").unwrap();
    let invalid = dir.path().join("disconnected-analysis");
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["offline-analysis", "--attempt"])
        .arg(&attempt)
        .arg("--selections")
        .arg(&selections)
        .arg("--output")
        .arg(&invalid)
        .args(["--whole-molecule-max-bond", "2.0"])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(!invalid.exists());
}

#[test]
fn offline_analysis_uses_verified_segment_topology_and_selections() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let _ = amber_diagnostic_fixture(dir.path());
    let topology = dir.path().join("system.prmtop");
    let mut topology_text = fs::read_to_string(&topology).unwrap();
    topology_text.push_str("%FLAG ATOM_NAME\n%FORMAT(20a4)\nCA  CB  \n%FLAG RESIDUE_LABEL\n%FORMAT(20a4)\nALA \n%FLAG RESIDUE_POINTER\n%FORMAT(10I8)\n       1\n%FLAG ATOMIC_NUMBER\n%FORMAT(10I8)\n       6       6\n");
    fs::write(&topology, topology_text).unwrap();
    let input = dir.path().join("amber.toml");
    let text = fs::read_to_string(&input).unwrap();
    fs::write(
        &input,
        text.replace(
            "nsteps = 2",
            "nsteps = 6\noutputs = [{type = 'Trajectory', file = 'segment.trr', frequency = 2}]",
        ),
    )
    .unwrap();
    let attempt = dir.path().join("analysis-source");
    let run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "amber",
            "--attempt-id",
            "analysis",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stdout));
    let selection = dir.path().join("selections.toml");
    let selection_text = "timestep = '1 fs'\nblock = '2 fs'\n[[selection]]\nname = 'carbons'\nresidue = ['ALA']\n[[selection]]\nname = 'calpha'\natom = ['CA']\n[[observable]]\nname = 'pair'\nkind = 'distance'\nfirst = 0\nsecond = 1\n[[observable]]\nname = 'gyration'\nkind = 'rg'\nselection = 'carbons'\n[[observable]]\nname = 'fluctuation'\nkind = 'rmsf'\nselection = 'calpha'\n";
    fs::write(&selection, selection_text).unwrap();
    let record_hash =
        format!("{:x}", Sha256::digest(fs::read(attempt.join("record.json")).unwrap()));
    let selection_hash = format!("{:x}", Sha256::digest(selection_text.as_bytes()));
    let output = dir.path().join("offline");
    let analyze = |destination: &std::path::Path,
                   accept: bool,
                   record_digest: &str,
                   selections_digest: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
        command
            .args(["offline-analysis", "--attempt"])
            .arg(&attempt)
            .arg("--selections")
            .arg(&selection)
            .arg("--output")
            .arg(destination)
            .args([
                "--record-sha256",
                record_digest,
                "--selections-sha256",
                selections_digest,
            ]);
        if accept {
            command.arg("--accept-stored-coordinates");
        }
        command.output().unwrap()
    };
    assert!(!analyze(&output, false, &record_hash, &selection_hash).status.success());
    assert!(!output.exists());
    let result = analyze(&output, true, &record_hash, &selection_hash);
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let reply: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(reply["status"], "ok");
    assert_eq!(reply["detail"]["frames_analyzed"], 3);
    assert_eq!(reply["detail"]["record_digest_matched"], true);
    assert_eq!(reply["detail"]["selections_digest_matched"], true);
    let analysis_record_path = output.join("record.json");
    let analysis_record_bytes = fs::read(&analysis_record_path).unwrap();
    let record: serde_json::Value = serde_json::from_slice(&analysis_record_bytes).unwrap();
    assert_eq!(record["state"], "completed");
    assert_eq!(record["resolved_selections"]["carbons"], serde_json::json!([0, 1]));
    assert_eq!(record["resolved_selections"]["calpha"], serde_json::json!([0]));
    assert_eq!(record["reference"], "first-trajectory-frame");
    assert_eq!(fs::read(output.join("selections.toml")).unwrap(), selection_text.as_bytes());
    let trajectory = fs::read(attempt.join("outputs/segment.trr")).unwrap();
    assert_eq!(fs::read(output.join("trajectory.trr")).unwrap(), trajectory);
    assert_eq!(
        record["trajectory_snapshot"]["sha256"],
        format!("{:x}", Sha256::digest(&trajectory))
    );
    let report = fs::read_to_string(output.join("analysis.txt")).unwrap();
    assert!(report.ends_with("# gumol analysis end\n"));
    assert!(report.contains("# rmsf fluctuation selection calpha"));
    assert!(report.lines().any(|line| line.starts_with("0 CA ALA 1 ")));
    assert_eq!(record["report"]["sha256"], format!("{:x}", Sha256::digest(report.as_bytes())));
    let rows: Vec<Vec<f64>> = report
        .lines()
        .skip_while(|line| !line.starts_with("# step "))
        .skip(1)
        .take_while(|line| !line.starts_with('#'))
        .map(|line| line.split_whitespace().map(|value| value.parse().unwrap()).collect())
        .collect();
    assert_eq!(rows.len(), 3);
    let mut trajectory_reader =
        chemfiles::Trajectory::open(attempt.join("outputs/segment.trr"), 'r').unwrap();
    for (index, row) in rows.iter().enumerate() {
        let mut frame = chemfiles::Frame::new();
        trajectory_reader.read(&mut frame).unwrap();
        let a = frame.positions()[0];
        let b = frame.positions()[1];
        let distance =
            ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
        assert_eq!(row[0], ((index + 1) * 2) as f64);
        assert!((row[1] - ((index + 1) * 2) as f64 / 1000.0).abs() < 1e-8);
        assert!((row[2] - distance).abs() < 1e-7);
        assert!((row[3] - distance / 2.0).abs() < 1e-7);
    }
    drop(trajectory_reader);
    #[cfg(unix)]
    {
        let summary_script = format!(
            "{}/research-results/20261030-sod3-cxcr4/summarize_trajectory.py",
            env!("CARGO_MANIFEST_DIR")
        );
        let summary = Command::new("python3")
            .arg(summary_script)
            .arg(output.join("analysis.txt"))
            .args([
                "--start-ps",
                "0.002",
                "--terminal-start-ps",
                "0.004",
                "--end-ps",
                "0.006",
            ])
            .output()
            .unwrap();
        assert!(summary.status.success(), "{}", String::from_utf8_lossy(&summary.stderr));
        let summary: serde_json::Value = serde_json::from_slice(&summary.stdout).unwrap();
        assert_eq!(summary["samples"], 3);
        assert_eq!(summary["sample_interval_steps"], 2);
    }
    let analysis_hash = format!("{:x}", Sha256::digest(&analysis_record_bytes));
    let verify_analysis = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["verify-offline-analysis", "--analysis"])
            .arg(&output)
            .args([
                "--record-sha256",
                &record_hash,
                "--selections-sha256",
                &selection_hash,
                "--analysis-record-sha256",
                &analysis_hash,
            ])
            .output()
            .unwrap()
    };
    let checked = verify_analysis();
    assert!(checked.status.success(), "{}", String::from_utf8_lossy(&checked.stdout));
    let checked_json: serde_json::Value = serde_json::from_slice(&checked.stdout).unwrap();
    assert_eq!(checked_json["detail"]["analysis_record_digest_matched"], true);
    assert_eq!(
        checked_json["detail"]["verification"],
        "file-integrity-and-component-consistency-only"
    );
    fs::write(output.join("analysis.txt"), b"truncated").unwrap();
    assert!(!verify_analysis().status.success());
    fs::write(output.join("analysis.txt"), &report).unwrap();
    fs::write(output.join("selections.toml"), b"altered").unwrap();
    assert!(!verify_analysis().status.success());
    fs::write(output.join("selections.toml"), selection_text).unwrap();
    fs::write(output.join("trajectory.trr"), b"altered").unwrap();
    assert!(!verify_analysis().status.success());
    fs::write(output.join("trajectory.trr"), &trajectory).unwrap();
    assert!(verify_analysis().status.success());
    let changed_report = report.replacen("\n2 0.00200000", "\n3 0.00200000", 1);
    assert_ne!(changed_report, report);
    let mut changed_record = record.clone();
    changed_record["report"]["size"] = serde_json::json!(changed_report.len());
    changed_record["report"]["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(changed_report.as_bytes())));
    fs::write(output.join("analysis.txt"), changed_report).unwrap();
    fs::write(&analysis_record_path, serde_json::to_vec(&changed_record).unwrap()).unwrap();
    let checked = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(!checked.status.success());
    let failure: serde_json::Value = serde_json::from_slice(&checked.stdout).unwrap();
    assert!(failure["message"].as_str().unwrap().contains("sample step or time"));
    fs::write(output.join("analysis.txt"), &report).unwrap();
    fs::write(&analysis_record_path, &analysis_record_bytes).unwrap();
    // File checksums and matching row structure do not prove the values were
    // computed from the trajectory; only an external pin detects this rewrite.
    let first_row = report.lines().find(|line| line.starts_with("2 0.00200000 ")).unwrap();
    let mut columns: Vec<String> = first_row.split_whitespace().map(str::to_owned).collect();
    columns[2] = format!("{:.8}", columns[2].parse::<f64>().unwrap() + 1.0);
    let changed_values = report.replacen(first_row, &columns.join(" "), 1);
    let mut changed_record = record.clone();
    changed_record["report"]["size"] = serde_json::json!(changed_values.len());
    changed_record["report"]["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(changed_values.as_bytes())));
    fs::write(output.join("analysis.txt"), changed_values).unwrap();
    fs::write(&analysis_record_path, serde_json::to_vec(&changed_record).unwrap()).unwrap();
    let unchecked = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(unchecked.status.success(), "{}", String::from_utf8_lossy(&unchecked.stdout));
    assert!(!verify_analysis().status.success());
    fs::write(output.join("analysis.txt"), &report).unwrap();
    fs::write(&analysis_record_path, &analysis_record_bytes).unwrap();
    assert!(!analyze(&output, true, &record_hash, &selection_hash).status.success());
    assert_eq!(fs::read_to_string(output.join("analysis.txt")).unwrap(), report);
    let rejected = dir.path().join("rejected-analysis");
    let inside_attempt = attempt.join("forbidden-analysis");
    assert!(!analyze(&inside_attempt, true, &record_hash, &selection_hash).status.success());
    assert!(!inside_attempt.exists());
    assert!(!analyze(&rejected, true, &"0".repeat(64), &selection_hash).status.success());
    assert!(!rejected.exists());
    assert!(!analyze(&rejected, true, &record_hash, &"0".repeat(64)).status.success());
    assert!(!rejected.exists());
    fs::write(&selection, selection_text.replace("residue = ['ALA']", "residues = ['ALA']"))
        .unwrap();
    let bad_hash = format!("{:x}", Sha256::digest(fs::read(&selection).unwrap()));
    assert!(!analyze(&rejected, true, &record_hash, &bad_hash).status.success());
    assert!(!rejected.exists());
    let wrong_timestep = selection_text.replace("timestep = '1 fs'", "timestep = '2 fs'");
    fs::write(&selection, &wrong_timestep).unwrap();
    let wrong_hash = format!("{:x}", Sha256::digest(wrong_timestep.as_bytes()));
    assert!(!analyze(&rejected, true, &record_hash, &wrong_hash).status.success());
    assert!(!rejected.exists());
    let wrong_index = selection_text.replace("second = 1", "second = 99");
    fs::write(&selection, &wrong_index).unwrap();
    let wrong_hash = format!("{:x}", Sha256::digest(wrong_index.as_bytes()));
    assert!(!analyze(&rejected, true, &record_hash, &wrong_hash).status.success());
    assert!(!rejected.exists());
    fs::write(&selection, selection_text).unwrap();
    let trajectory_path = attempt.join("outputs/segment.trr");
    fs::write(&trajectory_path, b"truncated").unwrap();
    assert!(!analyze(&rejected, true, &record_hash, &selection_hash).status.success());
    assert!(!rejected.exists());
    fs::write(&trajectory_path, &trajectory).unwrap();
}

#[test]
fn controlled_capture_records_and_verifies_trajectory_segment() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let _ = amber_diagnostic_fixture(dir.path());
    let input = dir.path().join("amber.toml");
    let original = fs::read_to_string(&input).unwrap();
    let configured = original.replace("1 fs", "0.1 fs").replace(
        "nsteps = 2",
        "nsteps = 4\noutputs = [{type = 'Trajectory', file = 'segment.trr', frequency = 2}]",
    );
    fs::write(&input, &configured).unwrap();
    let attempt = dir.path().join("with-segment");
    let run = |path: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "isolated-run",
                "--capture-final",
                "--run-id",
                "amber",
                "--attempt-id",
                "segment",
                "--attempt",
            ])
            .arg(path)
            .arg(&input)
            .output()
            .unwrap()
    };
    let result = run(&attempt);
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let record_path = attempt.join("record.json");
    let record_bytes = fs::read(&record_path).unwrap();
    let record: serde_json::Value = serde_json::from_slice(&record_bytes).unwrap();
    assert_eq!(record["state"], "completed");
    assert_eq!(record["capture"]["version"], 3);
    let segment = &record["outputs"][0]["segment"];
    assert_eq!(segment["version"], 1);
    assert_eq!(segment["parent"], serde_json::Value::Null);
    assert_eq!(segment["start_step"], 0);
    assert_eq!(segment["first_frame_step"], 2);
    assert_eq!(segment["last_frame_step"], 4);
    assert_eq!(segment["frame_count"], 2);
    assert_eq!(segment["initial_frame_included"], false);
    assert_eq!(segment["final_frame_matches_capture"], true);
    let trajectory = attempt.join("outputs/segment.trr");
    let bytes = fs::read(&trajectory).unwrap();
    assert_eq!(segment["sha256"], format!("{:x}", Sha256::digest(&bytes)));
    let mut reader = chemfiles::Trajectory::open(&trajectory, 'r').unwrap();
    assert_eq!(reader.nsteps(), 2);
    for expected in [2, 4] {
        let mut frame = chemfiles::Frame::new();
        reader.read(&mut frame).unwrap();
        assert_eq!(frame.step(), expected);
        let Some(chemfiles::Property::Double(time_ps)) = frame.get("time") else {
            panic!("missing frame time")
        };
        assert!((time_ps - expected as f64 * 0.1 / 1000.0).abs() < 1e-8);
        assert!(frame.velocities().is_some());
    }
    drop(reader);
    let capture = attempt.join("capture.json");
    let capture_bytes = fs::read(&capture).unwrap();
    let envelope: serde_json::Value = serde_json::from_slice(&capture_bytes).unwrap();
    let payload: serde_json::Value =
        serde_json::from_str(envelope["payload"].as_str().unwrap()).unwrap();
    assert_eq!(&payload["segment"], segment);
    let verify = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["verify-diagnostic", "--attempt"])
            .arg(&attempt)
            .arg("--capture")
            .arg(&capture)
            .output()
            .unwrap()
    };
    let verified = verify();
    assert!(verified.status.success(), "{}", String::from_utf8_lossy(&verified.stdout));
    let mut damaged = bytes.clone();
    let last = damaged.len() - 1;
    damaged[last] ^= 1;
    fs::write(&trajectory, &damaged).unwrap();
    assert!(!verify().status.success());
    fs::write(&trajectory, &bytes).unwrap();
    assert!(verify().status.success());

    // Recompute all untrusted checksums after altering the last frame. The
    // structural readback must still reject disagreement with the capture.
    let modified_path = dir.path().join("modified.trr");
    {
        let mut input_frames = chemfiles::Trajectory::open(&trajectory, 'r').unwrap();
        let mut output_frames = chemfiles::Trajectory::open(&modified_path, 'w').unwrap();
        for index in 0..2 {
            let mut frame = chemfiles::Frame::new();
            input_frames.read(&mut frame).unwrap();
            if index == 1 {
                frame.positions_mut()[0][0] += 1.0;
            }
            output_frames.write(&frame).unwrap();
        }
    }
    let modified = fs::read(&modified_path).unwrap();
    let modified_hash = format!("{:x}", Sha256::digest(&modified));
    let mut changed_payload = payload.clone();
    changed_payload["segment"]["size"] = serde_json::json!(modified.len());
    changed_payload["segment"]["sha256"] = serde_json::json!(modified_hash);
    let encoded_payload = serde_json::to_string(&changed_payload).unwrap();
    let mut changed_envelope = envelope.clone();
    changed_envelope["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(encoded_payload.as_bytes())));
    changed_envelope["payload"] = serde_json::json!(encoded_payload);
    let changed_capture = serde_json::to_vec(&changed_envelope).unwrap();
    let mut changed_record = record.clone();
    changed_record["outputs"][0]["segment"] = changed_payload["segment"].clone();
    changed_record["outputs"][0]["size"] = serde_json::json!(modified.len());
    changed_record["outputs"][0]["sha256"] = changed_payload["segment"]["sha256"].clone();
    changed_record["capture"]["size"] = serde_json::json!(changed_capture.len());
    changed_record["capture"]["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(&changed_capture)));
    fs::write(&trajectory, &modified).unwrap();
    fs::write(&capture, &changed_capture).unwrap();
    fs::write(&record_path, serde_json::to_vec(&changed_record).unwrap()).unwrap();
    let checked = verify();
    assert!(!checked.status.success());
    let error: serde_json::Value = serde_json::from_slice(&checked.stdout).unwrap();
    assert!(error["message"].as_str().unwrap().contains("final trajectory frame"), "{error}");
    fs::write(&trajectory, &bytes).unwrap();
    fs::write(&capture, &capture_bytes).unwrap();
    fs::write(&record_path, &record_bytes).unwrap();

    let elsewhere = dir.path().join("elsewhere");
    fs::create_dir(&elsewhere).unwrap();
    let external_trajectory = elsewhere.join("segment.trr");
    fs::write(&external_trajectory, &bytes).unwrap();
    let mut wrong_path = record.clone();
    wrong_path["outputs"][0]["path"] = serde_json::json!(external_trajectory);
    fs::write(&record_path, serde_json::to_vec(&wrong_path).unwrap()).unwrap();
    assert!(!verify().status.success());
    fs::write(&record_path, &record_bytes).unwrap();

    // A partial interval would omit the captured final step; reject it before
    // creating the attempt rather than silently inserting an irregular frame.
    fs::write(&input, configured.replace("frequency = 2", "frequency = 3")).unwrap();
    let rejected = dir.path().join("partial-interval");
    assert!(!run(&rejected).status.success());
    assert!(!rejected.exists());
}

#[test]
fn controlled_wrapped_trajectory_is_versioned_and_preserves_capture_state() {
    let dir = tempfile::tempdir().unwrap();
    let _ = amber_diagnostic_fixture(dir.path());
    let input = dir.path().join("amber.toml");
    let configured = fs::read_to_string(&input).unwrap().replace("1 fs", "0.1 fs").replace(
        "nsteps = 2",
        "nsteps = 4\noutputs = [{type = 'Trajectory', file = 'segment.trr', frequency = 1}]",
    );
    fs::write(&input, configured).unwrap();
    fs::write(
        dir.path().join("system.inpcrd"),
        "bond\n       2\n 15.2 0.0 0.0  16.4 0.0 0.0\n 0 0 0 0 0 0\n 30 30 30 90 90 90\n",
    )
    .unwrap();
    let run = |name: &str, wrapped: bool| {
        let attempt = dir.path().join(name);
        let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
        command
            .args([
                "isolated-run",
                "--capture-final",
                "--run-id",
                "amber",
                "--attempt-id",
                "1",
                "--attempt",
            ])
            .arg(&attempt);
        if wrapped {
            command.arg("--wrap-trajectory");
        }
        let output = command.arg(&input).output().unwrap();
        assert!(
            output.status.success(),
            "{} {}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        attempt
    };
    let unwrapped = run("unwrapped", false);
    let wrapped = run("wrapped", true);
    let read = |attempt: &std::path::Path, name: &str| -> serde_json::Value {
        serde_json::from_slice(&fs::read(attempt.join(name)).unwrap()).unwrap()
    };
    let original_record = read(&unwrapped, "record.json");
    let record = read(&wrapped, "record.json");
    assert_eq!(original_record["schema_version"], 1);
    assert!(original_record.get("trajectory_representation").is_none());
    assert_eq!(original_record["outputs"][0]["segment"]["version"], 1);
    assert_eq!(record["schema_version"], 2);
    assert_eq!(record["trajectory_representation"], "centered-orthorhombic-atom-v1");
    assert_eq!(record["capture"]["version"], 4);
    assert_eq!(record["outputs"][0]["segment"]["version"], 2);
    assert!(record["outputs"][0]["segment"].get("final_frame_matches_capture").is_none());
    assert_eq!(record["outputs"][0]["segment"]["final_frame_matches_wrapped_capture"], true);
    let payload = |attempt: &std::path::Path| -> serde_json::Value {
        let envelope = read(attempt, "capture.json");
        serde_json::from_str(envelope["payload"].as_str().unwrap()).unwrap()
    };
    let plain_payload = payload(&unwrapped);
    let wrapped_payload = payload(&wrapped);
    let plain_bundle: serde_json::Value =
        serde_json::from_str(plain_payload["bundle"].as_str().unwrap()).unwrap();
    let wrapped_bundle: serde_json::Value =
        serde_json::from_str(wrapped_payload["bundle"].as_str().unwrap()).unwrap();
    assert_eq!(plain_bundle["phase"], wrapped_bundle["phase"]);
    let mut plain_trr =
        chemfiles::Trajectory::open(unwrapped.join("outputs/segment.trr"), 'r').unwrap();
    let mut wrapped_trr =
        chemfiles::Trajectory::open(wrapped.join("outputs/segment.trr"), 'r').unwrap();
    for _ in 0..4 {
        let mut plain = chemfiles::Frame::new();
        let mut image = chemfiles::Frame::new();
        plain_trr.read(&mut plain).unwrap();
        wrapped_trr.read(&mut image).unwrap();
        for atom in 0..2 {
            assert!(
                (image.positions()[atom][0] - (plain.positions()[atom][0] - 30.0)).abs() < 1e-4
            );
            assert!((-15.0001..=15.0001).contains(&image.positions()[atom][0]));
            assert_eq!(plain.velocities().unwrap()[atom], image.velocities().unwrap()[atom]);
        }
    }
    let verify = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .arg("verify-diagnostic")
            .arg("--attempt")
            .arg(&wrapped)
            .arg("--capture")
            .arg(wrapped.join("capture.json"))
            .output()
            .unwrap()
    };
    let result = verify();
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    let selections = dir.path().join("wrapped-selections.toml");
    fs::write(&selections, "timestep = '0.1 fs'\n[[selection]]\nname = 'all'\nindex = [0, 1]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'all'\n").unwrap();
    let analysis = dir.path().join("wrapped-analysis");
    let analyzed = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["offline-analysis", "--attempt"])
        .arg(&wrapped)
        .arg("--selections")
        .arg(&selections)
        .arg("--output")
        .arg(&analysis)
        .args(["--whole-molecule-max-bond", "2.0"])
        .output()
        .unwrap();
    assert!(analyzed.status.success(), "{}", String::from_utf8_lossy(&analyzed.stdout));
    let verified_analysis = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-offline-analysis", "--analysis"])
        .arg(&analysis)
        .output()
        .unwrap();
    assert!(
        verified_analysis.status.success(),
        "{}",
        String::from_utf8_lossy(&verified_analysis.stdout)
    );
    let record_path = wrapped.join("record.json");
    let bytes = fs::read(&record_path).unwrap();
    let mut tampered = record.clone();
    tampered["trajectory_representation"] = serde_json::json!("unknown");
    fs::write(&record_path, serde_json::to_vec(&tampered).unwrap()).unwrap();
    assert!(!verify().status.success());
    let mut downgraded = record.clone();
    downgraded["schema_version"] = serde_json::json!(1);
    downgraded.as_object_mut().unwrap().remove("trajectory_representation");
    fs::write(&record_path, serde_json::to_vec(&downgraded).unwrap()).unwrap();
    assert!(!verify().status.success());
    let mut changed_segment = record.clone();
    changed_segment["outputs"][0]["segment"]["coordinate_representation"] =
        serde_json::json!("unknown");
    fs::write(&record_path, serde_json::to_vec(&changed_segment).unwrap()).unwrap();
    assert!(!verify().status.success());
    fs::write(&record_path, &bytes).unwrap();
    assert!(verify().status.success());
    let invalid = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--wrap-trajectory",
            "--run-id",
            "x",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(dir.path().join("invalid"))
        .arg(&input)
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(!dir.path().join("invalid").exists());
    let no_trajectory = dir.path().join("no-trajectory.toml");
    fs::write(
        &no_trajectory,
        fs::read_to_string(&input).unwrap().replace(
            "\noutputs = [{type = 'Trajectory', file = 'segment.trr', frequency = 1}]",
            "",
        ),
    )
    .unwrap();
    let invalid = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--wrap-trajectory",
            "--run-id",
            "x",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(dir.path().join("no-trajectory"))
        .arg(no_trajectory)
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert!(!dir.path().join("no-trajectory").exists());
}

#[test]
fn controlled_segment_round_trips_a_triclinic_cell() {
    let dir = tempfile::tempdir().unwrap();
    let _ = amber_diagnostic_fixture(dir.path());
    let coordinates = dir.path().join("system.inpcrd");
    let text = fs::read_to_string(&coordinates).unwrap();
    fs::write(
        &coordinates,
        text.replace("30.0 30.0 30.0 90.0 90.0 90.0", "30.0 30.0 30.0 80.0 95.0 100.0"),
    )
    .unwrap();
    let input = dir.path().join("amber.toml");
    let text = fs::read_to_string(&input).unwrap();
    fs::write(
        &input,
        text.replace(
            "nsteps = 2",
            "nsteps = 2\noutputs = [{type = 'Trajectory', file = 'triclinic.trr', frequency = 1}]",
        ),
    )
    .unwrap();
    let attempt = dir.path().join("triclinic-attempt");
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "amber",
            "--attempt-id",
            "triclinic",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let verify = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["verify-diagnostic", "--attempt"])
        .arg(&attempt)
        .arg("--capture")
        .arg(attempt.join("capture.json"))
        .output()
        .unwrap();
    assert!(verify.status.success(), "{}", String::from_utf8_lossy(&verify.stdout));
    let wrapped_attempt = dir.path().join("triclinic-wrapped");
    let wrapped = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--wrap-trajectory",
            "--run-id",
            "amber",
            "--attempt-id",
            "wrapped",
            "--attempt",
        ])
        .arg(&wrapped_attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!wrapped.status.success());
    assert!(!wrapped_attempt.join("capture.json").exists());
    let selection = dir.path().join("whole-triclinic.toml");
    fs::write(&selection, "timestep = '1 fs'\n[[selection]]\nname = 'all'\nindex = [0, 1]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'all'\n").unwrap();
    let unsupported = dir.path().join("unsupported-triclinic");
    let analyzed = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["offline-analysis", "--attempt"])
        .arg(&attempt)
        .arg("--selections")
        .arg(selection)
        .arg("--output")
        .arg(&unsupported)
        .args(["--whole-molecule-max-bond", "2.0"])
        .output()
        .unwrap();
    assert!(!analyzed.status.success());
    assert!(!unsupported.exists());
}

#[test]
fn isolated_capture_uses_seeded_velocities_and_matches_normal_md() {
    use sha2::{Digest, Sha256};

    let dir = tempfile::tempdir().unwrap();
    let _ = amber_diagnostic_fixture(dir.path());
    let attempt = dir.path().join("captured-attempt");
    let input = dir.path().join("amber.toml");
    let fractional_timestep = fs::read_to_string(&input).unwrap().replace("1 fs", "0.1 fs");
    fs::write(&input, fractional_timestep).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "amber",
            "--attempt-id",
            "capture",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{} {}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let response: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    let record = &response["record"];
    assert_eq!(record["state"], "completed");
    assert_eq!(record["execution_mode"], "controlled-capture");
    assert_eq!(record["completed_steps"], 2);
    assert_eq!(record["physical_time_fs"], 0.2);
    let capture_path = attempt.join("capture.json");
    let capture_bytes = fs::read(&capture_path).unwrap();
    assert_eq!(record["capture"]["sha256"], format!("{:x}", Sha256::digest(&capture_bytes)));
    let envelope: serde_json::Value = serde_json::from_slice(&capture_bytes).unwrap();
    let payload: serde_json::Value =
        serde_json::from_str(envelope["payload"].as_str().unwrap()).unwrap();
    assert_eq!(payload["kind"], "isolated-amber-capture");
    assert_eq!(payload["velocity_source"], "seeded-boltzmann");
    assert_eq!(payload["source"]["velocity_initialization"]["seed"], 11);
    let bundle: serde_json::Value =
        serde_json::from_str(payload["bundle"].as_str().unwrap()).unwrap();

    // Compare with the actual input reader and normal MD propagator, including
    // initialized velocities and the final built-in thermostat RNG stream.
    let input_reader = gumol_input::Input::new(attempt.join("inputs/simulation.toml")).unwrap();
    let mut expected = input_reader.read().unwrap();
    expected.simulation.run(&mut expected.system, expected.nsteps);
    for (index, particle) in expected.system.particles().iter().enumerate() {
        for component in 0..3 {
            assert_eq!(
                bundle["phase"]["position_bits"][index][component],
                format!("{:016x}", particle.position[component].to_bits())
            );
            assert_eq!(
                bundle["phase"]["velocity_bits"][index][component],
                format!("{:016x}", particle.velocity[component].to_bits())
            );
        }
    }
    assert_eq!(
        bundle["csvr_random_state"],
        expected.simulation.csvr_random_state().unwrap().to_json()
    );
    let verify = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["verify-diagnostic", "--attempt"])
            .arg(&attempt)
            .arg("--capture")
            .arg(&capture_path)
            .output()
            .unwrap()
    };
    let verified = verify();
    assert!(verified.status.success(), "{}", String::from_utf8_lossy(&verified.stdout));
    let record_path = attempt.join("record.json");
    let record_bytes = fs::read(&record_path).unwrap();
    let record_hash = format!("{:x}", Sha256::digest(&record_bytes));
    let verify_pinned = |digest: &str| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["verify-diagnostic", "--attempt"])
            .arg(&attempt)
            .arg("--capture")
            .arg(&capture_path)
            .args(["--record-sha256", digest])
            .output()
            .unwrap()
    };
    let pinned = verify_pinned(&record_hash);
    assert!(pinned.status.success(), "{}", String::from_utf8_lossy(&pinned.stdout));
    let pinned_json: serde_json::Value = serde_json::from_slice(&pinned.stdout).unwrap();
    assert_eq!(pinned_json["detail"]["record_digest_matched"], true);
    assert_eq!(pinned_json["detail"]["capture_bound_to_record"], true);
    assert!(!verify_pinned(&"0".repeat(64)).status.success());
    let mut changed: serde_json::Value = serde_json::from_slice(&record_bytes).unwrap();
    changed["capture"]["sha256"] = serde_json::json!("0".repeat(64));
    fs::write(&record_path, serde_json::to_vec(&changed).unwrap()).unwrap();
    assert!(!verify().status.success());
    fs::write(&record_path, &record_bytes).unwrap();
    fs::write(&capture_path, b"incomplete").unwrap();
    assert!(!verify().status.success());
    fs::write(&capture_path, &capture_bytes).unwrap();

    let unsafe_input = dir.path().join("outputs.toml");
    let original = fs::read_to_string(&input).unwrap();
    fs::write(
        &unsafe_input,
        original.replace(
            "nsteps = 2",
            "nsteps = 2\noutputs = [{type = 'Trajectory', file = 'trajectory.xyz', frequency = 1}]",
        ),
    )
    .unwrap();
    let rejected_attempt = dir.path().join("rejected");
    let rejected = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "amber",
            "--attempt-id",
            "rejected",
            "--attempt",
        ])
        .arg(&rejected_attempt)
        .arg(&unsafe_input)
        .output()
        .unwrap();
    assert!(!rejected.status.success());
    assert!(!rejected_attempt.exists());

    let constrained_input = dir.path().join("constraints.toml");
    fs::write(&constrained_input, format!("{original}\nintegrator = {{type = 'VelocityVerlet', constraints = 'hydrogen-bonds'}}\n")).unwrap();
    let constrained_attempt = dir.path().join("constrained");
    let constrained = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "amber",
            "--attempt-id",
            "constraints",
            "--attempt",
        ])
        .arg(&constrained_attempt)
        .arg(&constrained_input)
        .output()
        .unwrap();
    assert!(!constrained.status.success());
    let constrained_record: serde_json::Value =
        serde_json::from_slice(&fs::read(constrained_attempt.join("record.json")).unwrap())
            .unwrap();
    assert_eq!(constrained_record["state"], "failed");
    assert!(!constrained_attempt.join("capture.json").exists());
}

#[test]
fn isolated_run_snapshots_inputs_and_records_completion() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let input = dir.path().join("input.toml");
    let attempt = dir.path().join("attempt");
    fs::write(&input, isolated_input(&structure, "trajectory.xyz", 11, 17)).unwrap();
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "isolated-run",
                "--run-id",
                "smoke",
                "--attempt-id",
                "1",
                "--attempt",
            ])
            .arg(&attempt)
            .arg(&input)
            .output()
            .unwrap()
    };
    let result = run();
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    let reply: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    let record: serde_json::Value =
        serde_json::from_slice(&fs::read(attempt.join("record.json")).unwrap()).unwrap();
    assert_eq!(reply["record"], record);
    assert_eq!(record["schema_version"], 1);
    assert_eq!(record["state"], "completed");
    assert_eq!(record["completed_steps"], 2);
    assert_eq!(record["physical_time_fs"], 2.0);
    assert_eq!(record["velocity_seed"], 11);
    assert_eq!(record["thermostat_seed"], 17);
    assert_eq!(record["input_bundle"]["version"], 1);
    assert_eq!(record["input_bundle"]["algorithm"], "sha256");
    assert_eq!(
        record["input_bundle"]["components"].as_array().unwrap().len(),
        record["inputs"].as_array().unwrap().len() + 2
    );
    for phase in [
        "before_validation",
        "after_validation",
        "before_execution",
        "after_execution",
        "before_completion",
    ] {
        assert_eq!(record["input_verification"][phase], "verified");
    }
    assert_eq!(record["outputs"].as_array().unwrap().len(), 1);
    assert!(attempt.join("outputs/trajectory.xyz").is_file());
    let output_hash = format!(
        "{:x}",
        Sha256::digest(fs::read(attempt.join("outputs/trajectory.xyz")).unwrap())
    );
    assert_eq!(record["outputs"][0]["sha256"], output_hash);
    let snapshot_hash =
        format!("{:x}", Sha256::digest(fs::read(attempt.join("inputs/file.xyz")).unwrap()));
    assert_eq!(record["inputs"][1]["sha256"], snapshot_hash);
    let before = fs::read(attempt.join("record.json")).unwrap();
    assert!(!run().status.success());
    assert_eq!(before, fs::read(attempt.join("record.json")).unwrap());
}

#[test]
fn isolated_run_rejects_escape_and_records_validation_failure() {
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let input = dir.path().join("input.toml");
    let attempt = dir.path().join("attempt");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "isolated-run",
                "--run-id",
                "smoke",
                "--attempt-id",
                "1",
                "--attempt",
            ])
            .arg(&attempt)
            .arg(&input)
            .output()
            .unwrap()
    };
    fs::write(&input, isolated_input(&structure, "../escape.xyz", 11, 17)).unwrap();
    assert!(!run().status.success());
    assert!(!attempt.exists());
    fs::write(&input, isolated_input(&structure, "trajectory.xyz", 11, 11)).unwrap();
    assert!(!run().status.success());
    assert!(!attempt.exists());
    fs::write(
        &input,
        isolated_input(&structure, "trajectory.xyz", 11, 17).replace("1 fs", "-1 fs"),
    )
    .unwrap();
    assert!(!run().status.success());
    let record: serde_json::Value =
        serde_json::from_slice(&fs::read(attempt.join("record.json")).unwrap()).unwrap();
    assert_eq!(record["state"], "failed");
    assert_eq!(record["validation"]["exit_code"], 3);
    assert_eq!(record["input_verification"]["before_validation"], "verified");
    assert_eq!(record["input_verification"]["after_validation"], "verified");
    assert!(record["input_verification"]["before_execution"].is_null());
    assert!(record["input_verification"]["after_execution"].is_null());
    assert!(record["input_verification"]["before_completion"].is_null());
    assert!(!attempt.join("outputs/trajectory.xyz").exists());
}

#[test]
fn isolated_run_records_analysis_inputs_and_finalized_reports() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.toml");
    let attempt = dir.path().join("attempt");
    fs::write(dir.path().join("atoms.xyz"), "2\ntest\nAr 0 0 0\nAr 3 0 0\n").unwrap();
    let selection = "timestep = '1 fs'\nblock = '2 fs'\n[[observable]]\nname = 'pair'\nkind = 'distance'\nfirst = 0\nsecond = 1\n";
    fs::write(dir.path().join("selected.toml"), selection).unwrap();
    let config = isolated_input("atoms.xyz", "trajectory.xyz", 11, 17).replace(
        "outputs = [{type = \"Trajectory\", file = \"trajectory.xyz\", frequency = 1}]",
        "outputs = [{type = \"Trajectory\", file = \"trajectory.xyz\", frequency = 1}, {type = \"Analysis\", file = \"analysis.txt\", selections = \"selected.toml\", frequency = 1}]",
    );
    fs::write(&input, config).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--run-id",
            "smoke",
            "--attempt-id",
            "analysis",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    let record: serde_json::Value =
        serde_json::from_slice(&fs::read(attempt.join("record.json")).unwrap()).unwrap();
    assert_eq!(record["state"], "completed");
    assert_eq!(
        record["inputs"][2]["sha256"],
        format!("{:x}", Sha256::digest(selection.as_bytes()))
    );
    assert_eq!(fs::read_to_string(attempt.join("inputs/analysis-1.toml")).unwrap(), selection);
    let output = fs::read(attempt.join("outputs/analysis.txt")).unwrap();
    assert!(output.ends_with(b"# gumol analysis end\n"));
    assert_eq!(record["outputs"][1]["type"], "Analysis");
    assert_eq!(record["outputs"][1]["sha256"], format!("{:x}", Sha256::digest(output)));
}

#[test]
fn isolated_run_missing_analysis_selections_fails_without_outputs() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.toml");
    let attempt = dir.path().join("attempt");
    fs::write(dir.path().join("atoms.xyz"), "2\ntest\nAr 0 0 0\nAr 3 0 0\n").unwrap();
    let config = isolated_input("atoms.xyz", "analysis.txt", 11, 17).replace(
        "type = \"Trajectory\", file = \"analysis.txt\"",
        "type = \"Analysis\", file = \"analysis.txt\", selections = \"missing.toml\"",
    );
    fs::write(&input, config).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--run-id",
            "smoke",
            "--attempt-id",
            "missing",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!result.status.success());
    let record: serde_json::Value =
        serde_json::from_slice(&fs::read(attempt.join("record.json")).unwrap()).unwrap();
    assert_eq!(record["state"], "failed");
    assert!(!attempt.join("outputs/analysis.txt").exists());
}

#[test]
fn gro_trajectory_records_physical_time_for_each_step() {
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let trajectory = dir.path().join("trajectory.gro");
    let input = dir.path().join("input.toml");
    fs::write(
        &input,
        format!(
            r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 3
outputs = [{{type = "Trajectory", file = "{}", frequency = 1}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "2 fs"
integrator = {{type = "VelocityVerlet"}}
"#,
            trajectory.display()
        ),
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
    assert_eq!(String::from_utf8(result.stdout).unwrap().lines().count(), 1);
    let text = fs::read_to_string(&trajectory).unwrap();
    let titles: Vec<_> = text.lines().filter(|line| line.starts_with("Gumol t=")).collect();
    assert_eq!(
        titles,
        vec![
            "Gumol t= 0.00200000",
            "Gumol t= 0.00400000",
            "Gumol t= 0.00600000"
        ]
    );
}

#[test]
fn validation_rejects_timed_trajectory_without_a_physical_clock() {
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let output = dir.path().join("trajectory.xtc");
    let input = dir.path().join("input.toml");
    fs::write(&output, "preserve").unwrap();
    fs::write(
        &input,
        format!(
            r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 1
outputs = [{{type = "Trajectory", file = "{}"}}]
[simulations.propagator]
type = "MonteCarlo"
temperature = "300 K"
moves = [{{type = "Translate", delta = "1 A", frequency = 1}}]
"#,
            output.display()
        ),
    )
    .unwrap();
    for validate in [true, false] {
        let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
        command.args(["--output-format", "json"]);
        if validate {
            command.arg("--validate");
        }
        let result = command.arg(&input).output().unwrap();
        assert!(!result.status.success(), "{result:?}");
        assert_eq!(String::from_utf8(result.stdout).unwrap().lines().count(), 1);
        assert_eq!(fs::read_to_string(&output).unwrap(), "preserve");
    }
}

#[test]
fn hbond_occupancy_is_validated_and_reported_by_the_cli() {
    let dir = tempfile::tempdir().unwrap();
    let structure = dir.path().join("bond.xyz");
    fs::write(&structure, "3\nexplicit triplet\nO 0 0 0\nH 1 0 0\nO 3 0 0\n").unwrap();
    let selections = dir.path().join("analysis.toml");
    let report = dir.path().join("analysis.dat");
    let input = dir.path().join("input.toml");
    let config = format!(
        r#"[input]
version = 1
[[systems]]
file = "{}"
cell = 20
guess_bonds = true
[[simulations]]
nsteps = 2
outputs = [{{type = "Analysis", file = "{}", selections = "{}", frequency = 1}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
integrator = {{type = "VelocityVerlet"}}
"#,
        structure.display(),
        report.display(),
        selections.display()
    );
    fs::write(&input, config).unwrap();
    let selection = |acceptor| {
        format!(
        "timestep = '1 fs'\nblock = '2 fs'\n[[observable]]\nname = 'target'\nkind = 'hbond_occupancy'\ndonor = 0\nhydrogen = 1\nacceptor = {acceptor}\n"
    )
    };
    fs::write(&selections, selection(3)).unwrap();
    fs::write(&report, "preserve existing output").unwrap();
    for validate in [true, false] {
        let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
        command.args(["--output-format", "json"]);
        if validate {
            command.arg("--validate");
        }
        let result = command.arg(&input).output().unwrap();
        assert!(!result.status.success(), "{result:?}");
        assert_eq!(String::from_utf8(result.stdout).unwrap().lines().count(), 1);
        assert_eq!(fs::read_to_string(&report).unwrap(), "preserve existing output");
    }
    fs::write(&selections, selection(2)).unwrap();
    let validated = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--validate", "--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(validated.status.success(), "{validated:?}");
    assert_eq!(fs::read_to_string(&report).unwrap(), "preserve existing output");
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
    assert_eq!(String::from_utf8(result.stdout).unwrap().lines().count(), 1);
    let report = fs::read_to_string(report).unwrap();
    assert!(report.contains("# hbond_occupancy target 0 1 2 2 2 1.00000000"), "{report}");
    assert!(report.ends_with("# gumol analysis end\n"), "{report}");
}

#[test]
fn gro_velocity_is_converted_for_dynamics_and_trajectory_output() {
    let dir = tempfile::tempdir().unwrap();
    let structure = dir.path().join("input.gro");
    let gro = format!(
        "velocity reference\n    1\n{:5}{:<5}{:>5}{:5}{:8.3}{:8.3}{:8.3}{:8.4}{:8.4}{:8.4}\n   4.00000   4.00000   4.00000\n",
        1, "ARG", "Ar", 1, 1.0, 1.0, 1.0, 3.0, -1.0, 0.2
    );
    fs::write(&structure, gro).unwrap();
    let data = dir.path().join("velocity.dat");
    let trajectory = dir.path().join("trajectory.gro");
    let config = format!(
        r#"[input]
version = 1
[[systems]]
file = "{}"
[[simulations]]
nsteps = 1
outputs = [{{type = "Custom", file = "{}", template = "{{vx[0]}} {{vy[0]}} {{vz[0]}}"}}, {{type = "Trajectory", file = "{}"}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
integrator = {{type = "VelocityVerlet"}}
"#,
        structure.display(),
        data.display(),
        trajectory.display()
    );
    let input = dir.path().join("input.toml");
    fs::write(&input, config).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
    let stdout = String::from_utf8(result.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    let text = fs::read_to_string(data).unwrap();
    let line = text.lines().find(|line| !line.starts_with('#')).unwrap();
    let values: Vec<f64> = line.split_whitespace().map(|value| value.parse().unwrap()).collect();
    assert_eq!(values.len(), 3);
    for (actual, expected) in values.iter().zip([0.03, -0.01, 0.002]) {
        assert!((actual - expected).abs() < 1e-12, "{actual} != {expected}");
    }
    let text = fs::read_to_string(trajectory).unwrap();
    let atom = text.lines().nth(2).unwrap();
    let written_nm_per_ps: f64 = atom[44..52].trim().parse().unwrap();
    assert!((written_nm_per_ps - 3.0).abs() < 1e-4);
}

#[test]
fn reference_linear_barostat_validation_is_explicit() {
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    for (coupling, scaling, constraints, expected) in [
        ("semi-isotropic", "reference-linear", "none", 0),
        ("semi-isotropic", "legacy", "none", 0),
        ("anisotropic", "reference-linear", "none", 3),
        ("semi-isotropic", "reference-linear", "hydrogen-bonds", 3),
    ] {
        let output = dir.path().join("must-not-exist.dat");
        let config = format!(
            r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 1
outputs = [{{type = "Energy", file = "{}"}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "2 fs"
integrator = {{type = "AnisoBerendsenBarostat", pressure = "1 bar", timestep = 500, coupling = "{coupling}", scaling = "{scaling}", constraints = "{constraints}"}}
"#,
            output.display()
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
            Some(expected),
            "{coupling}/{scaling}/{constraints}: {result:?}"
        );
        assert_eq!(String::from_utf8(result.stdout).unwrap().lines().count(), 1);
        assert!(!output.exists());
    }
}

#[cfg(unix)]
#[test]
fn input_log_and_output_aliases_are_rejected_before_files_are_opened() {
    use std::os::unix::fs::symlink;

    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.toml");
    let structure = dir.path().join("structure.xyz");
    let source = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    fs::copy(source, &structure).unwrap();
    let structure_contents = fs::read(&structure).unwrap();
    let alias = dir.path().join("structure-hardlink.xyz");
    fs::hard_link(&structure, &alias).unwrap();
    let config_alias = dir.path().join("config-symlink.toml");
    symlink(&input, &config_alias).unwrap();
    let log = dir.path().join("run.log");
    let log_alias = dir.path().join("run-link.log");
    symlink(&log, &log_alias).unwrap();
    let output = dir.path().join("energy.dat");
    let selection = dir.path().join("selections.toml");
    fs::write(&selection, "selection must remain").unwrap();
    let dose = dir.path().join("dose.json");
    fs::write(&dose, "dose must remain").unwrap();

    for case in 0..9 {
        fs::write(&log, "log must remain").unwrap();
        fs::write(&output, "output must remain").unwrap();
        let log_section = match case {
            0 => format!("[log]\ntarget = \"{}\"\n", input.display()),
            1 => format!("[log]\ntarget = \"{}\"\n", alias.display()),
            4 => format!("[log]\ntarget = \"{}\"\n", output.display()),
            7 => format!(
                "[log]\ntargets = [{{target = '{}'}}, {{target = '{}'}}]\n",
                log.display(),
                log_alias.display()
            ),
            _ => format!("[log]\ntarget = \"{}\"\n", log.display()),
        };
        let output_section = match case {
            2 => format!("outputs = [{{type = 'Energy', file = '{}'}}]", config_alias.display()),
            3 => format!("outputs = [{{type = 'Energy', file = '{}'}}]", structure.display()),
            5 => format!(
                "outputs = [{{type = 'Analysis', file = '{}', selections = '{}'}}]",
                selection.display(),
                selection.display()
            ),
            8 => "outputs = [{type = 'Energy', file = 'structure.xyz'}]".to_string(),
            _ => format!("outputs = [{{type = 'Energy', file = '{}'}}]", output.display()),
        };
        let ionization = if case == 6 {
            format!("[ionization]\ndose = '{}'\nreport = '{}'\n", dose.display(), dose.display())
        } else {
            String::new()
        };
        let config = format!(
            r#"[input]
version = 1
{log_section}
[[systems]]
file = "{}"
cell = 30
{ionization}
[[simulations]]
nsteps = 1
{output_section}
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#,
            structure.display()
        );
        fs::write(&input, &config).unwrap();
        for validate in [true, false] {
            let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
            command.args(["--output-format", "json"]);
            command.current_dir(dir.path());
            if validate {
                command.arg("--validate");
            }
            let result = command.arg(&input).output().unwrap();
            assert_eq!(result.status.code(), Some(3), "case {case}: {result:?}");
            let stdout = String::from_utf8(result.stdout).unwrap();
            assert_eq!(stdout.lines().count(), 1, "case {case}: {stdout}");
            assert!(stdout.contains("\"status\":\"error\""), "case {case}: {stdout}");
            assert_eq!(fs::read(&structure).unwrap(), structure_contents, "case {case}");
            assert_eq!(fs::read_to_string(&input).unwrap(), config, "case {case}");
            assert_eq!(fs::read_to_string(&log).unwrap(), "log must remain", "case {case}");
            assert_eq!(fs::read_to_string(&output).unwrap(), "output must remain", "case {case}");
            assert_eq!(fs::read_to_string(&selection).unwrap(), "selection must remain");
            assert_eq!(fs::read_to_string(&dose).unwrap(), "dose must remain");
        }
    }
}

#[cfg(unix)]
#[test]
fn duplicate_output_destinations_are_rejected_before_truncation() {
    use std::os::unix::fs::symlink;

    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let first = dir.path().join("keep.dat");
    let symlink_file = dir.path().join("symbolic.dat");
    let hardlink_file = dir.path().join("hard.dat");
    let symlink_dir = dir.path().join("alias");
    let dangling = dir.path().join("dangling.dat");
    fs::write(&first, "preserve me").unwrap();
    symlink(&first, &symlink_file).unwrap();
    fs::hard_link(&first, &hardlink_file).unwrap();
    symlink(dir.path(), &symlink_dir).unwrap();
    symlink("new.dat", &dangling).unwrap();
    let cases = [
        (first.clone(), first.clone()),
        (first.clone(), dir.path().join(".").join("keep.dat")),
        (first.clone(), symlink_file),
        (first.clone(), hardlink_file),
        (dir.path().join("new.dat"), symlink_dir.join("new.dat")),
        (dir.path().join("new.dat"), dangling),
    ];
    for (first_path, second_path) in cases {
        let config = format!(
            r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 1
outputs = [{{type = "Energy", file = "{}"}}, {{type = "Cell", file = "{}"}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#,
            first_path.display(),
            second_path.display()
        );
        let input = dir.path().join("input.toml");
        fs::write(&input, config).unwrap();
        for validate in [true, false] {
            let mut command = Command::new(env!("CARGO_BIN_EXE_gumol"));
            command.args(["--output-format", "json"]);
            if validate {
                command.arg("--validate");
            }
            let result = command.arg(&input).output().unwrap();
            assert_eq!(result.status.code(), Some(3), "{first_path:?} {second_path:?}: {result:?}");
            let stdout = String::from_utf8(result.stdout).unwrap();
            assert_eq!(stdout.lines().count(), 1);
            assert!(stdout.contains("same destination"), "{stdout}");
            assert_eq!(fs::read_to_string(&first).unwrap(), "preserve me");
            assert!(!dir.path().join("new.dat").exists());
        }
    }
}

#[cfg(target_os = "linux")]
#[test]
fn output_write_failures_report_simulation_error() {
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    for typ in ["Energy", "Cell", "Forces", "Properties", "Stress", "PDB"] {
        let config = format!(
            r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 1
outputs = [{{type = "{typ}", file = "/dev/full", frequency = 1}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#
        );
        let input = dir.path().join("input.toml");
        fs::write(&input, config).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["--output-format", "json"])
            .arg(&input)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(4), "{typ}: {result:?}");
        let stdout = String::from_utf8(result.stdout).unwrap();
        assert_eq!(stdout.lines().count(), 1, "{typ}: {stdout}");
        assert!(stdout.contains("\"status\":\"error\""), "{typ}: {stdout}");
        assert!(stdout.contains("\"phase\":\"simulation\""), "{typ}: {stdout}");
    }
}

#[test]
fn invalid_custom_output_values_report_simulation_error() {
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    for expression in ["x[99999]", "not_a_property"] {
        let output = dir.path().join("custom.txt");
        let config = format!(
            r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 1
outputs = [{{type = "Custom", file = "{}", frequency = 1, template = "{{{expression}}}"}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#,
            output.display()
        );
        let input = dir.path().join("input.toml");
        fs::write(&input, config).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["--output-format", "json"])
            .arg(&input)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(4), "{expression}: {result:?}");
        let stdout = String::from_utf8(result.stdout).unwrap();
        assert_eq!(stdout.lines().count(), 1, "{expression}: {stdout}");
        assert!(stdout.contains("\"status\":\"error\""), "{expression}: {stdout}");
        assert!(stdout.contains("could not evaluate custom output"), "{expression}: {stdout}");
    }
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
fn constrained_barostat_validation_requires_diagnostic_override() {
    let dir = tempfile::tempdir().unwrap();
    let destination = dir.path().join("keep.dat");
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let input = dir.path().join("input.toml");
    for (extra, allowed) in [
        ("", false),
        (", allow_uncorrected_constraint_pressure = true", true),
    ] {
        fs::write(&destination, "preserve output").unwrap();
        let config = format!(
            r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 1
outputs = [{{type = "Energy", file = "{}", frequency = 1}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "2 fs"
integrator = {{type = "AnisoBerendsenBarostat", pressure = "1 bar", timestep = 500, constraints = "hydrogen-bonds"{extra}}}
"#,
            destination.display()
        );
        fs::write(&input, config).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["--validate", "--output-format", "json"])
            .arg(&input)
            .output()
            .unwrap();
        let stdout = String::from_utf8(result.stdout).unwrap();
        assert_eq!(stdout.lines().count(), 1, "{stdout}");
        if allowed {
            assert!(result.status.success(), "{stdout}");
            assert!(stdout.contains("\"status\":\"ok\""), "{stdout}");
            let stderr = String::from_utf8_lossy(&result.stderr);
            assert!(stderr.contains("uncorrected constrained pressure"), "{stderr}");
        } else {
            assert_eq!(result.status.code(), Some(3), "{stdout}");
            assert!(stdout.contains("omits the constraint virial"), "{stdout}");
        }
        assert_eq!(fs::read_to_string(&destination).unwrap(), "preserve output");
    }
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

#[cfg(feature = "pme")]
#[test]
fn amber_pme_order_validation_preserves_json_and_outputs() {
    let directory = tempfile::tempdir().unwrap();
    let input = amber_diagnostic_inputs(directory.path());
    let topology_path = directory.path().join("system.prmtop");
    let topology = fs::read_to_string(&topology_path).unwrap();
    let zero = format!("{:16.8E}{:16.8E}", 0.0, 0.0);
    let charges = format!("{:16.8E}{:16.8E}", 18.2223, -18.2223);
    assert!(topology.contains(&zero));
    fs::write(&topology_path, topology.replacen(&zero, &charges, 1)).unwrap();

    let output_path = directory.path().join("preserve.dat");
    fs::write(&output_path, "preserve output").unwrap();
    let config = fs::read_to_string(&input).unwrap();
    let config = config.replace(
        "[[systems]]\n",
        "[[systems]]\namber_cutoff = '8 A'\namber_coulomb = 'pme'\namber_pme_order = 6\n",
    );
    let capture_config = config.clone();
    let config = config.replace(
        "nsteps = 2\n",
        &format!(
            "nsteps = 2\noutputs = [{{type = 'Energy', file = '{}', frequency = 1}}]\n",
            output_path.display()
        ),
    );
    for (order, expected_code, expected_status) in [(6, 0, "ok"), (3, 3, "error")] {
        fs::write(
            &input,
            config.replace("amber_pme_order = 6", &format!("amber_pme_order = {order}")),
        )
        .unwrap();
        let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["--validate", "--output-format", "json"])
            .arg(&input)
            .env("RAYON_NUM_THREADS", "1")
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(expected_code));
        let stdout = String::from_utf8(output.stdout).unwrap();
        assert_eq!(stdout.lines().count(), 1);
        let result: serde_json::Value = serde_json::from_str(&stdout).unwrap();
        assert_eq!(result["status"], expected_status);
        assert_eq!(fs::read_to_string(&output_path).unwrap(), "preserve output");
    }
    fs::write(&input, &capture_config).unwrap();
    let attempt = directory.path().join("unsupported-order-capture");
    let capture = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "pme-order",
            "--attempt-id",
            "capture",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .env("RAYON_NUM_THREADS", "1")
        .output()
        .unwrap();
    assert!(!capture.status.success());
    let message = format!(
        "{}{}",
        String::from_utf8_lossy(&capture.stdout),
        String::from_utf8_lossy(&capture.stderr)
    );
    assert!(
        message.contains("unsupported diagnostic system field 'amber_pme_order'"),
        "{message}"
    );
    assert!(!attempt.join("capture.json").exists());
}

#[test]
fn amber_lj_shift_validation_preserves_json_and_outputs() {
    let directory = tempfile::tempdir().unwrap();
    let input = amber_diagnostic_inputs(directory.path());
    let original = fs::read_to_string(&input).unwrap();
    let output_path = directory.path().join("preserve.dat");
    fs::write(&output_path, "preserve output").unwrap();
    let config = original.replace(
        "nsteps = 2\n",
        "nsteps = 2\noutputs = [{type = 'Energy', file = 'preserve.dat', frequency = 1}]\n",
    );
    for (fields, expected_code) in [
        ("amber_lj_energy_shift = true\n", 0),
        ("amber_lj_energy_shift = false\n", 0),
        ("amber_lj_energy_shift = 'true'\n", 3),
        ("amber_lj_energy_shift = true\namber_dispersion_correction = true\n", 3),
    ] {
        fs::write(&input, config.replace("[[systems]]\n", &format!("[[systems]]\n{fields}")))
            .unwrap();
        let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args(["--validate", "--output-format", "json"])
            .arg(&input)
            .env("RAYON_NUM_THREADS", "1")
            .output()
            .unwrap();
        assert_eq!(
            output.status.code(),
            Some(expected_code),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stdout = String::from_utf8(output.stdout).unwrap();
        assert_eq!(stdout.lines().count(), 1);
        let result: serde_json::Value = serde_json::from_str(&stdout).unwrap();
        assert_eq!(result["status"], if expected_code == 0 { "ok" } else { "error" });
        assert_eq!(fs::read_to_string(&output_path).unwrap(), "preserve output");
    }
    let without_amber = config.replace("amber_prmtop = \"system.prmtop\"\n", "");
    fs::write(
        &input,
        without_amber.replace("[[systems]]\n", "[[systems]]\namber_lj_energy_shift = true\n"),
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--validate", "--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3));
    let result: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert!(result.to_string().contains("requires an Amber topology"));
    assert_eq!(fs::read_to_string(&output_path).unwrap(), "preserve output");

    fs::write(
        &input,
        original.replace("[[systems]]\n", "[[systems]]\namber_lj_energy_shift = true\n"),
    )
    .unwrap();
    let attempt = directory.path().join("unsupported-shift-capture");
    let capture = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "isolated-run",
            "--capture-final",
            "--run-id",
            "shift",
            "--attempt-id",
            "capture",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .env("RAYON_NUM_THREADS", "1")
        .output()
        .unwrap();
    assert!(!capture.status.success());
    let message = format!(
        "{}{}",
        String::from_utf8_lossy(&capture.stdout),
        String::from_utf8_lossy(&capture.stderr)
    );
    assert!(
        message.contains("unsupported diagnostic system field 'amber_lj_energy_shift'"),
        "{message}"
    );
    assert!(!attempt.join("capture.json").exists());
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
    assert!(!stdout.contains("\"dosimetry\""));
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
fn dose_compute_reports_a_reference_checked_rate_and_compare_passes() {
    let spectrum = format!(
        "{}/data/advanced/dose/spectra/monoenergetic_proton.toml",
        env!("CARGO_MANIFEST_DIR")
    );
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "dose",
            "compute",
            "--spectrum",
            &spectrum,
            "--material",
            "water",
            "--output-format",
            "json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"operation\":\"dose-compute\""));
    assert!(stdout.contains("\"family\":\"advanced-radiation\""));
    assert!(stdout.contains("\"assurance\":\"reference-checked\""));
    assert!(stdout.contains("\"equivalent_dose_rate_sv_per_day\":null"));
    assert!(stdout.contains("\"table_set_version\":\"2026.1\""));

    let compared = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["dose", "compare", "--output-format", "json"])
        .output()
        .unwrap();
    assert!(compared.status.success(), "{:?}", compared);
    let compared_stdout = String::from_utf8(compared.stdout).unwrap();
    assert!(compared_stdout.contains("\"operation\":\"dose-compare\""));
    assert!(compared_stdout.contains("\"failures\":0"));
}

#[test]
fn dose_validate_does_not_touch_the_output_and_leaves_doses_null() {
    let directory = tempfile::tempdir().unwrap();
    let destination = directory.path().join("keep.dose.json");
    fs::write(&destination, "preserve dose").unwrap();
    let spectrum = format!(
        "{}/data/advanced/dose/spectra/monoenergetic_proton.toml",
        env!("CARGO_MANIFEST_DIR")
    );
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "dose",
            "compute",
            "--validate",
            "--spectrum",
            &spectrum,
            "--material",
            "water",
            "--output",
            destination.to_str().unwrap(),
            "--output-format",
            "json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    assert_eq!(fs::read_to_string(&destination).unwrap(), "preserve dose");
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("\"absorbed_dose_rate_gy_per_day\":null"));
    assert!(stdout.contains("\"assurance\":\"reference-checked\""));
}

#[test]
fn dose_user_table_stays_user_table_and_a_tampered_builtin_exits_4() {
    let spectrum =
        format!("{}/data/advanced/dose/spectra/flat_bin_proton.toml", env!("CARGO_MANIFEST_DIR"));
    let table = format!("{}/data/advanced/dose/pstar_proton_water.txt", env!("CARGO_MANIFEST_DIR"));
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "dose",
            "compute",
            "--spectrum",
            &spectrum,
            "--material",
            "water",
            "--table",
            &table,
            "--output-format",
            "json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("\"assurance\":\"user-table\""));
    assert!(stdout.contains(
        "\"table_sha256\":\"c83562d5717483959f5430852a2e2b74c512c107c5bd77bad658cbb2435036bd\""
    ));

    let directory = tempfile::tempdir().unwrap();
    let source = format!("{}/data/advanced/dose", env!("CARGO_MANIFEST_DIR"));
    fs::copy(format!("{source}/tables.lock.toml"), directory.path().join("tables.lock.toml"))
        .unwrap();
    let tampered = directory.path().join("pstar_proton_water.txt");
    let mut bytes = fs::read(format!("{source}/pstar_proton_water.txt")).unwrap();
    let last = bytes.len() - 1;
    bytes[last] = if bytes[last] == b'0' { b'1' } else { b'0' };
    fs::write(&tampered, bytes).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .env("GUMOL_DOSE_DIR", directory.path())
        .args([
            "dose",
            "compute",
            "--validate",
            "--spectrum",
            &spectrum,
            "--material",
            "water",
            "--output-format",
            "json",
        ])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(4), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("\"phase\":\"execution\""));
    assert!(stdout.contains("sha256"));

    let compared = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .env("GUMOL_DOSE_DIR", directory.path())
        .args(["dose", "compare", "--validate", "--output-format", "json"])
        .output()
        .unwrap();
    assert_eq!(compared.status.code(), Some(4), "{:?}", compared);
}

#[test]
fn dose_exploratory_matches_the_legacy_preset() {
    let expected = gumol_sim::radiation::mars_surface().estimated_dose_rate_gy_per_day();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "dose",
            "compute",
            "--estimator",
            "exploratory",
            "--preset",
            "mars_surface",
            "--output-format",
            "json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("\"assurance\":\"exploratory\""));
    assert!(stdout.contains("\"equivalent_dose_rate_sv_per_day\":null"));
    let got = json_f64(&stdout, "absorbed_dose_rate_gy_per_day");
    assert!(got.is_finite() && got >= 0.0);
    assert!((got - expected).abs() <= 1e-12 * expected.abs().max(1.0));
}

#[test]
fn simulation_dosimetry_is_added_beside_the_exploratory_radiation_line() {
    let directory = tempfile::tempdir().unwrap();
    let input = directory.path().join("both.toml");
    let helium = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let spectrum = format!(
        "{}/data/advanced/dose/spectra/monoenergetic_proton.toml",
        env!("CARGO_MANIFEST_DIR")
    );
    fs::write(
        &input,
        format!(
            r#"[input]
version = 1
[[systems]]
file = "{helium}"
cell = 10
velocities = {{init = "300 K"}}
[systems.potentials.pairs]
He-He = {{type = "lj", sigma = "2 A", epsilon = "0.2 kJ/mol", cutoff = {{shifted = "4.5 A"}}}}
[[simulations]]
nsteps = 0
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
integrator = {{type = "Verlet"}}
[radiation]
enabled = true
environment = "mars_surface"
sample_events = 0
[dosimetry]
spectrum = "{spectrum}"
material = "water"
"#
        ),
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--steps", "0", "--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(stdout.contains("\"dosimetry\":{"));
    assert!(stdout.contains("\"assurance\":\"reference-checked\""));
    assert!(!stdout.contains("\"family\""));
    assert!(stderr.contains("dose_rate_gy_per_day:"));
    assert!(stderr.contains("dosimetry assurance=reference-checked"));
}

fn json_f64(text: &str, key: &str) -> f64 {
    let pattern = format!("\"{key}\":");
    let rest = text.split(&pattern).nth(1).unwrap_or_else(|| panic!("missing {key}"));
    rest.split([',', '}']).next().unwrap().parse().unwrap()
}

#[test]
fn gpu_requirement_cannot_be_confused_with_input_validation() {
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--require-gpu", "--validate", &fixture()])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
}

fn carbon_line() -> String {
    let mut text = String::new();
    for serial in 1..=8 {
        let x = (serial - 1) as f64;
        text.push_str(&format!(
            "ATOM  {serial:5} {name:<4} {residue:<3} A{sequence:4}    {x:8.3}{y:8.3}{z:8.3}  1.00 40.00           {element:>2}\n",
            name = "CA",
            residue = "GLY",
            sequence = 1,
            y = 0.0,
            z = 0.0,
            element = "C",
        ));
    }
    text.push_str("END\n");
    text
}

fn pdb_xyz(line: &str) -> (f64, f64, f64) {
    (
        line[30..38].trim().parse().unwrap(),
        line[38..46].trim().parse().unwrap(),
        line[46..54].trim().parse().unwrap(),
    )
}

#[test]
fn ionize_validate_does_not_touch_outputs_and_leaves_counts_null() {
    let directory = tempfile::tempdir().unwrap();
    let pdb = directory.path().join("protein.pdb");
    fs::write(&pdb, carbon_line()).unwrap();
    let report = directory.path().join("protein.ionization.json");
    let view = directory.path().join("protein.view.pdb");
    fs::write(&report, "preserve report").unwrap();
    fs::write(&view, "preserve view").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "ionize",
            "--validate",
            "--output-format",
            "json",
            "--structure",
        ])
        .arg(&pdb)
        .args([
            "--particle",
            "proton",
            "--energy-mev",
            "10",
            "--seed",
            "7",
            "--report",
        ])
        .arg(&report)
        .arg("--view")
        .arg(&view)
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"family\":\"advanced-radiation\""));
    assert!(stdout.contains("\"operation\":\"ionize\""));
    assert!(stdout.contains("\"direct\":null"));
    assert!(stdout.contains("\"indirect\":null"));
    assert!(stdout.contains("\"dose_assurance\":null"));
    assert_eq!(fs::read_to_string(&report).unwrap(), "preserve report");
    assert_eq!(fs::read_to_string(&view).unwrap(), "preserve view");
}

#[test]
fn ionize_writes_a_view_track_and_repeatable_hits() {
    let directory = tempfile::tempdir().unwrap();
    let pdb = directory.path().join("protein.pdb");
    fs::write(&pdb, carbon_line()).unwrap();
    let report = directory.path().join("protein.ionization.json");
    let view = directory.path().join("protein.view.pdb");
    let track = directory.path().join("protein.track.json");
    let charged = directory.path().join("protein.charged.pdb");
    let run = |report: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .args([
                "ionize",
                "--output-format",
                "json",
                "--deterministic",
                "--structure",
            ])
            .arg(&pdb)
            .args(["--particle", "proton", "--energy-mev", "0.1", "--report"])
            .arg(report)
            .arg("--view")
            .arg(&view)
            .arg("--track")
            .arg(&track)
            .arg("--apply-charges")
            .arg("--charged-pdb")
            .arg(&charged)
            .output()
            .unwrap()
    };
    let first = run(&report);
    assert!(first.status.success(), "{:?}", first);
    let stdout = String::from_utf8(first.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"rng\":\"deterministic-round\""));
    assert!(stdout.contains("\"direct\":{"));
    let again_path = directory.path().join("again.ionization.json");
    let second = run(&again_path);
    assert!(second.status.success(), "{:?}", second);
    let left = fs::read_to_string(&report).unwrap();
    let right = fs::read_to_string(&again_path).unwrap();
    let hits = |text: &str| -> String {
        text.split("\"hits\":")
            .nth(1)
            .unwrap()
            .split(",\"charge_deltas\"")
            .next()
            .unwrap()
            .to_string()
    };
    assert_eq!(hits(&left), hits(&right));
    let track_text = fs::read_to_string(&track).unwrap();
    assert!(track_text.contains("\"segments\""));
    assert!(track_text.contains("\"deposited_ev\""));

    let validated = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["pdb", "validate", "--output-format", "json"])
        .arg(&pdb)
        .output()
        .unwrap();
    assert!(validated.status.success(), "{:?}", validated);
    let input_summary = String::from_utf8(validated.stdout).unwrap();
    let view_check = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["pdb", "validate", "--output-format", "json"])
        .arg(&view)
        .output()
        .unwrap();
    assert!(view_check.status.success(), "{:?}", view_check);
    let view_summary = String::from_utf8(view_check.stdout).unwrap();
    assert!(input_summary.contains("\"residues\":1"), "{input_summary}");
    assert!(view_summary.contains("\"residues\":1"), "{view_summary}");
    for line in fs::read_to_string(&view).unwrap().lines() {
        if line.starts_with("ATOM") {
            let factor: f64 = line[60..66].trim().parse().unwrap();
            let code = factor.round() as i32;
            assert!(matches!(code, 0..=3), "{line}");
            assert!((factor - f64::from(code)).abs() < 1e-6);
        }
    }
    let charged_text = fs::read_to_string(&charged).unwrap();
    let view_text = fs::read_to_string(&view).unwrap();
    assert!(charged_text.contains("40.00"));
    assert!(!view_text.contains("40.00"));
    let input_coords: Vec<_> = carbon_line()
        .lines()
        .filter(|line| line.starts_with("ATOM"))
        .map(pdb_xyz)
        .collect();
    let charged_coords: Vec<_> = charged_text
        .lines()
        .filter(|line| line.starts_with("ATOM"))
        .map(pdb_xyz)
        .collect();
    assert_eq!(input_coords.len(), charged_coords.len());
    for (left, right) in input_coords.iter().zip(charged_coords.iter()) {
        assert!((left.0 - right.0).abs() < 1e-3);
        assert!((left.1 - right.1).abs() < 1e-3);
        assert!((left.2 - right.2).abs() < 1e-3);
    }
}

#[test]
fn ionize_rejects_malformed_dose_json_without_writing_report() {
    let directory = tempfile::tempdir().unwrap();
    let pdb = directory.path().join("protein.pdb");
    let dose = directory.path().join("dose.json");
    let report = directory.path().join("report.json");
    fs::write(&pdb, carbon_line()).unwrap();
    fs::write(
        &dose,
        r#"{"assurance":"user-table","absorbed_dose_rate_gy_per_day":1} trailing"#,
    )
    .unwrap();
    fs::write(&report, "preserve").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "ionize",
            "--output-format",
            "json",
            "--deterministic",
            "--structure",
        ])
        .arg(&pdb)
        .args(["--particle", "proton", "--energy-mev", "0.1", "--dose"])
        .arg(&dose)
        .arg("--report")
        .arg(&report)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3));
    let json: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(json["status"], "error");
    assert_eq!(json["phase"], "input");
    assert_eq!(fs::read_to_string(report).unwrap(), "preserve");
}

#[test]
fn ionize_rejects_a_missing_structure_a_zero_direction_and_a_negative_energy() {
    let directory = tempfile::tempdir().unwrap();
    let missing = directory.path().join("missing.pdb");
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "ionize",
            "--output-format",
            "json",
            "--deterministic",
            "--structure",
        ])
        .arg(&missing)
        .args(["--particle", "proton", "--energy-mev", "10"])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.contains("\"exit_code\":3"));

    let pdb = directory.path().join("protein.pdb");
    fs::write(&pdb, carbon_line()).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "ionize",
            "--output-format",
            "json",
            "--deterministic",
            "--structure",
        ])
        .arg(&pdb)
        .args([
            "--particle",
            "proton",
            "--energy-mev",
            "10",
            "--direction",
            "0,0,0",
        ])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3), "{:?}", output);

    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "ionize",
            "--output-format",
            "json",
            "--deterministic",
            "--structure",
        ])
        .arg(&pdb)
        .args(["--particle", "proton", "--energy-mev", "-1"])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(4), "{:?}", output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("\"phase\":\"execution\""));
}

#[test]
fn ionization_block_writes_before_dynamics_and_validate_writes_nothing() {
    let directory = tempfile::tempdir().unwrap();
    let pdb = directory.path().join("protein.pdb");
    fs::write(&pdb, carbon_line()).unwrap();
    let report = directory.path().join("run.ionization.json");
    let input = directory.path().join("run.toml");
    let body = format!(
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
integrator = {{type = "Verlet"}}
[ionization]
structure_from_system = true
particle = "proton"
energy_mev = 10
deterministic = true
report = "{}"
"#,
        pdb.display(),
        report.display()
    );
    fs::write(&input, &body).unwrap();
    fs::write(&report, "preserve report").unwrap();
    let validated = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--validate", "--output-format", "json"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(validated.status.success(), "{:?}", validated);
    let stdout = String::from_utf8(validated.stdout).unwrap();
    assert!(stdout.contains("\"schema_version\":3"));
    assert!(!stdout.contains("\"operation\":\"ionize\""));
    assert_eq!(fs::read_to_string(&report).unwrap(), "preserve report");

    let ran = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--steps", "0", "--output-format", "json", "--no-radiation"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(ran.status.success(), "{:?}", ran);
    let stdout = String::from_utf8(ran.stdout).unwrap();
    assert!(stdout.contains("\"operation\":\"run\""));
    assert!(!stdout.contains("\"family\""));
    let written = fs::read_to_string(&report).unwrap();
    assert!(written.contains("\"operation\":\"ionize\""));
    assert!(written.contains("\"hits\""));

    let plain = directory.path().join("plain.toml");
    fs::write(
        &plain,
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
integrator = {{type = "Verlet"}}
"#,
            pdb.display()
        ),
    )
    .unwrap();
    let plain_report = directory.path().join("absent.ionization.json");
    let plain_run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args(["--steps", "0", "--output-format", "json", "--no-radiation"])
        .arg(&plain)
        .output()
        .unwrap();
    assert!(plain_run.status.success(), "{:?}", plain_run);
    assert!(!plain_report.exists());
    let stdout = String::from_utf8(plain_run.stdout).unwrap();
    assert!(stdout.contains("\"operation\":\"run\""));
    assert!(!stdout.contains("ionization"));
}

#[cfg(unix)]
#[test]
fn viewer_handoff_selects_output_and_validates_before_screenshot() {
    use std::os::unix::fs::PermissionsExt;
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let input = dir.path().join("input.toml");
    fs::write(&input, format!(r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 1
outputs = [{{type = "trajectory", file = "one.xyz", frequency = 1}}, {{type = "PDB", file = "two.pdb", frequency = 1}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#)).unwrap();
    let viewer = dir.path().join("gumol-viz");
    fs::write(
        &viewer,
        r##"#!/usr/bin/python3
import json, os, sys
args = sys.argv[1:]
with open(os.environ['VIZ_LOG'], 'a') as f: f.write(json.dumps(args) + '\n')
assert os.path.isabs(args[-1]) and os.path.getsize(args[-1]) > 0
result = dict(schema_version=1, status='ok', atoms=2, frames=1, needs_topology=False)
if '--screenshot' in args:
    image = args[args.index('--screenshot') + 1]
    open(image, 'wb').write(b'png')
    result['screenshot'] = image
print(json.dumps(result))
"##,
    )
    .unwrap();
    fs::set_permissions(&viewer, fs::Permissions::from_mode(0o755)).unwrap();
    let log = dir.path().join("viewer.log");
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .current_dir(dir.path())
            .env("VIZ_LOG", &log)
            .env("PATH", dir.path())
            .args(["--view", "--output-format", "json"])
            .args(extra)
            .arg(&input)
            .output()
            .unwrap()
    };
    let ambiguous = run(&[]);
    assert_eq!(ambiguous.status.code(), Some(3));
    assert!(!dir.path().join("one.xyz").exists());
    assert!(String::from_utf8_lossy(&ambiguous.stdout).contains("multiple trajectory"));
    let result = run(&[
        "--view-output",
        "./one.xyz",
        "--view-screenshot",
        "picture.png",
    ]);
    assert!(result.status.success(), "{:?}", result);
    let json: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(json["status"], "ok");
    let calls: Vec<Vec<String>> = fs::read_to_string(&log)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(calls.len(), 2);
    assert_eq!(&calls[0][..4], ["--validate", "--quiet", "--output-format", "json"]);
    assert_eq!(calls[0].last().unwrap(), &dir.path().join("one.xyz").to_string_lossy());
    assert_eq!(&calls[1][..4], ["--screenshot", "picture.png", "--output-format", "json"]);
    assert!(dir.path().join("picture.png").exists());
    let interactive = run(&[
        "--view-output",
        "two.pdb",
        "--view-play",
        "--view-topology",
        "topology.pdb",
    ]);
    assert!(interactive.status.success(), "{:?}", interactive);
    let started = std::time::Instant::now();
    let calls = loop {
        let calls: Vec<Vec<String>> = fs::read_to_string(&log)
            .unwrap()
            .lines()
            .map(|line| serde_json::from_str(line).unwrap())
            .collect();
        if calls.len() == 4 {
            break calls;
        }
        assert!(started.elapsed() < std::time::Duration::from_secs(3));
        std::thread::sleep(std::time::Duration::from_millis(10));
    };
    assert!(calls[2].windows(2).any(|args| args == ["--topology", "topology.pdb"]));
    assert_eq!(&calls[3][..3], ["--play", "--topology", "topology.pdb"]);
    assert_eq!(calls[3].last().unwrap(), &dir.path().join("two.pdb").to_string_lossy());
}

#[cfg(unix)]
#[test]
fn viewer_handoff_reports_discovery_and_invalid_json() {
    use std::os::unix::fs::PermissionsExt;
    let dir = tempfile::tempdir().unwrap();
    let structure = format!("{}/tests/data/md-helium/helium.xyz", env!("CARGO_MANIFEST_DIR"));
    let input = dir.path().join("input.toml");
    fs::write(
        &input,
        format!(
            r#"[input]
version = 1
[[systems]]
file = "{structure}"
cell = 30
[[simulations]]
nsteps = 1
outputs = [{{type = "trajectory", file = "out.xyz", frequency = 1}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
"#
        ),
    )
    .unwrap();
    let viewer = dir.path().join("viewer");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .current_dir(dir.path())
            .args(["--view", "--output-format", "json", "--viz-executable"])
            .arg(&viewer)
            .arg(&input)
            .output()
            .unwrap()
    };
    let missing = run();
    assert_eq!(missing.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&missing.stdout).contains("cannot find executable"));
    fs::write(&viewer, "#!/bin/sh\nprintf 'not json\\n'\n").unwrap();
    fs::set_permissions(&viewer, fs::Permissions::from_mode(0o755)).unwrap();
    let invalid = run();
    assert_eq!(invalid.status.code(), Some(4));
    let value: serde_json::Value = serde_json::from_slice(&invalid.stdout).unwrap();
    assert!(value["message"].as_str().unwrap().contains("invalid gumol-viz JSON"));
    for response in [
        r#"{"schema_version":2,"status":"ok","atoms":2,"frames":1}"#,
        r#"{"schema_version":1,"status":"error","message":"bad"}"#,
        r#"{"schema_version":1,"status":"ok","atoms":0,"frames":1}"#,
        r#"{"schema_version":1,"status":"ok","atoms":2,"frames":1,"needs_topology":true}"#,
    ] {
        fs::write(&viewer, format!("#!/bin/sh\nprintf '%s\\n' '{response}'\n")).unwrap();
        let failure = run();
        assert_eq!(failure.status.code(), Some(4), "{:?}", failure);
        let value: serde_json::Value = serde_json::from_slice(&failure.stdout).unwrap();
        assert_eq!(value["phase"], "viewer");
    }
    fs::write(&viewer, "#!/bin/sh\nexec /usr/bin/sleep 3\n").unwrap();
    let timed = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(dir.path())
        .args([
            "--view",
            "--view-timeout",
            "1",
            "--output-format",
            "json",
            "--viz-executable",
        ])
        .arg(&viewer)
        .arg(&input)
        .output()
        .unwrap();
    assert_eq!(timed.status.code(), Some(4));
    assert!(String::from_utf8_lossy(&timed.stdout).contains("timed out"));
}

fn larger_variable_smoke_input(dir: &std::path::Path, steps: u64) -> std::path::PathBuf {
    let atoms = 130usize;
    let float_lines = |values: &[f64]| {
        values
            .chunks(5)
            .map(|chunk| {
                chunk.iter().map(|value| format!("{value:16.8E}")).collect::<String>() + "\n"
            })
            .collect::<String>()
    };
    let integer_lines = |values: &[i64]| {
        values
            .chunks(10)
            .map(|chunk| chunk.iter().map(|value| format!("{value:8}")).collect::<String>() + "\n")
            .collect::<String>()
    };
    let masses: Vec<f64> = (0..atoms).map(|i| if i % 2 == 0 { 12.0 } else { 1.0 }).collect();
    let mut bonds = Vec::new();
    for i in (0..atoms).step_by(2) {
        bonds.extend([3 * i as i64, 3 * (i as i64 + 1), 1]);
    }
    let labels = (0..atoms)
        .collect::<Vec<_>>()
        .chunks(20)
        .map(|chunk| "CT  ".repeat(chunk.len()) + "\n")
        .collect::<String>();
    let topology = format!(
        "%FLAG TITLE\n%FORMAT(20a4)\nsmok\n\
         %FLAG CHARGE\n%FORMAT(5E16.8)\n{}\
         %FLAG MASS\n%FORMAT(5E16.8)\n{}\
         %FLAG ATOM_TYPE_INDEX\n%FORMAT(10I8)\n{}\
         %FLAG NONBONDED_PARM_INDEX\n%FORMAT(10I8)\n{}\
         %FLAG BOND_FORCE_CONSTANT\n%FORMAT(5E16.8)\n{}\
         %FLAG BOND_EQUIL_VALUE\n%FORMAT(5E16.8)\n{}\
         %FLAG BONDS_WITHOUT_HYDROGEN\n%FORMAT(10I8)\n{}\
         %FLAG LENNARD_JONES_ACOEF\n%FORMAT(5E16.8)\n{}\
         %FLAG LENNARD_JONES_BCOEF\n%FORMAT(5E16.8)\n{}\
         %FLAG AMBER_ATOM_TYPE\n%FORMAT(20a4)\n{}",
        float_lines(&vec![0.0; atoms]),
        float_lines(&masses),
        integer_lines(&vec![1; atoms]),
        integer_lines(&[1]),
        float_lines(&[100.0]),
        float_lines(&[1.0]),
        integer_lines(&bonds),
        float_lines(&[0.0]),
        float_lines(&[0.0]),
        labels,
    );
    fs::write(dir.join("large.prmtop"), topology).unwrap();
    let mut coordinates = format!("larger synthetic dimer smoke\n{atoms}\n");
    for i in 0..atoms / 2 {
        let x = 7.0 + 4.0 * (i % 5) as f64;
        let y = 7.0 + 4.0 * ((i / 5) % 5) as f64;
        let z = 7.0 + 4.0 * (i / 25) as f64;
        coordinates.push_str(&format!("{x} {y} {z} {} {y} {z}\n", x + 1.0));
    }
    coordinates.push_str("40 40 40 90 90 90\n");
    fs::write(dir.join("large.inpcrd"), coordinates).unwrap();
    let input = dir.join("large.toml");
    fs::write(
        &input,
        format!(
            r#"[input]
version = 1
[[systems]]
amber_prmtop = 'large.prmtop'
amber_inpcrd = 'large.inpcrd'
amber_cutoff = '8 A'
velocities = {{init = '300 K', seed = 11}}
[[simulations]]
nsteps = {steps}
outputs = [{{type = 'Trajectory', file = 'large.trr', frequency = 1}}]
[simulations.propagator]
type = 'MolecularDynamics'
timestep = '0.1 fs'
integrator = {{type = 'VelocityVerlet', constraints = 'hydrogen-bonds'}}
thermostat = {{type = 'CSVR', temperature = '300 K', timestep = 100, seed = 17}}
"#
        ),
    )
    .unwrap();
    input
}

#[test]
fn larger_variable_smoke_capture_is_versioned_and_exports_verified_cells() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let input = larger_variable_smoke_input(dir.path(), 2);
    let attempt = dir.path().join("large-attempt");
    let run = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "isolated-run",
            "--capture-final",
            "--experimental-variable-cell-large-smoke",
            "--run-id",
            "large",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{} {}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    let record_bytes = fs::read(attempt.join("record.json")).unwrap();
    let record: serde_json::Value = serde_json::from_slice(&record_bytes).unwrap();
    assert_eq!(record["schema_version"], 4);
    assert_eq!(record["experimental_variable_cell"]["version"], 2);
    assert_eq!(record["experimental_variable_cell"]["max_atoms"], 40_000);
    assert_eq!(record["capture"]["version"], 6);
    assert_eq!(record["outputs"][0]["segment"]["cell_trace"], "capture-per-frame-binary64-v1");
    let source_hash = format!("{:x}", Sha256::digest(&record_bytes));
    let verified = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .env("RAYON_NUM_THREADS", "1")
        .args(["verify-diagnostic", "--attempt"])
        .arg(&attempt)
        .arg("--capture")
        .arg(attempt.join("capture.json"))
        .args(["--record-sha256", &source_hash])
        .output()
        .unwrap();
    assert!(verified.status.success(), "{}", String::from_utf8_lossy(&verified.stdout));
    let selection = dir.path().join("large-selections.toml");
    fs::write(&selection, "timestep = '0.1 fs'\nblock = '0.1 fs'\n[[observable]]\nname = 'pair'\nkind = 'distance'\nfirst = 0\nsecond = 1\n").unwrap();
    let analysis = dir.path().join("large-analysis");
    let analyzed = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .env("RAYON_NUM_THREADS", "1")
        .args(["offline-analysis", "--attempt"])
        .arg(&attempt)
        .arg("--selections")
        .arg(&selection)
        .arg("--output")
        .arg(&analysis)
        .args([
            "--record-sha256",
            &source_hash,
            "--accept-stored-coordinates",
        ])
        .output()
        .unwrap();
    assert!(
        analyzed.status.success(),
        "{} {}",
        String::from_utf8_lossy(&analyzed.stdout),
        String::from_utf8_lossy(&analyzed.stderr)
    );
    let analysis_hash =
        format!("{:x}", Sha256::digest(fs::read(analysis.join("record.json")).unwrap()));
    let export = |operation: &str, src: &str, analysis_pin: &str| {
        Command::new(env!("CARGO_BIN_EXE_gumol"))
            .env("RAYON_NUM_THREADS", "1")
            .args(["--output-format", "json", operation, "--analysis"])
            .arg(&analysis)
            .args([
                "--record-sha256",
                src,
                "--analysis-record-sha256",
                analysis_pin,
            ])
            .output()
            .unwrap()
    };
    let result = export("verified-large-variable-cell-series", &source_hash, &analysis_hash);
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stdout));
    let series: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(series["schema_version"], 3);
    assert_eq!(series["detail"]["version"], 3);
    assert_eq!(
        series["detail"]["source"]["execution_profile"],
        record["experimental_variable_cell"]
    );
    assert_eq!(series["detail"]["frame_count"], 2);
    assert_ne!(
        series["detail"]["frames"][0]["a_angstrom"],
        series["detail"]["frames"][1]["a_angstrom"]
    );
    assert!(!export("verified-variable-cell-series", &source_hash, &analysis_hash)
        .status
        .success());
    assert!(!export("verified-large-variable-cell-series", &"0".repeat(64), &analysis_hash)
        .status
        .success());
    assert!(!export("verified-large-variable-cell-series", &source_hash, &"0".repeat(64))
        .status
        .success());
    let mut changed_profile = record.clone();
    changed_profile["experimental_variable_cell"]["max_atoms"] = serde_json::json!(40_001);
    let changed_profile_bytes = serde_json::to_vec(&changed_profile).unwrap();
    fs::write(attempt.join("record.json"), &changed_profile_bytes).unwrap();
    let changed_profile_pin = format!("{:x}", Sha256::digest(&changed_profile_bytes));
    let bad_profile = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .env("RAYON_NUM_THREADS", "1")
        .args(["verify-diagnostic", "--attempt"])
        .arg(&attempt)
        .arg("--capture")
        .arg(attempt.join("capture.json"))
        .args(["--record-sha256", &changed_profile_pin])
        .output()
        .unwrap();
    assert!(!bad_profile.status.success());
    fs::write(attempt.join("record.json"), &record_bytes).unwrap();
    let capture_path = attempt.join("capture.json");
    let original_capture = fs::read(&capture_path).unwrap();
    let mut envelope: serde_json::Value = serde_json::from_slice(&original_capture).unwrap();
    let mut payload: serde_json::Value =
        serde_json::from_str(envelope["payload"].as_str().unwrap()).unwrap();
    let mut bundle: serde_json::Value =
        serde_json::from_str(payload["bundle"].as_str().unwrap()).unwrap();
    bundle["frame_cells_bits"][0][0][0] = serde_json::json!(format!("{:016x}", 100.0f64.to_bits()));
    payload["bundle"] = serde_json::json!(serde_json::to_string(&bundle).unwrap());
    let encoded = serde_json::to_string(&payload).unwrap();
    envelope["sha256"] = serde_json::json!(format!("{:x}", Sha256::digest(encoded.as_bytes())));
    envelope["payload"] = serde_json::json!(encoded);
    let changed_capture = serde_json::to_vec(&envelope).unwrap();
    fs::write(&capture_path, &changed_capture).unwrap();
    let mut changed_record = record.clone();
    changed_record["capture"]["size"] = serde_json::json!(changed_capture.len());
    changed_record["capture"]["sha256"] =
        serde_json::json!(format!("{:x}", Sha256::digest(&changed_capture)));
    let changed_record_bytes = serde_json::to_vec(&changed_record).unwrap();
    fs::write(attempt.join("record.json"), &changed_record_bytes).unwrap();
    let changed_pin = format!("{:x}", Sha256::digest(&changed_record_bytes));
    let checked = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .env("RAYON_NUM_THREADS", "1")
        .args(["verify-diagnostic", "--attempt"])
        .arg(&attempt)
        .arg("--capture")
        .arg(&capture_path)
        .args(["--record-sha256", &changed_pin])
        .output()
        .unwrap();
    assert!(!checked.status.success());
    assert!(String::from_utf8_lossy(&checked.stdout).contains("captured per-frame cell"));
    fs::write(&capture_path, &original_capture).unwrap();
    fs::write(attempt.join("record.json"), &record_bytes).unwrap();
    let source_snapshot = attempt.join("inputs/amber_prmtop.prmtop");
    let original_source = fs::read(&source_snapshot).unwrap();
    let mut changed_source = original_source.clone();
    changed_source.push(b' ');
    fs::write(&source_snapshot, changed_source).unwrap();
    assert!(!export("verified-large-variable-cell-series", &source_hash, &analysis_hash)
        .status
        .success());
    fs::write(&source_snapshot, original_source).unwrap();
    let trajectory = attempt.join("outputs/large.trr");
    let mut bytes = fs::read(&trajectory).unwrap();
    let index = bytes.len() / 2;
    bytes[index] ^= 1;
    fs::write(&trajectory, bytes).unwrap();
    assert!(!export("verified-large-variable-cell-series", &source_hash, &analysis_hash)
        .status
        .success());
}

#[test]
fn larger_variable_smoke_rejects_over_budget_before_validation() {
    let dir = tempfile::tempdir().unwrap();
    let input = larger_variable_smoke_input(dir.path(), 3);
    fs::write(dir.path().join("large.inpcrd"), "oversized\n40000\n").unwrap();
    let attempt = dir.path().join("budget-attempt");
    let output = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .args([
            "--output-format",
            "json",
            "isolated-run",
            "--capture-final",
            "--experimental-variable-cell-large-smoke",
            "--run-id",
            "budget",
            "--attempt-id",
            "1",
            "--attempt",
        ])
        .arg(&attempt)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!output.status.success());
    let record: serde_json::Value =
        serde_json::from_slice(&fs::read(attempt.join("record.json")).unwrap()).unwrap();
    assert_eq!(record["state"], "failed");
    assert!(record["failure"].as_str().unwrap().contains("particle-step budget"));
    assert!(record.get("validation").is_none());
}

#[test]
fn cli_checkpoint_save_and_resume_reproduces_uninterrupted_md_exactly() {
    let dir = tempfile::tempdir().unwrap();
    let helium = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/md-helium");
    let xyz = helium.join("helium.xyz");

    let make_input = |name: &str, out_xyz: &str| {
        let path = dir.path().join(name);
        let text = format!(
            "[input]\nversion = 1\n\n\
             [[systems]]\nfile = {:?}\ncell = 10.0\n\
             velocities = {{init = \"300 K\", seed = 12345}}\n\n\
             [systems.potentials.pairs]\n\
             He-He = {{type = \"lj\", sigma = \"2 A\", epsilon = \"0.2 kJ/mol\", cutoff = \"4.5 A\"}}\n\n\
             [[simulations]]\nnsteps = 10\n\
             outputs = [{{type = \"Trajectory\", file = {:?}, frequency = 10}}]\n\n\
             [simulations.propagator]\ntype = \"MolecularDynamics\"\ntimestep = \"1 fs\"\n\
             integrator = {{type = \"VelocityVerlet\"}}\n\
             thermostat = {{type = \"CSVR\", temperature = \"300 K\", timestep = 100, seed = 67890}}\n",
            xyz, out_xyz
        );
        fs::write(&path, text).unwrap();
        path
    };

    let direct_dir = dir.path().join("direct");
    let split_dir = dir.path().join("split");
    fs::create_dir_all(&direct_dir).unwrap();
    fs::create_dir_all(&split_dir).unwrap();

    let input = make_input("helium_ckpt.toml", "out.xyz");
    let ckpt_mid = split_dir.join("mid.gckpt.json");
    let ckpt_direct = direct_dir.join("final.gckpt.json");
    let ckpt_split = split_dir.join("final.gckpt.json");

    // Uninterrupted 10-step run (pinned to 1 thread for bit-exact CPU pair summation).
    let direct = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&direct_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "10",
            "--save-checkpoint",
        ])
        .arg(&ckpt_direct)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        direct.status.success(),
        "direct run failed: {} / {}",
        String::from_utf8_lossy(&direct.stdout),
        String::from_utf8_lossy(&direct.stderr)
    );

    // Split 5 + 5 run using --save-checkpoint and --resume-checkpoint in fresh processes.
    let seg1 = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&split_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "5",
            "--save-checkpoint",
        ])
        .arg(&ckpt_mid)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        seg1.status.success(),
        "segment 1 failed: {} / {}",
        String::from_utf8_lossy(&seg1.stdout),
        String::from_utf8_lossy(&seg1.stderr)
    );

    let seg2 = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&split_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "5",
            "--resume-checkpoint",
        ])
        .arg(&ckpt_mid)
        .arg("--save-checkpoint")
        .arg(&ckpt_split)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        seg2.status.success(),
        "segment 2 failed: {} / {}",
        String::from_utf8_lossy(&seg2.stdout),
        String::from_utf8_lossy(&seg2.stderr)
    );

    // Terminal checkpoints and saved step-10 trajectories must match byte for byte.
    assert_eq!(fs::read(&ckpt_direct).unwrap(), fs::read(&ckpt_split).unwrap());
    assert_eq!(
        fs::read(direct_dir.join("out.xyz")).unwrap(),
        fs::read(split_dir.join("out.xyz")).unwrap()
    );

    // Tampering with checkpoint bytes must be rejected cleanly with JSON status error.
    let mut bad = fs::read(&ckpt_mid).unwrap();
    let idx = bad.len() / 2;
    bad[idx] ^= 0x01;
    let bad_path = split_dir.join("tampered.gckpt.json");
    fs::write(&bad_path, bad).unwrap();
    let rejected = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&split_dir)
        .args([
            "--output-format",
            "json",
            "--steps",
            "1",
            "--resume-checkpoint",
        ])
        .arg(&bad_path)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!rejected.status.success());
    let err_json: serde_json::Value = serde_json::from_slice(&rejected.stdout).unwrap();
    assert_eq!(err_json["status"], "error");
    assert_eq!(err_json["phase"], "checkpoint");
}

#[test]
fn cli_constrained_nvt_checkpoint_save_and_resume_is_byte_exact() {
    let dir = tempfile::tempdir().unwrap();
    let water = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/md-water");
    let pdb = water.join("small.pdb");
    let pot = water.join("wolf.toml");

    let input = dir.path().join("water_constrained.toml");
    let text = format!(
        "[input]\nversion = 1\n\n\
         [[systems]]\nfile = {:?}\npotentials = {:?}\n\
         velocities = {{init = \"300 K\", seed = 4242}}\n\n\
         [[simulations]]\nnsteps = 6\n\
         outputs = [{{type = \"Trajectory\", file = \"out.xyz\", frequency = 6}}]\n\n\
         [simulations.propagator]\ntype = \"MolecularDynamics\"\ntimestep = \"2 fs\"\n\
         integrator = {{type = \"VelocityVerlet\", constraints = \"hydrogen-bonds\"}}\n\
         thermostat = {{type = \"CSVR\", temperature = \"300 K\", timestep = 50, seed = 9001}}\n",
        pdb, pot
    );
    fs::write(&input, text).unwrap();

    let direct_dir = dir.path().join("direct");
    let split_dir = dir.path().join("split");
    fs::create_dir_all(&direct_dir).unwrap();
    fs::create_dir_all(&split_dir).unwrap();
    let ckpt_direct = direct_dir.join("final.gckpt.json");
    let ckpt_mid = split_dir.join("mid.gckpt.json");
    let ckpt_split = split_dir.join("final.gckpt.json");

    let direct = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&direct_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "6",
            "--save-checkpoint",
        ])
        .arg(&ckpt_direct)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        direct.status.success(),
        "direct constrained run failed: {} / {}",
        String::from_utf8_lossy(&direct.stdout),
        String::from_utf8_lossy(&direct.stderr)
    );

    let seg1 = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&split_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "3",
            "--save-checkpoint",
        ])
        .arg(&ckpt_mid)
        .arg(&input)
        .output()
        .unwrap();
    assert!(seg1.status.success());

    let seg2 = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&split_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "3",
            "--resume-checkpoint",
        ])
        .arg(&ckpt_mid)
        .arg("--save-checkpoint")
        .arg(&ckpt_split)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        seg2.status.success(),
        "resumed constrained run failed: {} / {}",
        String::from_utf8_lossy(&seg2.stdout),
        String::from_utf8_lossy(&seg2.stderr)
    );

    assert_eq!(fs::read(&ckpt_direct).unwrap(), fs::read(&ckpt_split).unwrap());
    assert_eq!(
        fs::read(direct_dir.join("out.xyz")).unwrap(),
        fs::read(split_dir.join("out.xyz")).unwrap()
    );
}

#[test]
fn cli_binary_gckpt_checkpoint_is_compact_bit_exact_and_rejects_corruption() {
    let dir = tempfile::tempdir().unwrap();
    let water = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/md-water");
    let pdb = water.join("small.pdb");
    let pot = water.join("wolf.toml");

    let input = dir.path().join("water_binary.toml");
    let text = format!(
        "[input]\nversion = 1\n\n\
         [[systems]]\nfile = {:?}\npotentials = {:?}\n\
         velocities = {{init = \"300 K\", seed = 4242}}\n\n\
         [[simulations]]\nnsteps = 6\n\
         outputs = [{{type = \"Trajectory\", file = \"out.xyz\", frequency = 6}}]\n\n\
         [simulations.propagator]\ntype = \"MolecularDynamics\"\ntimestep = \"2 fs\"\n\
         integrator = {{type = \"VelocityVerlet\", constraints = \"hydrogen-bonds\"}}\n\
         thermostat = {{type = \"CSVR\", temperature = \"300 K\", timestep = 50, seed = 9001}}\n",
        pdb, pot
    );
    fs::write(&input, text).unwrap();

    let json_dir = dir.path().join("json");
    let bin_dir = dir.path().join("bin");
    fs::create_dir_all(&json_dir).unwrap();
    fs::create_dir_all(&bin_dir).unwrap();
    let json_final = json_dir.join("final.gckpt.json");
    let bin_mid = bin_dir.join("mid.gckpt");
    let bin_final = bin_dir.join("final.gckpt");

    let direct = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&json_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "6",
            "--save-checkpoint",
        ])
        .arg(&json_final)
        .arg(&input)
        .output()
        .unwrap();
    assert!(direct.status.success());

    let seg1 = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&bin_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "3",
            "--save-checkpoint",
        ])
        .arg(&bin_mid)
        .arg(&input)
        .output()
        .unwrap();
    assert!(seg1.status.success());

    let seg2 = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&bin_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "3",
            "--resume-checkpoint",
        ])
        .arg(&bin_mid)
        .arg("--save-checkpoint")
        .arg(&bin_final)
        .arg(&input)
        .output()
        .unwrap();
    assert!(seg2.status.success());

    // Binary .gckpt must be significantly smaller than JSON envelope and reproduce exact trajectory.
    let bin_bytes = fs::read(&bin_final).unwrap();
    let json_bytes = fs::read(&json_final).unwrap();
    assert!(bin_bytes.starts_with(b"GCKPT01\0"));
    assert!(
        bin_bytes.len() * 2 < json_bytes.len(),
        "expected binary checkpoint ({} B) < half of JSON ({} B)",
        bin_bytes.len(),
        json_bytes.len()
    );
    assert_eq!(
        fs::read(json_dir.join("out.xyz")).unwrap(),
        fs::read(bin_dir.join("out.xyz")).unwrap()
    );

    // Flipping a byte in the binary payload must be rejected cleanly with phase="checkpoint".
    let mut bad = fs::read(&bin_mid).unwrap();
    let idx = bad.len() / 2;
    bad[idx] ^= 0x80;
    let bad_path = bin_dir.join("corrupt.gckpt");
    fs::write(&bad_path, bad).unwrap();
    let rejected = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&bin_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "1",
            "--resume-checkpoint",
        ])
        .arg(&bad_path)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!rejected.status.success());
    let err_json: serde_json::Value = serde_json::from_slice(&rejected.stdout).unwrap();
    assert_eq!(err_json["status"], "error");
    assert_eq!(err_json["phase"], "checkpoint");
}

#[test]
fn cli_constrained_crescale_npt_binary_checkpoint_is_bit_exact() {
    let dir = tempfile::tempdir().unwrap();
    let water = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/md-water");
    let pdb = water.join("big.pdb");
    let pot = water.join("wolf.toml");

    let input = dir.path().join("water_crescale.toml");
    let text = format!(
        "[input]\nversion = 1\n\n\
         [[systems]]\nfile = {:?}\npotentials = {:?}\ncell = 32.0\n\
         velocities = {{init = \"300 K\", seed = 4242}}\n\n\
         [[simulations]]\nnsteps = 6\n\
         outputs = [{{type = \"Trajectory\", file = \"out.xyz\", frequency = 6}}, \
                    {{type = \"Cell\", file = \"cell.dat\", frequency = 6}}]\n\n\
         [simulations.propagator]\ntype = \"MolecularDynamics\"\ntimestep = \"2 fs\"\n\
         integrator = {{type = \"CRescale\", pressure = \"1 bar\", temperature = \"300 K\", \
                       timestep = 50, coupling = \"isotropic\", constraints = \"hydrogen-bonds\", \
                       seed = 7777}}\n\
         thermostat = {{type = \"CSVR\", temperature = \"300 K\", timestep = 50, seed = 9001}}\n",
        pdb, pot
    );
    fs::write(&input, text).unwrap();

    let direct_dir = dir.path().join("direct");
    let split_dir = dir.path().join("split");
    fs::create_dir_all(&direct_dir).unwrap();
    fs::create_dir_all(&split_dir).unwrap();
    let ckpt_direct = direct_dir.join("final.gckpt");
    let ckpt_mid = split_dir.join("mid.gckpt");
    let ckpt_split = split_dir.join("final.gckpt");

    let direct = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&direct_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "6",
            "--save-checkpoint",
        ])
        .arg(&ckpt_direct)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        direct.status.success(),
        "direct C-rescale NPT failed: {} / {}",
        String::from_utf8_lossy(&direct.stdout),
        String::from_utf8_lossy(&direct.stderr)
    );

    let seg1 = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&split_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "3",
            "--save-checkpoint",
        ])
        .arg(&ckpt_mid)
        .arg(&input)
        .output()
        .unwrap();
    assert!(seg1.status.success());

    let seg2 = Command::new(env!("CARGO_BIN_EXE_gumol"))
        .current_dir(&split_dir)
        .env("RAYON_NUM_THREADS", "1")
        .args([
            "--output-format",
            "json",
            "--steps",
            "3",
            "--resume-checkpoint",
        ])
        .arg(&ckpt_mid)
        .arg("--save-checkpoint")
        .arg(&ckpt_split)
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        seg2.status.success(),
        "resumed C-rescale NPT failed: {} / {}",
        String::from_utf8_lossy(&seg2.stdout),
        String::from_utf8_lossy(&seg2.stderr)
    );

    assert_eq!(fs::read(&ckpt_direct).unwrap(), fs::read(&ckpt_split).unwrap());
    assert_eq!(
        fs::read(direct_dir.join("out.xyz")).unwrap(),
        fs::read(split_dir.join("out.xyz")).unwrap()
    );
}
