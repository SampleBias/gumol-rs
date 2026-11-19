// Gumol — BSD license
//! Validate one experimental checkpoint and report its segment-boundary metadata.
use gumol_sim::recovery::ExperimentalNptCheckpoint;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 {
        return Err("expected checkpoint path".into());
    }
    let checkpoint = ExperimentalNptCheckpoint::read_file(&args[1])?;
    let bundle: Value = serde_json::from_str(&checkpoint.to_json()?)?;
    let phase_text = bundle["phase"].as_str().ok_or("missing phase")?;
    let phase: Value = serde_json::from_str(phase_text)?;
    let integrator: Value =
        serde_json::from_str(bundle["integrator"].as_str().ok_or("missing integrator")?)?;
    let digest = format!("{:x}", Sha256::digest(phase_text.as_bytes()));
    if integrator["phase_sha256"].as_str() != Some(digest.as_str())
        || integrator["structure_sha256"] != phase["structure_sha256"]
        || bundle["barostat"]["structure_sha256"] != phase["structure_sha256"]
    {
        return Err("checkpoint components do not bind to the same phase and structure".into());
    }
    let read_counter = |value: &Value| -> Result<u64, Box<dyn std::error::Error>> {
        let raw = value.as_str().ok_or("counter is not a string")?;
        let count: u64 = raw.parse()?;
        if count.to_string() != raw {
            return Err("counter is not canonical".into());
        }
        Ok(count)
    };
    let step = read_counter(&phase["phase"]["step"])?;
    let barostat_steps = read_counter(&bundle["barostat"]["steps"])?;
    let bits =
        u64::from_str_radix(phase["phase"]["time_fs_bits"].as_str().ok_or("missing time")?, 16)?;
    let time = f64::from_bits(bits);
    if !time.is_finite() || time < 0.0 {
        return Err("invalid time".into());
    }
    let atoms = phase["phase"]["position_bits"].as_array().ok_or("missing positions")?.len();
    if integrator["acceleration_bits"].as_array().ok_or("missing accelerations")?.len() != atoms {
        return Err("accelerations and positions differ in length".into());
    }
    println!(
        "{}",
        json!({"schema_version":1,"step":step,"time_fs":time,"atoms":atoms,
        "barostat_steps":barostat_steps,"input_sha256":phase["phase"]["input_sha256"],
        "input_bundle_sha256":phase["input_bundle_sha256"],"structure_sha256":phase["structure_sha256"],
        "constraint_targets_sha256":integrator["targets_sha256"],
        "scope":"Checked checkpoint components and metadata; force-field origin and actual trajectory continuity require separate validation."})
    );
    Ok(())
}
