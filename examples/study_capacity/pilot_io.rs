// Gumol — BSD license
use std::{
    fs::File,
    io::{self, Read, Write},
    path::Path,
    time::Instant,
};

use chemfiles::{Frame, Trajectory, UnitCell};
use rand::{Rng, SeedableRng};
use rand_xorshift::XorShiftRng;
use serde::Serialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

use super::{frame_bytes, study_frames, Result, Workload, FRAME_SPACING_PS, TIMESTEP_FS};

#[derive(Serialize)]
pub(super) struct Trial {
    pub construct: String,
    #[serde(rename = "temperature_K")]
    pub temperature_k: f64,
    pub replica: u64,
    #[serde(flatten)]
    pub measurement: Measurement,
}

#[derive(Serialize)]
pub(super) struct Measurement {
    atoms: u64,
    frames_verified: u64,
    phase_space_components_verified: u64,
    trajectory_bytes: u64,
    sha256: String,
    generate_write_sync_seconds: f64,
    backup_copy_hash_sync_seconds: f64,
    restore_copy_hash_sync_seconds: f64,
    restored_hash_and_frame_readback_seconds: f64,
}

fn verify_fixture_frame(frame: &Frame, rng: &mut XorShiftRng) -> Result<()> {
    // Round the expected values once in TRR's native nm and nm/ps units.
    let restored_units = |value: f64| f64::from((value / 10.) as f32) * 10.;
    if frame.cell().lengths() != [restored_units(128.); 3] {
        return Err("restored TRR cell differs from fixture".into());
    }
    let velocities = frame.velocities().ok_or("missing restored velocities")?;
    for (values, scale, offset) in [(frame.positions(), 128., 0.), (velocities, 1., -0.5)] {
        for &value in values.iter().flatten() {
            let original = scale * f64::from(rng.gen::<f32>()) + offset;
            if value.to_bits() != restored_units(original).to_bits() {
                return Err(format!(
                    "restored TRR payload differs from fixture at step {}",
                    frame.step()
                )
                .into());
            }
        }
    }
    Ok(())
}

// Explicit userspace copies exercise reads and writes even on filesystems supporting reflinks.
fn copy_and_hash(source: &Path, destination: &Path) -> Result<(String, f64)> {
    let start = Instant::now();
    let mut from = File::open(source)?;
    let mut to = File::create_new(destination)?;
    let mut hash = Sha256::new();
    let mut buffer = vec![0; 1024 * 1024];
    loop {
        let n = from.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hash.update(&buffer[..n]);
        to.write_all(&buffer[..n])?;
    }
    to.sync_all()?;
    Ok((format!("{:x}", hash.finalize()), start.elapsed().as_secs_f64()))
}

pub(super) fn measure(scratch: &Path, atoms: u64, count: u64, seed: u64) -> Result<Measurement> {
    let directory = tempfile::tempdir_in(scratch)?;
    let live = directory.path().join("live.trr");
    let backup = directory.path().join("backup.trr");
    let restored = directory.path().join("restored.trr");
    let cadence = FRAME_SPACING_PS * 1000 / TIMESTEP_FS;
    let start = Instant::now();
    let mut rng = XorShiftRng::seed_from_u64(seed);
    let mut frame = Frame::new();
    frame.resize(atoms.try_into()?);
    frame.add_velocities();
    frame.set_cell(&UnitCell::new([128.; 3]));
    let mut writer = Trajectory::open(&live, 'w')?;
    for i in 1..=count {
        // Vary all payloads so identical frames cannot make a copy artificially cheap.
        for x in frame.positions_mut().iter_mut().flatten() {
            *x = 128. * f64::from(rng.gen::<f32>());
        }
        for v in frame.velocities_mut().ok_or("missing velocities")?.iter_mut().flatten() {
            *v = f64::from(rng.gen::<f32>()) - 0.5;
        }
        frame.set_step((i * cadence).try_into()?);
        frame.set("time", (i * FRAME_SPACING_PS) as f64);
        writer.write(&frame)?;
    }
    drop(writer);
    let file = File::open(&live)?;
    file.sync_all()?;
    let generate_write_sync_seconds = start.elapsed().as_secs_f64();
    let trajectory_bytes = file.metadata()?.len();
    if trajectory_bytes != frame_bytes(atoms) * count {
        return Err("serialized TRR differs from projected length".into());
    }
    let (sha256, backup_copy_hash_sync_seconds) = copy_and_hash(&live, &backup)?;
    let (backup_hash, restore_copy_hash_sync_seconds) = copy_and_hash(&backup, &restored)?;
    let start = Instant::now();
    let mut restored_hash = Sha256::new();
    let bytes = io::copy(&mut File::open(&restored)?, &mut restored_hash)?;
    if bytes != trajectory_bytes
        || format!("{:x}", restored_hash.finalize()) != sha256
        || backup_hash != sha256
    {
        return Err("backup or restored trajectory differs from live trajectory".into());
    }
    let mut reference_rng = XorShiftRng::seed_from_u64(seed);
    let frames = study_frames::inspect_frames(
        &restored,
        0,
        count * cadence,
        cadence,
        atoms.try_into()?,
        TIMESTEP_FS,
        |frame| verify_fixture_frame(frame, &mut reference_rng),
    )?;
    let restored_hash_and_frame_readback_seconds = start.elapsed().as_secs_f64();
    directory.close()?;
    Ok(Measurement {
        atoms,
        frames_verified: frames as u64,
        phase_space_components_verified: frames as u64 * atoms * 6,
        trajectory_bytes,
        sha256,
        generate_write_sync_seconds,
        backup_copy_hash_sync_seconds,
        restore_copy_hash_sync_seconds,
        restored_hash_and_frame_readback_seconds,
    })
}

pub(super) fn summarize(trials: Vec<Trial>, plan: &Workload) -> Result<Value> {
    let bytes: u64 = trials.iter().map(|t| t.measurement.trajectory_bytes).sum();
    let frames: u64 = trials.iter().map(|t| t.measurement.frames_verified).sum();
    let components: u64 =
        trials.iter().map(|t| t.measurement.phase_space_components_verified).sum();
    if trials.len() as u64 != plan.replicas
        || frames != plan.scheduled_frames
        || bytes != plan.trr_bytes
    {
        return Err("measured pilot panel differs from the plan".into());
    }
    Ok(
        json!({"scope": "local synthetic TRR write, backup and restore; no MD integration",
        "replicas": trials.len(), "frames_verified": frames, "trajectory_bytes": bytes,
        "phase_space_components_verified": components,
        "planned_minus_measured_bytes": plan.trr_bytes - bytes, "trials": trials}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pilot_io_round_trip_is_repeatable_and_cleans_up() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let measure_seed = |seed| measure(directory.path(), 17, 3, seed);
        let first = measure_seed(9)?;
        assert_eq!(first.trajectory_bytes, 3 * (120 + 24 * 17));
        assert_eq!(first.frames_verified, 3);
        assert_eq!(first.phase_space_components_verified, 306);
        assert_eq!(first.sha256, measure_seed(9)?.sha256);
        assert_ne!(first.sha256, measure_seed(10)?.sha256);
        assert_eq!(directory.path().read_dir()?.count(), 0);
        Ok(())
    }

    #[test]
    fn readback_rejects_a_finite_but_incorrect_payload() {
        let mut frame = Frame::new();
        frame.resize(1);
        frame.add_velocities();
        frame.set_cell(&UnitCell::new([f64::from(12.8_f32) * 10.; 3]));
        let err = verify_fixture_frame(&frame, &mut XorShiftRng::seed_from_u64(9)).unwrap_err();
        assert!(err.to_string().contains("payload differs"));
    }
}
