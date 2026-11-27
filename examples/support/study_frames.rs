// Gumol — BSD license
use std::path::Path;

#[path = "study_trajectory.rs"]
mod study_trajectory;

pub(super) fn inspect_frames(
    path: &Path,
    start: u64,
    end: u64,
    every: u64,
    atoms: usize,
    timestep_fs: u64,
    mut inspect: impl FnMut(&chemfiles::Frame) -> Result<(), Box<dyn std::error::Error>>,
) -> Result<usize, Box<dyn std::error::Error>> {
    if every == 0 || start >= end || end > i32::MAX as u64 || !matches!(timestep_fs, 1 | 2) {
        return Err("invalid trajectory schedule".into());
    }
    let mut reader = chemfiles::Trajectory::open(path, 'r')?;
    let n = reader.nsteps();
    if n as u64 != end / every - start / every {
        return Err("trajectory frame count differs".into());
    }
    let mut frame = chemfiles::Frame::new();
    for i in 0..n {
        reader.read(&mut frame)?;
        let step = (start / every + i as u64 + 1) * every;
        let Some(chemfiles::Property::Double(time_ps)) = frame.get("time") else {
            return Err("missing TRR time".into());
        };
        let expected = (step * timestep_fs) as f64 / 1000.;
        // TRR stores either float or double. A relative tolerance can hide entire steps late in a run.
        let serialized_time = time_ps.to_bits();
        study_trajectory::box_lengths(&frame)?;
        if frame.size() != atoms
            || frame.step() as u64 != step
            || (serialized_time != expected.to_bits()
                && serialized_time != f64::from(expected as f32).to_bits())
            || !frame.positions().iter().flatten().all(|x| x.is_finite())
            || !frame.velocities().is_some_and(|v| v.iter().flatten().all(|x| x.is_finite()))
        {
            return Err("invalid trajectory geometry or clock".into());
        }
        inspect(&frame)?;
    }
    Ok(n)
}
