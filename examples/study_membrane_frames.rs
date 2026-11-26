// Gumol — BSD license
//! Stream selected coordinates from study TRR segments for the receptor-bound membrane measurements.
#[path = "support/study_trajectory.rs"]
mod study_trajectory;

use chemfiles::{Frame, Property, Trajectory};
use serde::Deserialize;
use serde_json::json;
use std::io::{self, Write};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Selection {
    atoms: usize,
    indices: Vec<usize>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let selection: Selection = serde_json::from_reader(io::stdin().lock())?;
    if selection.indices.last().is_none_or(|i| *i >= selection.atoms)
        || selection.indices.windows(2).any(|p| p[0] >= p[1])
    {
        return Err("expected ordered, unique, zero-based membrane indices".into());
    }
    let files: Vec<_> = std::env::args_os().skip(1).collect();
    if files.is_empty() {
        return Err("expected at least one TRR segment".into());
    }
    let mut out = io::BufWriter::new(io::stdout().lock());
    let mut frame = Frame::new();
    for path in files {
        let mut reader = Trajectory::open(path, 'r')?;
        for _ in 0..reader.nsteps() {
            reader.read(&mut frame)?;
            let Some(Property::Double(time)) = frame.get("time") else {
                return Err("missing TRR time".into());
            };
            if frame.size() != selection.atoms || !time.is_finite() {
                return Err("trajectory atom count or time differs".into());
            }
            let cell = study_trajectory::box_lengths(&frame)?.map(|x| x / 10.);
            let coordinates = frame.positions();
            let positions: Vec<_> =
                selection.indices.iter().map(|&i| coordinates[i].map(|x| x / 10.)).collect();
            if !positions.iter().flatten().all(|x| x.is_finite()) {
                return Err("nonfinite membrane coordinate".into());
            }
            serde_json::to_writer(
                &mut out,
                &json!({"step":frame.step(),"time_ps":time,
                "box_nm":cell,"positions_nm":positions}),
            )?;
            writeln!(out)?;
        }
    }
    out.flush()?;
    Ok(())
}
