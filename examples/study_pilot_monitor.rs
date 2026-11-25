// Gumol — BSD license
//! Read retained per-step engineering samples across consecutive segments.
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::PathBuf;

use serde::Deserialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Deserialize)]
struct Segment {
    end: u64,
    samples: PathBuf,
    sha256: String,
}

#[derive(Deserialize)]
struct Request {
    timestep_fs: u64,
    target_k: f64,
    segments: Vec<Segment>,
}

#[derive(Deserialize)]
struct Sample {
    step: u64,
    time_fs: u64,
    #[serde(rename = "temperature_K")]
    temperature_k: f64,
    #[serde(rename = "volume_A3")]
    volume_a3: f64,
    constraint_error: f64,
}

#[derive(Default)]
struct TemperatureBlocks {
    deviations: Vec<f64>,
    means_k: Vec<f64>,
    previous_outside: bool,
    first_pause_step: Option<u64>,
}

impl TemperatureBlocks {
    fn observe_ps(&mut self, step: u64, temperature: f64, target: f64) -> Result<()> {
        self.deviations.push(temperature - target);
        if self.deviations.len() == 50 {
            // Centering before summation preserves the inclusive +/-5 K boundary for constant blocks.
            let deviation = self.deviations.iter().sum::<f64>() / 50.;
            let mean = target + deviation;
            if !mean.is_finite() {
                return Err("nonfinite 50 ps temperature mean".into());
            }
            let outside = deviation.abs() > 5.;
            if outside && self.previous_outside {
                self.first_pause_step.get_or_insert(step);
            }
            self.means_k.push(mean);
            self.previous_outside = outside;
            self.deviations.clear();
        }
        Ok(())
    }
}

fn inspect(request: &Request) -> Result<Value> {
    if !matches!(request.timestep_fs, 1 | 2)
        || !request.target_k.is_finite()
        || request.target_k <= 0.
        || request.segments.is_empty()
    {
        return Err("invalid timestep, temperature target or empty chain".into());
    }
    let mut step = 0;
    let mut blocks = TemperatureBlocks::default();
    let mut max_constraint_error = 0.0_f64;
    let mut line = Vec::new();
    for segment in &request.segments {
        if segment.end <= step || segment.end > i32::MAX as u64 {
            return Err("invalid engineering segment end".into());
        }
        let mut reader = BufReader::new(File::open(&segment.samples)?);
        let mut hash = Sha256::new();
        while step < segment.end {
            line.clear();
            if reader.read_until(b'\n', &mut line)? == 0 {
                return Err(format!("missing sample at step {}", step + 1).into());
            }
            hash.update(&line);
            let sample: Sample = serde_json::from_slice(&line)?;
            step += 1;
            if sample.step != step
                || sample.time_fs != step * request.timestep_fs
                || !sample.temperature_k.is_finite()
                || sample.temperature_k <= 0.
                || !sample.volume_a3.is_finite()
                || sample.volume_a3 <= 0.
                || !(0.0..=1e-4).contains(&sample.constraint_error)
            {
                return Err(format!(
                    "invalid clock, geometry, temperature or constraint at step {step}"
                )
                .into());
            }
            max_constraint_error = max_constraint_error.max(sample.constraint_error);
            if sample.time_fs.is_multiple_of(1000) {
                blocks.observe_ps(step, sample.temperature_k, request.target_k)?;
            }
        }
        if !reader.fill_buf()?.is_empty() || format!("{:x}", hash.finalize()) != segment.sha256 {
            return Err(
                format!("extra data or sample digest differs at segment ending {step}").into()
            );
        }
    }
    let disposition = if blocks.first_pause_step.is_some() {
        "pause_for_review"
    } else if blocks.means_k.len() < 2 {
        "insufficient_duration"
    } else {
        "no_alarm_observed"
    };
    Ok(json!({"kind":"phase7-engineering-monitor-v1", "steps":step,
        "timestep_fs":request.timestep_fs, "temperature_target_K":request.target_k,
        "one_ps_samples":step * request.timestep_fs / 1000, "block_means_K":blocks.means_k,
        "partial_block_samples":blocks.deviations.len(), "first_temperature_pause_step":blocks.first_pause_step,
        "temperature_disposition":disposition, "max_relative_constraint_error":max_constraint_error}))
}

fn main() -> Result<()> {
    let request = serde_json::from_reader(io::stdin().lock())?;
    println!("{}", inspect(&request)?);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_boundary_and_recovery_break_the_alarm_sequence() -> Result<()> {
        let mut blocks = TemperatureBlocks::default();
        for (i, delta) in [5., 5.01, -5., -5.01, 5.01, 0.].into_iter().enumerate() {
            for j in 1..=50 {
                let ps = i * 50 + j;
                blocks.observe_ps(ps as u64 * 500, 310.15 + delta, 310.15)?;
            }
            assert_eq!(blocks.first_pause_step, (i >= 4).then_some(125000));
        }
        Ok(())
    }
}
