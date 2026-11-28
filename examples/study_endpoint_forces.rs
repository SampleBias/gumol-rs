// Gumol — BSD license
//! Evaluate the frozen CXCR4 engineering endpoints with the study's strict device configuration.

#[path = "support/rtx_pro_6000.rs"]
mod rtx_pro_6000;

use gumol_core::{units, DegreesOfFreedom, System};
use gumol_gpu::{GpuAccelerator, GpuForceProvider};
use gumol_input::{
    read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
};
use gumol_sim::md::ConstraintMonitor;
use gumol_sim::recovery::OrthorhombicPhaseSpace;
use serde::Deserialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::error::Error;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

#[derive(Deserialize)]
struct Pins {
    topology: String,
    coordinates: String,
    checkpoint: String,
}

#[derive(Deserialize)]
struct Frame {
    step: u64,
    sha256: Pins,
    cell_angstrom: [f64; 3],
    positions_angstrom_le_f64_sha256: String,
    settings_bundle_sha256: String,
}

#[derive(Deserialize)]
struct Envelope {
    payload: String,
}

#[derive(Deserialize)]
struct Payload {
    phase: String,
}

fn bound_input(path: &Path, pin: &str) -> Result<String> {
    let data = fs::read_to_string(path)?;
    if format!("{:x}", Sha256::digest(data.as_bytes())) != pin {
        return Err(format!("input digest differs for {}", path.display()).into());
    }
    Ok(data)
}

fn restored(dir: &Path, frame: &Frame) -> Result<System> {
    let top = bound_input(&dir.join("system.prmtop"), &frame.sha256.topology)?;
    let coords = bound_input(&dir.join("system.inpcrd"), &frame.sha256.coordinates)?;
    let mut system = read_amber_with_nonbonded_options(
        &top,
        &coords,
        &AmberOptions {
            cutoff: Some(10.0),
            coulomb: AmberCoulomb::Pme,
            ewald_accuracy: 1e-9,
            pme_spacing: 0.5,
        },
        &AmberNonbondedOptions {
            pme_order: 6,
            dispersion_correction: true,
            lj_energy_shift: false,
        },
    )?;
    drop((top, coords));
    let constraints = ConstraintMonitor::hydrogen_bonds(&system)?.targets().len();
    if system.size() != 266965 || constraints != 235151 {
        return Err("unexpected CXCR4 system inventory".into());
    }
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(constraints);
    let envelope: Envelope = serde_json::from_str(&bound_input(
        &dir.join("checkpoint.json"),
        &frame.sha256.checkpoint,
    )?)?;
    let payload: Payload = serde_json::from_str(&envelope.payload)?;
    let phase = OrthorhombicPhaseSpace::from_json(&payload.phase)?;
    phase.restore(&mut system, &frame.sha256.topology, &frame.settings_bundle_sha256)?;
    let mut hash = Sha256::new();
    for q in system.particles().position {
        for axis in 0..3 {
            hash.update(q[axis].to_le_bytes());
        }
    }
    if frame.step != 32
        || system.step != 32
        || (0..3).any(|i| system.cell.lengths()[i].to_bits() != frame.cell_angstrom[i].to_bits())
        || format!("{:x}", hash.finalize()) != frame.positions_angstrom_le_f64_sha256
    {
        return Err("restored geometry differs from the reference geometry".into());
    }
    system.enable_neighbor_list();
    Ok(system)
}

fn read_energies(system: &System) -> Result<Value> {
    let e = system.energy_evaluator();
    let factor = units::to(1.0, "kJ/mol")?;
    let mut terms = serde_json::Map::new();
    for (label, energy) in [
        ("bonds", e.bonds()),
        ("angles", e.angles()),
        ("torsions", e.dihedrals()),
        ("lj_pairs", e.pairs()),
        ("lj_tail", e.pairs_tail()),
        ("coulomb", e.coulomb()),
        ("global", e.global()),
    ] {
        let value = factor * energy;
        if !value.is_finite() {
            return Err(format!("nonfinite {label} energy").into());
        }
        terms.insert(label.into(), json!(value));
    }
    Ok(Value::Object(terms))
}

fn main() -> Result<()> {
    let mut argv = std::env::args_os();
    // An explicit ELF loader makes current_exe() identify the loader instead of this worker.
    let worker = argv
        .next()
        .map(std::path::PathBuf::from)
        .filter(|p| p.is_file())
        .unwrap_or(std::env::current_exe()?);
    let args: Vec<_> = argv.collect();
    let [mode, segment, frame_file, output] = args.as_slice() else {
        return Err(
            "expected verify|measure segment-directory reference-input.json new-output-directory"
                .into(),
        );
    };
    let measure = mode == "measure";
    if !measure && mode != "verify" {
        return Err("expected verify or measure".into());
    }
    let frame: Frame = serde_json::from_slice(&fs::read(frame_file)?)?;
    let mut system = restored(Path::new(segment), &frame)?;
    let out = Path::new(output);
    fs::create_dir(out)?;
    let mut receipt = json!({"step":system.step, "atoms":system.size(),
        "checkpoint_sha256":frame.sha256.checkpoint,"geometry_verified":true,
        "worker_sha256":format!("{:x}", Sha256::digest(fs::read(worker)?))});
    if measure {
        if rayon::current_num_threads() != 4 {
            return Err("four Rayon threads required".into());
        }
        let mut accelerator = GpuAccelerator::new()?;
        receipt["hardware"] = rtx_pro_6000::configure(&mut accelerator, system.size())?;
        let provider = Arc::new(GpuForceProvider::new(accelerator).with_strict_mode(true));
        let stats = provider.stats();
        system.set_force_provider(provider);
        let factor = units::to(1.0, "kJ/mol/nm")?;
        let mut reads = Vec::new();
        for n in 1..=2 {
            let before = (stats.snapshot(), stats.coulomb_snapshot());
            let start = Instant::now();
            let forces = system.forces();
            let force_seconds = start.elapsed().as_secs_f64();
            let (pair, coulomb) = (stats.snapshot(), stats.coulomb_snapshot());
            if pair.0 <= before.0 .0
                || coulomb.0 <= before.1 .0
                || pair.1 + pair.2 + coulomb.1 + coulomb.2 != 0
            {
                return Err("strict force read failed device counter checks".into());
            }
            let mut writer =
                BufWriter::new(File::create_new(out.join(format!("forces-{n}.f64le")))?);
            for f in forces {
                for axis in 0..3 {
                    let value = f[axis] * factor;
                    if !value.is_finite() {
                        return Err("nonfinite force".into());
                    }
                    writer.write_all(&value.to_le_bytes())?;
                }
            }
            writer.flush()?;
            let terms = read_energies(&system)?;
            reads
                .push(json!({"read":n,"pair":pair,"coulomb":coulomb,"force_seconds":force_seconds,
                "energy_terms_kj_mol":terms,"elapsed_seconds":start.elapsed().as_secs_f64()}));
        }
        receipt["reads"] = json!(reads);
    }
    serde_json::to_writer_pretty(File::create_new(out.join("receipt.json"))?, &receipt)?;
    Ok(())
}
