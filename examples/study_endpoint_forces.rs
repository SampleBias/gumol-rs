// Gumol — BSD license
//! Verify prepared Amber systems locally and compare frozen study endpoints on the bound device.

#[cfg(feature = "gpu")]
#[path = "support/rtx_pro_6000.rs"]
mod rtx_pro_6000;

#[cfg(feature = "gpu")]
use gumol_core::units;
use gumol_core::{DegreesOfFreedom, System};
#[cfg(feature = "gpu")]
use gumol_gpu::{GpuAccelerator, GpuForceProvider};
use gumol_input::{
    read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
};
use gumol_sim::md::ConstraintMonitor;
use gumol_sim::recovery::{FixedCellPhaseSpace, OrthorhombicPhaseSpace};
use serde::Deserialize;
use serde_json::json;
#[cfg(feature = "gpu")]
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::error::Error;
use std::fs::{self, File};
#[cfg(feature = "gpu")]
use std::io::{BufWriter, Write};
use std::path::Path;
#[cfg(feature = "gpu")]
use std::sync::Arc;
#[cfg(feature = "gpu")]
use std::time::Instant;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

const LEGACY_PREPARATION: &str = include_str!("../research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/membranes/conditioned/CXCR4_reference-41001/cpu-startup.json");
const LEGACY_PIN: &str = "a32828f562c5d1a6844aeafe63f42e0a37b6350c8da63741f14a58ce5c9b3330";

#[derive(Deserialize)]
struct Preparation {
    label: String,
    topology_sha256: String,
    coordinate_sha256: String,
    native: NativeStartup,
    geometry: GeometryCheck,
}

#[derive(Deserialize)]
struct NativeStartup {
    status: String,
    atoms: usize,
    completed_steps: u64,
}

#[derive(Deserialize)]
struct GeometryCheck {
    status: String,
    constraint_count: usize,
    completed_steps: u64,
}

#[derive(Deserialize)]
struct Pins {
    topology: String,
    coordinates: String,
    checkpoint: String,
}

#[derive(Deserialize)]
struct Frame {
    preparation_sha256: Option<String>,
    step: u64,
    sha256: Pins,
    cell_angstrom: [f64; 3],
    positions_angstrom_le_f64_sha256: String,
    settings_bundle_sha256: String,
}

#[derive(Deserialize)]
struct Envelope {
    version: u8,
    component: String,
    sha256: String,
    payload: String,
}

#[derive(Deserialize)]
struct Payload<T> {
    version: u8,
    phase: T,
}

fn bound_input(path: &Path, pin: &str) -> Result<String> {
    let data = fs::read_to_string(path)?;
    if format!("{:x}", Sha256::digest(data.as_bytes())) != pin {
        return Err(format!("input digest differs for {}", path.display()).into());
    }
    Ok(data)
}

fn prepared_system(dir: &Path, prep: &Preparation) -> Result<System> {
    if prep.label.is_empty()
        || prep.native.status != "ok"
        || prep.geometry.status != "passed"
        || prep.native.atoms == 0
        || prep.native.completed_steps == 0
        || prep.native.completed_steps != prep.geometry.completed_steps
    {
        return Err("preparation lacks a successful startup and geometry check".into());
    }
    let top = bound_input(&dir.join("system.prmtop"), &prep.topology_sha256)?;
    let coords = bound_input(&dir.join("system.inpcrd"), &prep.coordinate_sha256)?;
    let pme_spacing: f64 = std::env::var("GUMOL_STUDY_PME_SPACING")
        .ok()
        .map(|s| s.parse::<f64>())
        .transpose()?
        .unwrap_or(0.5);
    if !pme_spacing.is_finite() || pme_spacing <= 0.0 {
        return Err("invalid GUMOL_STUDY_PME_SPACING".into());
    }
    let mut system = read_amber_with_nonbonded_options(
        &top,
        &coords,
        &AmberOptions {
            cutoff: Some(10.0),
            coulomb: AmberCoulomb::Pme,
            ewald_accuracy: 1e-9,
            pme_spacing,
        },
        &AmberNonbondedOptions {
            pme_order: 6,
            dispersion_correction: true,
            lj_energy_shift: false,
        },
    )?;
    drop((top, coords));
    let constraints = ConstraintMonitor::hydrogen_bonds(&system)?.targets().len();
    if system.size() != prep.native.atoms || constraints != prep.geometry.constraint_count {
        return Err("system inventory differs from preparation".into());
    }
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(constraints);
    Ok(system)
}

fn restore_endpoint(
    system: &mut System,
    dir: &Path,
    frame: &Frame,
    prep: &Preparation,
    pin: &str,
) -> Result<()> {
    let bound_preparation = match &frame.preparation_sha256 {
        Some(expected) => expected == pin,
        None => pin == LEGACY_PIN && frame.step == 32,
    };
    if !bound_preparation
        || frame.sha256.topology != prep.topology_sha256
        || frame.sha256.coordinates != prep.coordinate_sha256
    {
        return Err("endpoint inputs differ from selected preparation".into());
    }
    let envelope: Envelope = serde_json::from_str(&bound_input(
        &dir.join("checkpoint.json"),
        &frame.sha256.checkpoint,
    )?)?;
    if envelope.version != 1
        || format!("{:x}", Sha256::digest(envelope.payload.as_bytes())) != envelope.sha256
    {
        return Err("invalid endpoint checkpoint envelope".into());
    }
    match envelope.component.as_str() {
        "constrained-nvt" => {
            bound_input(&dir.join("control.json"), &frame.settings_bundle_sha256)?;
            let payload: Payload<FixedCellPhaseSpace> = serde_json::from_str(&envelope.payload)?;
            if payload.version != 1 {
                return Err("unsupported NVT checkpoint version".into());
            }
            payload.phase.restore(system, &frame.sha256.topology)?;
        }
        "experimental-molecular-npt" => {
            let payload: Payload<String> = serde_json::from_str(&envelope.payload)?;
            if payload.version != 1 {
                return Err("unsupported NPT checkpoint version".into());
            }
            let phase = OrthorhombicPhaseSpace::from_json(&payload.phase)?;
            phase.restore(system, &frame.sha256.topology, &frame.settings_bundle_sha256)?;
        }
        _ => return Err("unsupported endpoint checkpoint component".into()),
    }
    let mut hash = Sha256::new();
    for q in system.particles().position {
        for axis in 0..3 {
            hash.update(q[axis].to_le_bytes());
        }
    }
    if system.step != frame.step
        || (0..3).any(|i| system.cell.lengths()[i].to_bits() != frame.cell_angstrom[i].to_bits())
        || format!("{:x}", hash.finalize()) != frame.positions_angstrom_le_f64_sha256
    {
        return Err("restored geometry differs from the reference geometry".into());
    }
    system.enable_neighbor_list();
    Ok(())
}

#[cfg(feature = "gpu")]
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
    let (mode, dir, output, frame_path, prep_text, pin) = match args.as_slice() {
        [mode, dir, record, digest, out] if mode == "verify-start" => {
            let pin = digest.to_str().ok_or("invalid preparation digest")?;
            (mode, dir, out, None, bound_input(Path::new(record), pin)?, pin)
        }
        [mode, dir, frame, out, record, digest] => {
            let pin = digest.to_str().ok_or("invalid preparation digest")?;
            (mode, dir, out, Some(frame), bound_input(Path::new(record), pin)?, pin)
        }
        [mode, dir, frame, out] => {
            if format!("{:x}", Sha256::digest(LEGACY_PREPARATION.as_bytes())) != LEGACY_PIN {
                return Err("legacy preparation digest differs".into());
            }
            (mode, dir, out, Some(frame), LEGACY_PREPARATION.to_owned(), LEGACY_PIN)
        }
        _ => return Err("expected verify-start directory preparation.json sha256 output, or verify|measure directory frame.json output [preparation.json sha256]".into()),
    };
    if frame_path.is_some() && mode != "verify" && mode != "measure" {
        return Err("expected verify or measure for an endpoint".into());
    }
    #[cfg(not(feature = "gpu"))]
    if mode == "measure" {
        return Err("measure requires the gpu feature".into());
    }
    let prep: Preparation = serde_json::from_str(&prep_text)?;
    let mut system = prepared_system(Path::new(dir), &prep)?;
    let mut receipt = json!({"preparation":prep.label, "preparation_sha256":pin,
        "atoms":system.size(), "constraints":prep.geometry.constraint_count,
        "topology_sha256":prep.topology_sha256, "coordinate_sha256":prep.coordinate_sha256,
        "worker_sha256":format!("{:x}", Sha256::digest(fs::read(worker)?))});
    if let Some(path) = frame_path {
        let frame: Frame = serde_json::from_slice(&fs::read(path)?)?;
        restore_endpoint(&mut system, Path::new(dir), &frame, &prep, pin)?;
        receipt["step"] = json!(system.step);
        receipt["checkpoint_sha256"] = json!(frame.sha256.checkpoint);
        receipt["geometry_verified"] = json!(true);
    }
    let out = Path::new(output);
    fs::create_dir(out)?;
    #[cfg(feature = "gpu")]
    if mode == "measure" {
        let (hardware, reads) = measure(&mut system, out)?;
        receipt["hardware"] = hardware;
        receipt["reads"] = json!(reads);
    }
    serde_json::to_writer_pretty(File::create_new(out.join("receipt.json"))?, &receipt)?;
    Ok(())
}

#[cfg(feature = "gpu")]
fn measure(system: &mut System, out: &Path) -> Result<(Value, Vec<Value>)> {
    if rayon::current_num_threads() == 0 {
        return Err("at least one Rayon thread required".into());
    }
    let mut accelerator = GpuAccelerator::new()?;
    let hardware = rtx_pro_6000::configure_any_gpu(&mut accelerator, system.size(), None, 8000)?;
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
        let mut writer = BufWriter::new(File::create_new(out.join(format!("forces-{n}.f64le")))?);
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
        let terms = read_energies(system)?;
        reads.push(json!({"read":n,"pair":pair,"coulomb":coulomb,"force_seconds":force_seconds,
                "energy_terms_kj_mol":terms,"elapsed_seconds":start.elapsed().as_secs_f64()}));
    }
    Ok((hardware, reads))
}
