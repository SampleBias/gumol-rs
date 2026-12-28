// Gumol — BSD license
//! Local study engineering segments. The attempt runner owns publication and parent verification.
#[cfg(all(feature = "gpu", feature = "pme"))]
#[path = "support/rtx_pro_6000.rs"]
mod rtx_pro_6000;
#[path = "support/study_frames.rs"]
mod study_frames;

use gumol_core::{units, CellShape, DegreesOfFreedom, OpenMode, System, TrajectoryBuilder};
use gumol_input::{
    read_amber_with_nonbonded_options, study_cells_from_str, AmberCoulomb, AmberNonbondedOptions,
    AmberOptions,
};
use gumol_sim::md::{
    CSVRThermostat, ConstraintMonitor, ConstraintPolicy, ExperimentalMolecularMonteCarloBarostat,
    Integrator, MolecularDynamics, MolecularVolumeCoupling, Thermostat, VelocityVerlet,
};
use gumol_sim::recovery::{ConstrainedNvtCheckpoint, ExperimentalNptCheckpoint};
use gumol_sim::{BoltzmannVelocities, InitVelocities, Propagator};
use serde::Deserialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{
    env, fs,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
fn sha(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn loaded_libraries() -> Result<std::collections::BTreeMap<String, String>> {
    let mut libraries = std::collections::BTreeMap::new();
    for line in fs::read_to_string("/proc/self/maps")?.lines() {
        if let Some((_, path)) = line.split_once(" /") {
            let path = format!("/{path}");
            if Path::new(&path)
                .file_name()
                .and_then(|name| name.to_str())
                .is_some_and(|name| name.contains(".so"))
                && !libraries.contains_key(&path)
            {
                libraries.insert(path.clone(), sha(&fs::read(path)?));
            }
        }
    }
    if libraries.is_empty() {
        return Err("no runtime shared-library mappings found".into());
    }
    Ok(libraries)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Inputs {
    topology: String,
    coordinates: String,
    selections: String,
    worker: String,
}

#[derive(Deserialize, PartialEq)]
#[serde(rename_all = "kebab-case")]
enum Backend {
    Cpu,
    StrictGpu,
}
#[derive(Deserialize)]
#[serde(rename_all = "lowercase")]
enum Ensemble {
    Nvt,
    Npt,
}

#[derive(Clone, Copy, Deserialize)]
enum Profile {
    #[serde(rename = "phase5-engineering-1fs-v1")]
    OneFs,
    #[serde(rename = "phase5-engineering-nvt-2fs-v1")]
    TwoFsNvt,
}

impl Profile {
    fn timestep_fs(self) -> u64 {
        match self {
            Self::OneFs => 1,
            Self::TwoFsNvt => 2,
        }
    }
}

#[derive(Clone, Copy, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
enum TargetHost {
    RtxPro6000,
    A100,
    H100,
    L4,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    profile: Profile,
    run_id: String,
    cell_sha256: String,
    backend: Backend,
    ensemble: Ensemble,
    target_host: Option<TargetHost>,
    temperature_k: f64,
    velocity_seed: u64,
    thermostat_seed: u64,
    barostat_seed: u64,
    frame_every: u64,
    inputs: Inputs,
}

enum Dynamics {
    Fixed(Box<VelocityVerlet>, CSVRThermostat),
    Pressure(Box<MolecularDynamics>),
}

fn dynamics(
    mut system: System,
    config: &Config,
    resume: bool,
    bundle: &str,
) -> Result<(System, Dynamics)> {
    let input = &config.inputs.topology;
    let timestep_fs = config.profile.timestep_fs() as f64;
    let mut vv =
        VelocityVerlet::new(timestep_fs).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    // CSVR takes a number of steps. Both profiles use 100 fs of physical relaxation time.
    let thermostat =
        CSVRThermostat::with_seed(config.temperature_k, 100. / timestep_fs, config.thermostat_seed);
    if !resume {
        let mut init = BoltzmannVelocities::new(config.temperature_k);
        init.seed(config.velocity_seed);
        init.init(&mut system);
        system.set_simulation_time_fs(Some(0.));
    }
    let checkpoint = Path::new("parent.checkpoint");
    match config.ensemble {
        Ensemble::Nvt => {
            let (system, vv, thermostat) = if resume {
                ConstrainedNvtCheckpoint::restore_file(
                    checkpoint, system, vv, thermostat, input, bundle,
                )?
            } else {
                vv.setup(&mut system);
                (system, vv, thermostat)
            };
            Ok((system, Dynamics::Fixed(Box::new(vv), thermostat)))
        }
        Ensemble::Npt => {
            let barostat = ExperimentalMolecularMonteCarloBarostat::new(
                config.temperature_k,
                units::from(1., "bar")?,
                100.,
                4,
                MolecularVolumeCoupling::SemiIsotropic,
                config.barostat_seed,
            )?;
            let (mut md, mut system) = if resume {
                MolecularDynamics::from_experimental_npt_checkpoint(
                    &ExperimentalNptCheckpoint::read_file(checkpoint)?,
                    system,
                    vv,
                    thermostat,
                    barostat,
                    input,
                    bundle,
                )?
            } else {
                let mut md = MolecularDynamics::from_integrator(Box::new(vv));
                md.set_thermostat(Box::new(thermostat));
                md.set_experimental_molecular_barostat(barostat)?;
                (md, system)
            };
            md.validate_system(&system)?;
            md.setup(&mut system);
            Ok((system, Dynamics::Pressure(Box::new(md))))
        }
    }
}

fn frames(
    path: &Path,
    start: u64,
    end: u64,
    every: u64,
    atoms: usize,
    timestep_fs: u64,
) -> Result<usize> {
    study_frames::inspect_frames(path, start, end, every, atoms, timestep_fs, |_| Ok(()))
}

fn run(start: u64, end: u64) -> Result<Value> {
    let started = Instant::now();
    if !cfg!(feature = "pme") {
        return Err("PME build required".into());
    }
    let bytes = fs::read("control.json")?;
    let config: Config = serde_json::from_slice(&bytes)?;
    let bundle = sha(&bytes);
    if matches!((&config.profile, &config.ensemble), (Profile::TwoFsNvt, Ensemble::Npt))
        || start >= end
        || end > i32::MAX as u64
        || config.frame_every == 0
        || !end.is_multiple_of(config.frame_every)
        || !start.is_multiple_of(config.frame_every)
        || !config.temperature_k.is_finite()
        || config.temperature_k <= 0.
        || config.velocity_seed == config.thermostat_seed
        || config.velocity_seed == config.barostat_seed
        || config.thermostat_seed == config.barostat_seed
        || config.run_id.is_empty()
        || config.cell_sha256 != sha(&fs::read("cell.json")?)
    {
        return Err("unsupported profile, seed assignment, cell or segment schedule".into());
    }
    let top = fs::read_to_string("system.prmtop")?;
    let q = fs::read_to_string("system.inpcrd")?;
    if sha(top.as_bytes()) != config.inputs.topology
        || sha(q.as_bytes()) != config.inputs.coordinates
        || sha(&fs::read("selections")?) != config.inputs.selections
        || sha(&fs::read(env::current_exe()?)?) != config.inputs.worker
    {
        return Err("input digest differs".into());
    }
    if config.target_host == Some(TargetHost::RtxPro6000)
        && (config.backend != Backend::StrictGpu
            || !cfg!(feature = "gpu")
            || rayon::current_num_threads() != 4)
    {
        return Err(
            "RTX PRO 6000 segments require strict GPU, Coulomb neighbors and four Rayon threads"
                .into(),
        );
    }
    if config.target_host.is_some() && config.backend != Backend::StrictGpu {
        return Err("target_host segments require strict GPU".into());
    }
    let pme_spacing: f64 = env::var("GUMOL_STUDY_PME_SPACING")
        .ok()
        .map(|s| s.parse::<f64>())
        .transpose()?
        .unwrap_or(0.5);
    if !pme_spacing.is_finite() || pme_spacing <= 0.0 {
        return Err("invalid GUMOL_STUDY_PME_SPACING".into());
    }
    let mut system = read_amber_with_nonbonded_options(
        &top,
        &q,
        &AmberOptions {
            cutoff: Some(10.),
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
    drop((top, q));
    if system.cell.shape() != CellShape::Orthorhombic
        || system.cell.lengths().iter().any(|x| *x <= 20.)
    {
        return Err(
            "orthorhombic Amber cell with all edges longer than twice the cutoff required".into()
        );
    }
    system.enable_neighbor_list();
    let monitor = ConstraintMonitor::hydrogen_bonds(&system)?;
    let constraints = monitor.targets().len();
    if constraints == 0 {
        return Err("no hydrogen constraints".into());
    }
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(constraints);
    #[cfg(not(feature = "gpu"))]
    let device_info = Value::Null;
    if config.backend == Backend::StrictGpu {
        #[cfg(not(feature = "gpu"))]
        return Err("strict GPU requested from a CPU-only worker".into());
    }
    #[cfg(feature = "gpu")]
    let (device, device_info) = if config.backend == Backend::StrictGpu {
        use gumol_gpu::{GpuAccelerator, GpuForceProvider};
        let mut accelerator = GpuAccelerator::new()?;
        let mut info = json!({"device":accelerator.device_info(), "profile":accelerator.profile().name,
                          "compute_capability":accelerator.profile().compute_capability,
                          "pme_spacing_angstrom": pme_spacing});
        match config.target_host {
            Some(TargetHost::RtxPro6000) => {
                info["hardware"] = rtx_pro_6000::configure(&mut accelerator, system.size())?;
                info["rayon_threads"] = json!(rayon::current_num_threads());
            }
            Some(TargetHost::A100) => {
                info["hardware"] = rtx_pro_6000::configure_any_gpu(
                    &mut accelerator,
                    system.size(),
                    Some("A100"),
                    35000,
                )?;
                info["rayon_threads"] = json!(rayon::current_num_threads());
            }
            Some(TargetHost::H100) => {
                info["hardware"] = rtx_pro_6000::configure_any_gpu(
                    &mut accelerator,
                    system.size(),
                    Some("H100"),
                    70000,
                )?;
                info["rayon_threads"] = json!(rayon::current_num_threads());
            }
            Some(TargetHost::L4) => {
                info["hardware"] = rtx_pro_6000::configure_any_gpu(
                    &mut accelerator,
                    system.size(),
                    Some("L4"),
                    20000,
                )?;
                info["rayon_threads"] = json!(rayon::current_num_threads());
            }
            None => {
                info["hardware"] =
                    rtx_pro_6000::configure_any_gpu(&mut accelerator, system.size(), None, 8000)?;
                info["rayon_threads"] = json!(rayon::current_num_threads());
            }
        }
        let provider =
            std::sync::Arc::new(GpuForceProvider::new(accelerator).with_strict_mode(true));
        let stats = provider.stats();
        system.set_force_provider(provider);
        (Some(stats), info)
    } else {
        (None, Value::Null)
    };
    #[cfg(feature = "gpu")]
    let mut previous = (0, 0);
    let (mut system, mut md) = dynamics(system, &config, start != 0, &bundle)?;
    let timestep_fs = config.profile.timestep_fs();
    if system.step != start || system.simulation_time_fs() != Some((start * timestep_fs) as f64) {
        return Err("parent step or clock differs".into());
    }
    let mut samples = BufWriter::new(File::create_new("samples.jsonl")?);
    let path = Path::new("segment.trr");
    File::create_new(path)?;
    let mut trajectory = TrajectoryBuilder::new().mode(OpenMode::Write).open(path)?;
    #[cfg(feature = "step-profiling")]
    let _ = gumol_core::profiling::take();
    let loop_started = Instant::now();
    for step in start + 1..=end {
        system.step = step;
        let mut trial = None;
        let sync_pv = (step % config.frame_every == 0) || (step == end);
        let sync_acc = step == end;
        let mut resident_out = None;
        match &mut md {
            Dynamics::Fixed(vv, thermostat) => {
                resident_out =
                    vv.try_gpu_resident_nvt_step(&mut system, Some(thermostat), sync_pv, sync_acc)?;
                if resident_out.is_none() {
                    vv.try_integrate(&mut system)?;
                    thermostat.apply(&mut system);
                }
            }
            Dynamics::Pressure(md) => {
                md.propagate(&mut system);
                trial=md.molecular_volume_trial().map(|t| json!({"accepted":t.accepted,"uniform":t.acceptance_uniform,
                    "scale":t.length_scale,"old_volume_A3":t.old_volume,"proposed_volume_A3":t.proposed_volume,
                    "cost":t.cost,"energy_change_internal":t.energy_change}));
                if trial.is_some() != (step % 4 == 0) {
                    return Err("pressure proposal schedule differs".into());
                }
            }
        }
        let time_fs = step * timestep_fs;
        system.set_simulation_time_fs(Some(time_fs as f64));
        let (geometry, temperature) = if let Some(res) = resident_out {
            // On final segment step, independently verify synced host coordinates
            // with `monitor.inspect` while keeping the GPU-reported geometry value
            // identical across segment boundaries for byte-exact replay.
            if step == end {
                let host_geom = {
                    let _timer = gumol_core::profiling::span("constraint_monitor");
                    monitor.inspect(&system)?
                };
                if !host_geom.maximum_relative_error.is_finite()
                    || host_geom.maximum_relative_error > host_geom.tolerance
                {
                    return Err("nonfinite state or failed constraint".into());
                }
            }
            let dof = system.degrees_of_freedom() as f64;
            let temp = if dof < 1.0 {
                0.0
            } else {
                2.0 * res.kinetic_energy / (dof * gumol_core::consts::K_BOLTZMANN)
            };
            (
                gumol_sim::md::ConstraintGeometry {
                    distances: res.constraint_distances,
                    maximum_relative_error: res.max_constraint_rel_err,
                    tolerance: 1e-4,
                },
                temp,
            )
        } else {
            let geometry = {
                let _timer = gumol_core::profiling::span("constraint_monitor");
                monitor.inspect(&system)?
            };
            (geometry, system.temperature())
        };
        let volume = system.volume();
        if !temperature.is_finite()
            || temperature <= 0.
            || !volume.is_finite()
            || volume <= 0.
            || system.cell.lengths().iter().any(|length| !length.is_finite() || *length <= 20.)
            || !geometry.maximum_relative_error.is_finite()
            || geometry.maximum_relative_error > geometry.tolerance
        {
            return Err("nonfinite state or failed constraint".into());
        }
        #[cfg(not(feature = "gpu"))]
        let counters = Value::Null;
        #[cfg(feature = "gpu")]
        let counters = if let Some(stats) = &device {
            let pair = stats.snapshot();
            let coulomb = stats.coulomb_snapshot();
            if pair.0 <= previous.0
                || coulomb.0 <= previous.1
                || pair.1 + pair.2 + coulomb.1 + coulomb.2 != 0
            {
                return Err("strict device execution failed".into());
            }
            previous = (pair.0, coulomb.0);
            json!({"pair":pair,"coulomb":coulomb})
        } else {
            Value::Null
        };
        writeln!(
            samples,
            "{}",
            json!({"step":step,"time_fs":time_fs,"temperature_K":temperature,
            "volume_A3":volume,"constraint_error":geometry.maximum_relative_error,"trial":trial,"device":counters})
        )?;
        if step % config.frame_every == 0 {
            let _timer = gumol_core::profiling::span("trajectory_write");
            trajectory.write_with_time(&system, system.simulation_time_fs())?;
        }
    }
    let loop_finished = Instant::now();
    #[cfg(feature = "step-profiling")]
    let profile = {
        let mut sections = serde_json::Map::new();
        let mut remaining = loop_finished - loop_started;
        for (name, (calls, elapsed)) in gumol_core::profiling::take() {
            remaining = remaining.checked_sub(elapsed).ok_or("section timings exceed step loop")?;
            sections
                .insert(name.to_owned(), json!({"calls": calls, "seconds": elapsed.as_secs_f64()}));
        }
        json!({"sections": sections, "unattributed_seconds": remaining.as_secs_f64()})
    };
    drop(trajectory);
    File::open(path)?.sync_all()?;
    samples.flush()?;
    samples.get_ref().sync_all()?;
    let frame_count = frames(path, start, end, config.frame_every, system.size(), timestep_fs)?;
    let checkpoint = Path::new("checkpoint.json");
    match md {
        Dynamics::Fixed(vv, t) => {
            ConstrainedNvtCheckpoint::capture(&system, &vv, &t, &config.inputs.topology, &bundle)?
                .write_file_new(checkpoint)?
        }
        Dynamics::Pressure(md) => md
            .capture_experimental_npt_checkpoint(&system, &config.inputs.topology, &bundle)?
            .write_file_new(checkpoint)?,
    }
    let runtime_libraries = loaded_libraries()?;
    let timing = json!({
        "setup": (loop_started - started).as_secs_f64(),
        "step_loop": (loop_finished - loop_started).as_secs_f64(),
        "finalize": loop_finished.elapsed().as_secs_f64(),
    });
    let receipt = json!({"schema_version":1,"atoms":system.size(),"constraints":constraints,"start":start,"end":end,"timestep_fs":timestep_fs,
        "timing_seconds":timing,"runtime_libraries":runtime_libraries,"build":{"gumol":env!("GUMOL_FULL_GIT_VERSION"),"pme":cfg!(feature="pme"),"gpu":cfg!(feature="gpu")},"frames":frame_count,"time_fs":system.simulation_time_fs(),"bundle_sha256":bundle,"device":device_info});
    #[cfg(feature = "step-profiling")]
    let receipt = {
        let mut profiled = receipt;
        profiled["step_loop_profile"] = profile;
        profiled
    };
    Ok(receipt)
}

fn main() -> Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    let value = match args.as_slice() {
        [cmd, manifest] if cmd == "matrix" => {
            let cells=study_cells_from_str(&fs::read_to_string(manifest)?)?.into_iter().map(|c| json!({"protein":c.protein,"family":c.family,
                "condition":c.condition.as_str(),"replicate_seed":c.seed,"temperature_k":c.temperature_k,
                "topology":c.topology,"coordinates":c.coordinates,"selections":c.selections,"screen_fs":c.screen_fs,"lead_fs":c.lead_fs})).collect::<Vec<_>>();
            json!({"schema_version":1,"cells":cells})
        }
        [cmd, start, end] if cmd == "segment" => run(start.parse()?, end.parse()?)?,
        [cmd, path, start, end, every, atoms, timestep @ ..] if cmd == "frames" && timestep.len() <= 1 => json!(frames(
            Path::new(path),
            start.parse()?,
            end.parse()?,
            every.parse()?,
            atoms.parse()?,
            timestep.first().map(|value| value.parse()).transpose()?.unwrap_or(1)
        )?),
        _ => {
            return Err(
                "expected matrix MANIFEST, segment START END or frames TRR START END CADENCE ATOMS [TIMESTEP_FS]"
                    .into(),
            )
        }
    };
    println!("{value}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trajectory_time_at_twenty_ns_rejects_a_resolvable_one_step_offset() -> Result<()> {
        let step = 10_000_000;
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("frame.trr");
        let mut frame = chemfiles::Frame::new();
        frame.resize(1);
        frame.add_velocities();
        frame.set_cell(&chemfiles::UnitCell::new([32.; 3]));
        frame.set_step(step as usize);
        for (time_ps, valid) in [(20_000., true), (20_000.002, false)] {
            frame.set("time", time_ps);
            let mut writer = chemfiles::Trajectory::open(&path, 'w')?;
            writer.write(&frame)?;
            drop(writer);
            assert_eq!(frames(&path, step - 1, step, 1, 1, 2).is_ok(), valid);
        }
        Ok(())
    }
}
