// Gumol — BSD license
//! Explicitly bounded two-segment membrane engineering pilot.
use gumol_core::{units, DegreesOfFreedom, System, UnitCell, Vector3D};
use gumol_input::{
    read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
};
use gumol_sim::md::{
    CSVRThermostat, ConstraintPolicy, ExperimentalMolecularMonteCarloBarostat, MolecularDynamics,
    MolecularVolumeCoupling, VelocityVerlet,
};
use gumol_sim::output::{ConstraintHistoryOutput, Output};
use gumol_sim::{recovery::ExperimentalNptCheckpoint, Propagator, Simulation, TemperatureStrategy};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{
    env, fs,
    fs::{File, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
};

struct Frames(BufWriter<File>);

// Forward the normal MD propagator and record every actual pressure proposal.
struct RecordedMd {
    inner: MolecularDynamics,
    trials: BufWriter<File>,
}
impl Propagator for RecordedMd {
    fn experimental_npt_resume_pending(&self) -> bool {
        self.inner.experimental_npt_resume_pending()
    }
    fn validate_system(&self, system: &System) -> Result<(), String> {
        self.inner.validate_system(system)
    }
    fn capture_experimental_npt_checkpoint(
        &self,
        system: &System,
        input: &str,
        bundle: &str,
    ) -> Result<ExperimentalNptCheckpoint, String> {
        self.inner.capture_experimental_npt_checkpoint(system, input, bundle)
    }
    fn timestep_fs(&self) -> Option<f64> {
        self.inner.timestep_fs()
    }
    fn temperature_strategy(&self) -> TemperatureStrategy {
        self.inner.temperature_strategy()
    }
    fn degrees_of_freedom(&self, system: &System) -> DegreesOfFreedom {
        self.inner.degrees_of_freedom(system)
    }
    fn prefers_neighbor_list(&self) -> bool {
        self.inner.prefers_neighbor_list()
    }
    fn setup(&mut self, system: &mut System) {
        self.inner.setup(system);
    }
    fn propagate(&mut self, system: &mut System) {
        self.inner.propagate(system);
        let temperature = system.temperature();
        assert!(temperature.is_finite() && temperature > 0.0 && temperature < 1000.0);
        if let Some(trial) = self.inner.molecular_volume_trial() {
            let energy = trial.energy_change.map(|value| units::to(value, "kJ/mol").unwrap());
            writeln!(self.trials, "{}", json!({"step":system.step,"accepted":trial.accepted,
                "acceptance_uniform":trial.acceptance_uniform,"old_volume_nm3":trial.old_volume/1000.0,
                "proposed_volume_nm3":trial.proposed_volume/1000.0,"length_scale":trial.length_scale,
                "energy_change_kj_mol":energy,"cost":trial.cost})).unwrap();
            self.trials.flush().unwrap();
        }
    }
    fn finish(&mut self, system: &System) {
        self.inner.finish(system);
        self.trials.flush().unwrap();
        self.trials.get_ref().sync_all().unwrap();
    }
}
impl RecordedMd {
    fn new(inner: MolecularDynamics, path: &Path) -> Self {
        Self {
            inner,
            trials: BufWriter::new(
                OpenOptions::new().write(true).create_new(true).open(path).unwrap(),
            ),
        }
    }
}
impl Frames {
    fn new(path: &Path) -> Self {
        Self(BufWriter::new(
            OpenOptions::new().write(true).create_new(true).open(path).unwrap(),
        ))
    }
    fn frame(&mut self, system: &System) {
        let positions: Vec<[f64; 3]> = system
            .particles()
            .position
            .iter()
            .map(|p| std::array::from_fn(|i| p[i] / 10.0))
            .collect();
        let velocities: Vec<[f64; 3]> = system
            .particles()
            .velocity
            .iter()
            .map(|p| std::array::from_fn(|i| p[i] * 100.0))
            .collect();
        let cell = system.cell.lengths();
        writeln!(self.0, "{}", json!({"step":system.step,"time_ps":system.simulation_time_fs().unwrap()/1000.0,
            "temperature_k":system.temperature(),"positions_nm":positions,"velocities_nm_ps":velocities,
            "box_nm":[cell[0]/10.0,cell[1]/10.0,cell[2]/10.0]})).unwrap();
    }
}
impl Output for Frames {
    fn supports_experimental_npt_resume(&self) -> bool {
        true
    }
    fn setup(&mut self, system: &System) {
        self.frame(system);
    }
    fn write(&mut self, system: &System) {
        self.frame(system);
    }
    fn finish(&mut self, _: &System) {
        self.0.flush().unwrap();
        self.0.get_ref().sync_all().unwrap();
    }
}

fn sha(path: &Path) -> String {
    format!("{:x}", Sha256::digest(fs::read(path).unwrap()))
}

#[cfg(not(feature = "pme"))]
fn main() {
    panic!("requires pme");
}

#[cfg(feature = "pme")]
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 11, "topology coordinates frame frame-step kind output inspector input-digest bundle-digest mode");
    let expected_step: u64 = args[4].parse().unwrap();
    let kind = args[5].as_str();
    assert!(matches!((kind, expected_step), ("popc", 1000) | ("walp", 2010)));
    let out = Path::new(&args[6]);
    let inspector = Path::new(&args[7]);
    let input = &args[8];
    let bundle = &args[9];
    let (segment_steps, cadence) = match args[10].as_str() {
        "smoke" => (4, 2),
        "pilot" => (500, 100),
        _ => panic!("mode must be smoke or pilot"),
    };
    let mut initial = read_amber_with_nonbonded_options(
        &fs::read_to_string(&args[1]).unwrap(),
        &fs::read_to_string(&args[2]).unwrap(),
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
    )
    .unwrap();
    assert_eq!(initial.size(), if kind == "popc" { 32512 } else { 30976 });
    let frame: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&args[3]).unwrap()).unwrap();
    assert_eq!(frame["kind"], "geometry-frame-not-restart");
    assert_eq!(frame["step"], expected_step);
    let q: Vec<[f64; 3]> = serde_json::from_value(frame["positions_nm"].clone()).unwrap();
    let v: Vec<[f64; 3]> = serde_json::from_value(frame["velocities_nm_ps"].clone()).unwrap();
    let cell: [f64; 3] = serde_json::from_value(frame["box_nm"].clone()).unwrap();
    assert_eq!(q.len(), initial.size());
    assert_eq!(v.len(), initial.size());
    assert!(q.iter().chain(&v).flatten().all(|x| x.is_finite()));
    assert!(cell.iter().all(|x| x.is_finite() && *x > 2.0));
    initial.cell = UnitCell::ortho(cell[0] * 10.0, cell[1] * 10.0, cell[2] * 10.0);
    for (i, p) in initial.particles_mut().position.iter_mut().enumerate() {
        *p = Vector3D::new(q[i][0] * 10.0, q[i][1] * 10.0, q[i][2] * 10.0);
    }
    for (i, p) in initial.particles_mut().velocity.iter_mut().enumerate() {
        *p = Vector3D::new(v[i][0] / 100.0, v[i][1] / 100.0, v[i][2] / 100.0);
    }
    initial.enable_neighbor_list();
    let integrator =
        || VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    let barostat = |seed| {
        ExperimentalMolecularMonteCarloBarostat::new(
            303.15,
            units::from(1.0, "bar").unwrap(),
            100.0,
            4,
            MolecularVolumeCoupling::SemiIsotropic,
            seed,
        )
        .unwrap()
    };
    let mut md = MolecularDynamics::from_integrator(Box::new(integrator()));
    let thermostat_seed = if kind == "popc" { 20261202 } else { 20261203 };
    let barostat_seed = if kind == "popc" { 20261111 } else { 20261112 };
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(303.15, 100.0, thermostat_seed)));
    md.set_experimental_molecular_barostat(barostat(barostat_seed)).unwrap();
    let history1 = out.join("history-1.jsonl");
    let history2 = out.join("history-2.jsonl");
    let checkpoint1 = out.join("checkpoint-1.json");
    let checkpoint2 = out.join("checkpoint-2.json");
    let frames1 = out.join("frames-1.jsonl");
    let frames2 = out.join("frames-2.jsonl");
    let trials1 = out.join("trials-1.jsonl");
    let trials2 = out.join("trials-2.jsonl");
    let mut system = initial.clone();
    let mut first = Simulation::new(Box::new(RecordedMd::new(md, &trials1)));
    first.add_output(Box::new(ConstraintHistoryOutput::new(&history1).unwrap()));
    first.add_output_with_frequency(Box::new(Frames::new(&frames1)), cadence);
    first.run(&mut system, segment_steps);
    first
        .capture_experimental_npt_checkpoint(&system, input, bundle)
        .unwrap()
        .write_file_new(&checkpoint1)
        .unwrap();
    let saved = ExperimentalNptCheckpoint::read_file(&checkpoint1).unwrap();
    let (md, mut resumed) = MolecularDynamics::from_experimental_npt_checkpoint(
        &saved,
        initial,
        integrator(),
        CSVRThermostat::with_seed(303.15, 100.0, 99),
        barostat(99),
        input,
        bundle,
    )
    .unwrap();
    let mut second = Simulation::new(Box::new(RecordedMd::new(md, &trials2)));
    second.add_output(Box::new(ConstraintHistoryOutput::new(&history2).unwrap()));
    second.add_output_with_frequency(Box::new(Frames::new(&frames2)), cadence);
    second.run(&mut resumed, segment_steps);
    second
        .capture_experimental_npt_checkpoint(&resumed, input, bundle)
        .unwrap()
        .write_file_new(&checkpoint2)
        .unwrap();
    let split = segment_steps as u64;
    let manifest = json!({"schema_version":1,"input_sha256":input,"input_bundle_sha256":bundle,
        "inspector_sha256":sha(inspector),"timestep_fs":1.0,"frame_interval_steps":cadence,
        "pressure_interval_steps":4,"segments":[
        {"start_step":0,"end_step":split,"start_checkpoint_sha256":null,
         "history":{"path":"history-1.jsonl","sha256":sha(&history1)},
         "checkpoint":{"path":"checkpoint-1.json","sha256":sha(&checkpoint1)},
         "frames":{"path":"frames-1.jsonl","sha256":sha(&frames1)},
         "trials":{"path":"trials-1.jsonl","sha256":sha(&trials1)}},
        {"start_step":split,"end_step":2*split,"start_checkpoint_sha256":sha(&checkpoint1),
         "history":{"path":"history-2.jsonl","sha256":sha(&history2)},
         "checkpoint":{"path":"checkpoint-2.json","sha256":sha(&checkpoint2)},
         "frames":{"path":"frames-2.jsonl","sha256":sha(&frames2)},
         "trials":{"path":"trials-2.jsonl","sha256":sha(&trials2)}}]});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("manifest.json"))
        .unwrap();
    writeln!(file, "{manifest}").unwrap();
    file.sync_all().unwrap();
}
