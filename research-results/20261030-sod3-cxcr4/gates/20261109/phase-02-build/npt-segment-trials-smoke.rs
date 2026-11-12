// Gumol — BSD license
//! Small constrained-system output and checkpoint segment audit fixture.
use gumol_core::{
    consts::K_BOLTZMANN, units, DegreesOfFreedom, Harmonic, Molecule, Particle, System, UnitCell,
    Vector3D,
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

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected existing output directory and checkpoint inspector");
    let out = Path::new(&args[1]);
    let inspector = Path::new(&args[2]);
    const INPUT: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
    const BUNDLE: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
    let mut initial = System::with_cell(UnitCell::cubic(10.0));
    for x in [1.0, 5.0] {
        let mut a = Particle::with_position("C", Vector3D::new(x, 1.0, 1.0));
        a.mass = 12.0;
        let mut b = Particle::with_position("H", Vector3D::new(x + 1.0, 1.0, 1.0));
        b.mass = 1.0;
        b.velocity = Vector3D::new(0.0, 0.01, 0.0);
        let mut molecule = Molecule::new(a);
        molecule.add_particle_bonded_to(0, b);
        initial.add_molecule(molecule);
    }
    initial.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
    let integrator =
        || VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    let barostat = |seed| {
        ExperimentalMolecularMonteCarloBarostat::new(
            300.0,
            K_BOLTZMANN * 300.0 / 50.0,
            100.0,
            2,
            MolecularVolumeCoupling::SemiIsotropic,
            seed,
        )
        .unwrap()
    };
    let mut md = MolecularDynamics::from_integrator(Box::new(integrator()));
    md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 17)));
    md.set_experimental_molecular_barostat(barostat(19)).unwrap();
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
    first.add_output(Box::new(Frames::new(&frames1)));
    first.run(&mut system, 5);
    first
        .capture_experimental_npt_checkpoint(&system, INPUT, BUNDLE)
        .unwrap()
        .write_file_new(&checkpoint1)
        .unwrap();
    let saved = ExperimentalNptCheckpoint::read_file(&checkpoint1).unwrap();
    let (md, mut resumed) = MolecularDynamics::from_experimental_npt_checkpoint(
        &saved,
        initial,
        integrator(),
        CSVRThermostat::with_seed(300.0, 100.0, 99),
        barostat(99),
        INPUT,
        BUNDLE,
    )
    .unwrap();
    let mut second = Simulation::new(Box::new(RecordedMd::new(md, &trials2)));
    second.add_output(Box::new(ConstraintHistoryOutput::new(&history2).unwrap()));
    second.add_output(Box::new(Frames::new(&frames2)));
    second.run(&mut resumed, 3);
    second
        .capture_experimental_npt_checkpoint(&resumed, INPUT, BUNDLE)
        .unwrap()
        .write_file_new(&checkpoint2)
        .unwrap();
    let manifest = json!({"schema_version":1,"input_sha256":INPUT,"input_bundle_sha256":BUNDLE,
        "inspector_sha256":sha(inspector),"timestep_fs":1.0,"frame_interval_steps":1,
        "pressure_interval_steps":2,"segments":[
        {"start_step":0,"end_step":5,"start_checkpoint_sha256":null,
         "history":{"path":"history-1.jsonl","sha256":sha(&history1)},
         "checkpoint":{"path":"checkpoint-1.json","sha256":sha(&checkpoint1)},
         "frames":{"path":"frames-1.jsonl","sha256":sha(&frames1)},
         "trials":{"path":"trials-1.jsonl","sha256":sha(&trials1)}},
        {"start_step":5,"end_step":8,"start_checkpoint_sha256":sha(&checkpoint1),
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
