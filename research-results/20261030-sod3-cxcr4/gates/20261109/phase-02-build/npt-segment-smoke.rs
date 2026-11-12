// Gumol — BSD license
//! Small constrained-system output and checkpoint segment audit fixture.
use gumol_core::{consts::K_BOLTZMANN, Harmonic, Molecule, Particle, System, UnitCell, Vector3D};
use gumol_sim::md::{
    CSVRThermostat, ConstraintPolicy, ExperimentalMolecularMonteCarloBarostat, MolecularDynamics,
    MolecularVolumeCoupling, VelocityVerlet,
};
use gumol_sim::output::ConstraintHistoryOutput;
use gumol_sim::{recovery::ExperimentalNptCheckpoint, Simulation};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{env, fs, fs::OpenOptions, io::Write, path::Path};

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
    let mut system = initial.clone();
    let mut first = Simulation::new(Box::new(md));
    first.add_output(Box::new(ConstraintHistoryOutput::new(&history1).unwrap()));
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
    let mut second = Simulation::new(Box::new(md));
    second.add_output(Box::new(ConstraintHistoryOutput::new(&history2).unwrap()));
    second.run(&mut resumed, 3);
    second
        .capture_experimental_npt_checkpoint(&resumed, INPUT, BUNDLE)
        .unwrap()
        .write_file_new(&checkpoint2)
        .unwrap();
    let manifest = json!({"schema_version":1,"input_sha256":INPUT,"input_bundle_sha256":BUNDLE,
        "inspector_sha256":sha(inspector),"timestep_fs":1.0,"segments":[
        {"start_step":0,"end_step":5,"start_checkpoint_sha256":null,
         "history":{"path":"history-1.jsonl","sha256":sha(&history1)},
         "checkpoint":{"path":"checkpoint-1.json","sha256":sha(&checkpoint1)}},
        {"start_step":5,"end_step":8,"start_checkpoint_sha256":sha(&checkpoint1),
         "history":{"path":"history-2.jsonl","sha256":sha(&history2)},
         "checkpoint":{"path":"checkpoint-2.json","sha256":sha(&checkpoint2)}}]});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("manifest.json"))
        .unwrap();
    writeln!(file, "{manifest}").unwrap();
    file.sync_all().unwrap();
}
