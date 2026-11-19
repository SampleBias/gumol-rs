// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! PDB trajectory output round-trip and argon output-path regression (Dev 08).

use gumol::energy::{LennardJones, PairInteraction};
use gumol::input::Input;
use gumol::sim::output::{EnergyOutput, TrajectoryOutput};
use gumol::sim::{BoltzmannVelocities, InitVelocities, MolecularDynamics, Simulation};
use gumol::units;
use gumol::{Molecule, Particle, System, UnitCell, Vector3D};

use std::fs;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::Once;

static START: Once = Once::new();

fn count_pdb_atom_records(path: &Path) -> usize {
    let file = fs::File::open(path).unwrap_or_else(|err| panic!("open {}: {err}", path.display()));
    BufReader::new(file)
        .lines()
        .map(|line| line.expect("read line"))
        .filter(|line| line.starts_with("ATOM ") || line.starts_with("HETATM "))
        .count()
}

#[test]
fn pdb_output_round_trip_via_toml() {
    START.call_once(::env_logger::init);

    let fixture_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let temp = tempfile::tempdir().unwrap();
    fs::copy(fixture_dir.join("md-helium/helium.xyz"), temp.path().join("helium.xyz")).unwrap();
    let pdb_path = temp.path().join("trajectory.pdb");
    let output = toml::Value::String(pdb_path.to_string_lossy().into_owned()).to_string();
    let source = fs::read_to_string(fixture_dir.join("pdb-output/nve-helium.toml")).unwrap();
    assert!(source.contains("file = \"../md-helium/helium.xyz\""));
    assert!(source.contains("file = \"trajectory.pdb\""));
    let input = source
        .replace("file = \"../md-helium/helium.xyz\"", "file = \"helium.xyz\"")
        .replace("file = \"trajectory.pdb\"", &format!("file = {output}"));
    let input_path = temp.path().join("nve-helium.toml");
    fs::write(&input_path, input).unwrap();

    let mut config = Input::new(input_path).unwrap().read().unwrap();
    let n_atoms = config.system.size();
    assert!(n_atoms > 0);
    config.simulation.run(&mut config.system, config.nsteps);
    assert_eq!(
        count_pdb_atom_records(&pdb_path),
        n_atoms * config.nsteps,
        "expected one PDB frame per MD step at frequency=1"
    );
}

/// Short argon MD with trajectory + energy outputs (historical SIGFPE reproducer scope).
#[test]
fn argon_trajectory_output_short_run() {
    START.call_once(|| {});

    let dir = tempfile::tempdir().unwrap();
    let traj_path = dir.path().join("trajectory.xyz");
    let energy_path = dir.path().join("energy.dat");

    let mut system = System::with_cell(UnitCell::cubic(17.0));
    for i in 0..5 {
        for j in 0..5 {
            for k in 0..5 {
                let position = Vector3D::new(i as f64 * 3.4, j as f64 * 3.4, k as f64 * 3.4);
                system.add_molecule(Molecule::new(Particle::with_position("Ar", position)));
            }
        }
    }

    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(
            Box::new(LennardJones {
                sigma: units::from(3.4, "A").unwrap(),
                epsilon: units::from(1.0, "kJ/mol").unwrap(),
            }),
            units::from(8.5, "A").unwrap(),
        ),
    );

    let mut velocities = BoltzmannVelocities::new(units::from(300.0, "K").unwrap());
    velocities.seed(129);
    velocities.init(&mut system);

    let md = MolecularDynamics::new(units::from(1.0, "fs").unwrap());
    let mut simulation = Simulation::new(Box::new(md));
    simulation.add_output_with_frequency(Box::new(TrajectoryOutput::new(&traj_path).unwrap()), 10);
    simulation.add_output(Box::new(EnergyOutput::new(&energy_path).unwrap()));

    simulation.run(&mut system, 200);

    assert!(traj_path.exists());
    assert!(energy_path.exists());
    assert!(fs::metadata(&traj_path).unwrap().len() > 0);
}
