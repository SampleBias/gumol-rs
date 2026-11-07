// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Emit diagnostic results for the independently checked synthetic fixture.

use std::error::Error;
use std::fs;

use gumol_core::{Molecule, OpenMode, Particle, System, TrajectoryBuilder, UnitCell};
use gumol_sim::analysis::{
    fluctuation_frame, reference_frame, rmsf, scalars, ResolvedAnalysis, ResolvedFluctuation,
    ResolvedScalar, WholeMolecule,
};
use serde_json::{json, Value};

fn points(value: &Value) -> Result<Vec<[f64; 3]>, Box<dyn Error>> {
    Ok(value
        .as_array()
        .ok_or("expected coordinate array")?
        .iter()
        .map(|row| {
            let row = row.as_array().expect("coordinate row");
            [
                row[0].as_f64().unwrap(),
                row[1].as_f64().unwrap(),
                row[2].as_f64().unwrap(),
            ]
        })
        .collect())
}

fn arrays(positions: &[gumol_core::Vector3D]) -> Vec<[f64; 3]> {
    positions.iter().map(|v| [v[0], v[1], v[2]]).collect()
}

fn main() -> Result<(), Box<dyn Error>> {
    let path = std::env::args().nth(1).ok_or("fixture path required")?;
    let fixture: Value = serde_json::from_slice(&fs::read(path)?)?;
    let cell = fixture["cell"].as_array().ok_or("missing cell")?;
    let lengths = [
        cell[0].as_f64().unwrap(),
        cell[1].as_f64().unwrap(),
        cell[2].as_f64().unwrap(),
    ];
    let masses = fixture["masses"].as_array().ok_or("missing masses")?;
    let mut first = Particle::new("C");
    first.mass = masses[0].as_f64().unwrap();
    let mut molecule = Molecule::new(first);
    for mass in &masses[1..] {
        let mut particle = Particle::new("C");
        particle.mass = mass.as_f64().unwrap();
        molecule.push_unbonded(particle);
    }
    for pair in fixture["bonds"].as_array().ok_or("missing bonds")? {
        molecule.add_bond(pair[0].as_u64().unwrap() as usize, pair[1].as_u64().unwrap() as usize);
    }
    let mut system = System::with_cell(UnitCell::ortho(lengths[0], lengths[1], lengths[2]));
    system.add_molecule(molecule);
    let indices: Vec<_> = (0..masses.len()).collect();
    let policy =
        WholeMolecule::new(&system, &indices, fixture["max_bond_angstrom"].as_f64().unwrap())?;
    let fluctuation = ResolvedFluctuation {
        name: "rmsf".into(),
        selection: "all".into(),
        indices: indices.clone(),
    };
    let resolved = ResolvedAnalysis {
        selections: Default::default(),
        scalars: vec![
            ResolvedScalar::Rmsd {
                name: "rmsd".into(),
                indices: indices.clone(),
            },
            ResolvedScalar::Rg {
                name: "rg".into(),
                indices,
            },
        ],
        fluctuations: vec![fluctuation.clone()],
    };
    let temp = tempfile::tempdir()?;
    let trr = temp.path().join("fixture.trr");
    let mut writer = TrajectoryBuilder::new().mode(OpenMode::Write).open(&trr)?;
    let mut reference = None;
    let mut coordinates = Vec::new();
    let mut metrics = Vec::new();
    let mut fitted = Vec::new();
    for (step, frame) in fixture["frames"].as_array().ok_or("missing frames")?.iter().enumerate() {
        for (i, position) in points(&frame["wrapped"])?.iter().enumerate() {
            system.particles_mut().position[i] = (*position).into();
        }
        system.step = (step + 1) as u64;
        system.set_simulation_time_fs(Some((step + 1) as f64));
        writer.write(&system)?;
        let whole = policy.coordinates(&system)?;
        for (i, position) in whole.iter().enumerate() {
            system.particles_mut().position[i] = *position;
        }
        if reference.is_none() {
            reference = Some(reference_frame(&system));
        }
        let origin = reference.as_ref().unwrap();
        coordinates.push(arrays(&whole));
        metrics.push(scalars(&system, &resolved, origin)?);
        fitted.push(fluctuation_frame(&system, &fluctuation, origin)?);
    }
    drop(writer);
    let mut reader = chemfiles::Trajectory::open(&trr, 'r')?;
    let mut trr_coordinates = Vec::new();
    for _ in 0..reader.nsteps() {
        let mut frame = chemfiles::Frame::new();
        reader.read(&mut frame)?;
        for (i, position) in frame.positions().iter().enumerate() {
            system.particles_mut().position[i] = (*position).into();
        }
        trr_coordinates.push(arrays(&policy.coordinates(&system)?));
    }
    println!(
        "{}",
        json!({"coordinates":coordinates,"rmsd_rg":metrics,"rmsf":rmsf(&fitted)?,"trr_coordinates":trr_coordinates})
    );
    Ok(())
}
