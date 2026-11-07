// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Compute fitted RMSF for already-imaged synthetic frames supplied as JSON.

use std::error::Error;
use std::io::{self, Read};

use gumol_core::{Molecule, Particle, System, UnitCell};
use gumol_sim::analysis::{fluctuation_frame, reference_frame, rmsf, ResolvedFluctuation};
use serde::Deserialize;
use serde_json::json;

#[derive(Deserialize)]
struct Probe {
    reference: Vec<[f64; 3]>,
    frames: Vec<Vec<[f64; 3]>>,
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut input = String::new();
    io::stdin().read_to_string(&mut input)?;
    let probe: Probe = serde_json::from_str(&input)?;
    if probe.reference.len() != 6
        || probe.frames.is_empty()
        || probe.frames.iter().any(|x| x.len() != 6)
    {
        return Err("expected six reference atoms and non-empty six-atom frames".into());
    }
    let mut system = System::with_cell(UnitCell::ortho(20.0, 20.0, 20.0));
    for pair in probe.reference.chunks(2) {
        let mut first = Particle::with_position("C", pair[0].into());
        first.mass = 12.0;
        let mut molecule = Molecule::new(first);
        let mut second = Particle::with_position("C", pair[1].into());
        second.mass = 12.0;
        molecule.add_particle_bonded_to(0, second);
        system.add_molecule(molecule);
    }
    let reference = reference_frame(&system);
    let selection = ResolvedFluctuation {
        name: "rmsf".into(),
        selection: "all".into(),
        indices: (0..6).collect(),
    };
    let mut fitted = Vec::new();
    for frame in &probe.frames {
        for (index, position) in frame.iter().enumerate() {
            system.particles_mut().position[index] = (*position).into();
        }
        fitted.push(fluctuation_frame(&system, &selection, &reference)?);
    }
    println!("{}", json!({"rmsf_angstrom": rmsf(&fitted)?}));
    Ok(())
}
