// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Emit coordinates and observables for the GROMACS assembly fixture.

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;

use gumol_core::{Molecule, Particle, System, UnitCell, Vector3D};
use gumol_sim::analysis::{
    fluctuation_frame, reference_frame, rmsf, scalars, AnchoredAssembly, AssemblyLink,
    ResolvedAnalysis, ResolvedFluctuation, ResolvedScalar,
};
use serde_json::{json, Value};

fn point(value: &Value) -> [f64; 3] {
    [
        value[0].as_f64().unwrap(),
        value[1].as_f64().unwrap(),
        value[2].as_f64().unwrap(),
    ]
}

fn main() -> Result<(), Box<dyn Error>> {
    let path = std::env::args().nth(1).ok_or("fixture path required")?;
    let fixture: Value = serde_json::from_slice(&fs::read(path)?)?;
    let lengths = point(&fixture["cell"]);
    let mass = fixture["mass"].as_f64().ok_or("missing mass")?;
    let mut outcomes = Vec::new();
    for case in fixture["cases"].as_array().ok_or("missing cases")? {
        let frames = case["frames"].as_array().ok_or("missing frames")?;
        let first = frames[0].as_array().ok_or("missing positions")?;
        if first.len() % 2 != 0 {
            return Err("fixture requires two atoms per component".into());
        }
        let mut system = System::with_cell(UnitCell::ortho(lengths[0], lengths[1], lengths[2]));
        for pair in first.chunks(2) {
            let mut a = Particle::with_position("C", point(&pair[0]).into());
            let mut b = Particle::with_position("C", point(&pair[1]).into());
            a.mass = mass;
            b.mass = mass;
            let mut molecule = Molecule::new(a);
            molecule.add_particle_bonded_to(0, b);
            system.add_molecule(molecule);
        }
        let members: Vec<_> = case["members"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_u64().unwrap() as usize)
            .collect();
        let links: Vec<_> = case["links"]
            .as_array()
            .unwrap()
            .iter()
            .map(|link| AssemblyLink {
                first_atom: link[0].as_u64().unwrap() as usize,
                second_atom: link[1].as_u64().unwrap() as usize,
                max_distance: link[2].as_f64().unwrap(),
            })
            .collect();
        let policy = AnchoredAssembly::new(
            &system,
            case["root"].as_u64().unwrap() as usize,
            &members,
            &links,
            fixture["max_bond"].as_f64().unwrap(),
        )?;
        let indices: Vec<_> = (0..system.size()).collect();
        let fluctuation = ResolvedFluctuation {
            name: "rmsf".into(),
            selection: "all".into(),
            indices: indices.clone(),
        };
        let resolved = ResolvedAnalysis {
            selections: BTreeMap::new(),
            scalars: vec![
                ResolvedScalar::Rg {
                    name: "rg".into(),
                    indices: indices.clone(),
                },
                ResolvedScalar::Rmsd {
                    name: "rmsd".into(),
                    indices,
                },
            ],
            fluctuations: vec![fluctuation.clone()],
        };
        let mut reference = None;
        let mut images = Vec::new();
        let mut metrics = Vec::new();
        let mut fitted = Vec::new();
        for frame in frames {
            let positions = frame.as_array().ok_or("invalid frame")?;
            if positions.len() != system.size() {
                return Err("incorrect frame size".into());
            }
            for (index, value) in positions.iter().enumerate() {
                system.particles_mut().position[index] = point(value).into();
            }
            let before = system.particles().position.to_vec();
            let coordinates = policy.coordinates(&system)?;
            if system.particles().position != before {
                return Err("assembly policy modified its input".into());
            }
            for (index, &position) in coordinates.iter().enumerate() {
                system.particles_mut().position[index] = position;
            }
            let origin = reference.get_or_insert_with(|| reference_frame(&system));
            metrics.push(scalars(&system, &resolved, origin)?);
            fitted.push(fluctuation_frame(&system, &fluctuation, origin)?);
            images.push(
                coordinates.iter().map(|p: &Vector3D| [p[0], p[1], p[2]]).collect::<Vec<_>>(),
            );
        }
        outcomes.push(
            json!({"id":case["id"],"coordinates":images,"rg_rmsd":metrics,"rmsf":rmsf(&fitted)?}),
        );
    }
    println!("{}", json!({"cases":outcomes}));
    Ok(())
}
