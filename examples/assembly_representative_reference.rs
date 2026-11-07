// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Emit images and observables for larger synthetic assembly fixtures.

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

fn raw_positions(
    centers: &[[f64; 3]],
    offsets: &[[f64; 3]],
    deformations: &[[f64; 3]],
    translation: [f64; 3],
    lengths: [f64; 3],
    step: usize,
) -> Vec<[f64; 3]> {
    let mut positions = Vec::new();
    for center in centers {
        for (offset, deformation) in offsets.iter().zip(deformations) {
            let mut position = [0.0; 3];
            for axis in 0..3 {
                position[axis] = (center[axis]
                    + offset[axis]
                    + step as f64 * (translation[axis] + deformation[axis]))
                    .rem_euclid(lengths[axis]);
            }
            positions.push(position);
        }
    }
    positions
}

fn main() -> Result<(), Box<dyn Error>> {
    let path = std::env::args().nth(1).ok_or("fixture path required")?;
    let fixture: Value = serde_json::from_slice(&fs::read(path)?)?;
    let lengths = point(&fixture["cell"]);
    let translation = point(&fixture["translation_per_frame"]);
    let offsets: Vec<_> = fixture["local_offsets"].as_array().unwrap().iter().map(point).collect();
    let deformations: Vec<_> =
        fixture["deformation_per_frame"].as_array().unwrap().iter().map(point).collect();
    if offsets.len() != 4 || deformations.len() != 4 {
        return Err("fixture requires four atoms per component".into());
    }
    let frame_count = fixture["frame_count"].as_u64().unwrap() as usize;
    let mut outcomes = Vec::new();
    for case in fixture["cases"].as_array().ok_or("missing cases")? {
        let centers: Vec<_> = case["centers"].as_array().unwrap().iter().map(point).collect();
        let initial = raw_positions(&centers, &offsets, &deformations, translation, lengths, 0);
        let mut system = System::with_cell(UnitCell::ortho(lengths[0], lengths[1], lengths[2]));
        let mass = fixture["mass"].as_f64().unwrap();
        for component in initial.chunks(4) {
            let mut first = Particle::with_position("C", component[0].into());
            first.mass = mass;
            let mut molecule = Molecule::new(first);
            for (local, &position) in component.iter().enumerate().skip(1) {
                let mut particle = Particle::with_position("C", position.into());
                particle.mass = mass;
                molecule.add_particle_bonded_to(local - 1, particle);
            }
            system.add_molecule(molecule);
        }
        let members: Vec<_> = (0..centers.len()).map(|index| index * 4).collect();
        let links: Vec<_> = members
            .iter()
            .skip(1)
            .map(|&atom| AssemblyLink {
                first_atom: 0,
                second_atom: atom,
                max_distance: fixture["max_link"].as_f64().unwrap(),
            })
            .collect();
        let policy = AnchoredAssembly::new(
            &system,
            0,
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
        let mut origin = None;
        let mut raw = Vec::new();
        let mut images = Vec::new();
        let mut metrics = Vec::new();
        let mut fitted = Vec::new();
        for step in 0..frame_count {
            let positions =
                raw_positions(&centers, &offsets, &deformations, translation, lengths, step);
            for (index, &position) in positions.iter().enumerate() {
                system.particles_mut().position[index] = position.into();
            }
            let before = system.particles().position.to_vec();
            let coordinates = policy.coordinates(&system)?;
            if system.particles().position != before {
                return Err("assembly policy modified the source frame".into());
            }
            for (index, &position) in coordinates.iter().enumerate() {
                system.particles_mut().position[index] = position;
            }
            let reference = origin.get_or_insert_with(|| reference_frame(&system));
            metrics.push(scalars(&system, &resolved, reference)?);
            fitted.push(fluctuation_frame(&system, &fluctuation, reference)?);
            images.push(
                coordinates.iter().map(|p: &Vector3D| [p[0], p[1], p[2]]).collect::<Vec<_>>(),
            );
            raw.push(positions);
        }
        outcomes.push(json!({"id":case["id"],"raw_frames":raw,"coordinates":images,"rg_rmsd":metrics,"rmsf":rmsf(&fitted)?}));
    }
    println!("{}", json!({"cases":outcomes}));
    Ok(())
}
