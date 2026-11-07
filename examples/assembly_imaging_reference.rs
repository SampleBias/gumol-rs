// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Emit assembly-imaging diagnostics for independently evaluated fixtures.

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;

use gumol_core::{Molecule, Particle, System, UnitCell, Vector3D};
use gumol_sim::analysis::{
    reference_frame, scalars, AnchoredAssembly, AssemblyLink, ResolvedAnalysis, ResolvedScalar,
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
    let offset = point(&fixture["bond_offset"]);
    let mut outcomes = Vec::new();
    for case in fixture["cases"].as_array().ok_or("missing cases")? {
        let mut system = System::with_cell(UnitCell::ortho(lengths[0], lengths[1], lengths[2]));
        for (i, anchor) in case["anchors"].as_array().ok_or("missing anchors")?.iter().enumerate() {
            let anchor = point(anchor);
            let mut first = Particle::with_position("C", anchor.into());
            first.mass = 12.0 + i as f64;
            let mut second = Particle::with_position(
                "C",
                [
                    (anchor[0] + offset[0]).rem_euclid(lengths[0]),
                    (anchor[1] + offset[1]).rem_euclid(lengths[1]),
                    (anchor[2] + offset[2]).rem_euclid(lengths[2]),
                ]
                .into(),
            );
            second.mass = 14.0 + i as f64;
            let mut molecule = Molecule::new(first);
            molecule.add_particle_bonded_to(0, second);
            system.add_molecule(molecule);
        }
        let members: Vec<_> = case["members"]
            .as_array()
            .unwrap()
            .iter()
            .map(|i| i.as_u64().unwrap() as usize)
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
        let original = system.particles().position.to_vec();
        let coordinates = AnchoredAssembly::new(
            &system,
            case["root"].as_u64().unwrap() as usize,
            &members,
            &links,
            fixture["max_bond"].as_f64().unwrap(),
        )
        .and_then(|policy| policy.coordinates(&system));
        let source_unchanged = original == system.particles().position;
        let result = match coordinates {
            Ok(coordinates) => {
                for (atom, &position) in coordinates.iter().enumerate() {
                    system.particles_mut().position[atom] = position;
                }
                let mut indices: Vec<_> =
                    members.iter().flat_map(|atom| [atom / 2 * 2, atom / 2 * 2 + 1]).collect();
                indices.sort_unstable();
                let resolved = ResolvedAnalysis {
                    selections: BTreeMap::new(),
                    scalars: vec![ResolvedScalar::Rg {
                        name: "rg".into(),
                        indices,
                    }],
                    fluctuations: Vec::new(),
                };
                let values = scalars(&system, &resolved, &reference_frame(&system))?;
                let arrays: Vec<_> =
                    coordinates.iter().map(|p: &Vector3D| [p[0], p[1], p[2]]).collect();
                json!({"outcome":"accept", "coordinates":arrays, "rg":values[0]})
            }
            Err(error) => json!({"outcome":"reject", "error":error.to_string()}),
        };
        outcomes
            .push(json!({"id":case["id"], "source_unchanged":source_unchanged, "result":result}));
    }
    println!("{}", json!({"cases":outcomes}));
    Ok(())
}
