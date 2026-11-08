// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Evaluate a declared, neutral five-atom bonded fixture for reference checks.

use std::error::Error;
use std::fs;

use gumol_core::units;
use gumol_core::{Harmonic, Molecule, Particle, System, Torsion, UnitCell, Vector3D};
use serde_json::{json, Value};

fn number(value: &Value) -> Result<f64, Box<dyn Error>> {
    let value = value.as_f64().ok_or("expected numeric fixture value")?;
    if !value.is_finite() {
        return Err("non-finite fixture value".into());
    }
    Ok(value)
}

fn indices<const N: usize>(value: &Value) -> Result<[usize; N], Box<dyn Error>> {
    let values = value.as_array().ok_or("expected atom indices")?;
    if values.len() != N {
        return Err("wrong number of atom indices".into());
    }
    let mut result = [0; N];
    for (destination, value) in result.iter_mut().zip(values) {
        *destination = usize::try_from(value.as_u64().ok_or("invalid atom index")?)?;
        if *destination >= 5 {
            return Err("atom index outside fixture".into());
        }
    }
    Ok(result)
}

fn main() -> Result<(), Box<dyn Error>> {
    let path = std::env::args().nth(1).ok_or("fixture path required")?;
    let fixture: Value = serde_json::from_slice(&fs::read(path)?)?;
    if fixture["schema_version"] != 1 {
        return Err("unsupported fixture version".into());
    }
    let cell = number(&fixture["cell_nm"])? * 10.0;
    let mass = number(&fixture["mass_dalton"])?;
    let energy_unit = units::from(1.0, "kJ/mol")?;
    let mut results = Vec::new();
    for frame in fixture["frames_nm"].as_array().ok_or("missing frames")? {
        let positions = frame.as_array().ok_or("invalid frame")?;
        if positions.len() != 5 {
            return Err("fixture must contain exactly five atoms".into());
        }
        let mut molecule = Molecule::new(Particle::new("C"));
        for index in 1..5 {
            molecule.add_particle_bonded_to(index - 1, Particle::new("C"));
        }
        let mut system = System::with_cell(UnitCell::cubic(cell));
        system.add_molecule(molecule);
        for (index, point) in positions.iter().enumerate() {
            let coordinates = point.as_array().ok_or("invalid position")?;
            if coordinates.len() != 3 {
                return Err("invalid position shape".into());
            }
            system.particles_mut().position[index] = Vector3D::new(
                10.0 * number(&coordinates[0])?,
                10.0 * number(&coordinates[1])?,
                10.0 * number(&coordinates[2])?,
            );
            system.particles_mut().mass[index] = mass;
        }
        let bonds = fixture["bonds"].as_array().ok_or("missing bonds")?;
        if bonds.len() != 4 {
            return Err("wrong bond count".into());
        }
        for bond in bonds {
            let [a, b] = indices::<2>(&bond["atoms"])?;
            system.set_indexed_bond_potential(
                a,
                b,
                Box::new(Harmonic {
                    x0: 10.0 * number(&bond["length_nm"])?,
                    k: number(&bond["k_kj_mol_nm2"])? * energy_unit / 100.0,
                }),
            );
        }
        let angle = &fixture["angle"];
        let [a, b, c] = indices::<3>(&angle["atoms"])?;
        system.set_indexed_angle_potential(
            a,
            b,
            c,
            Box::new(Harmonic {
                x0: number(&angle["radians"])?,
                k: number(&angle["k_kj_mol_rad2"])? * energy_unit,
            }),
        );
        let torsion = &fixture["torsion"];
        let [a, b, c, d] = indices::<4>(&torsion["atoms"])?;
        system.set_indexed_dihedral_potential(
            a,
            b,
            c,
            d,
            Box::new(Torsion {
                delta: number(&torsion["phase_radians"])?,
                n: usize::try_from(
                    torsion["multiplicity"].as_u64().ok_or("invalid multiplicity")?,
                )?,
                k: number(&torsion["k_kj_mol"])? * energy_unit,
            }),
        );
        let evaluator = system.energy_evaluator();
        let components = json!({
            "bond": units::to(evaluator.bonds(), "kJ/mol")?,
            "angle": units::to(evaluator.angles(), "kJ/mol")?,
            "torsion": units::to(evaluator.dihedrals(), "kJ/mol")?,
        });
        let forces = system
            .forces()
            .iter()
            .map(|force| {
                [
                    units::to(force[0], "kJ/mol/nm").unwrap(),
                    units::to(force[1], "kJ/mol/nm").unwrap(),
                    units::to(force[2], "kJ/mol/nm").unwrap(),
                ]
            })
            .collect::<Vec<_>>();
        results.push(json!({"energies_kj_mol":components,"forces_kj_mol_nm":forces}));
    }
    println!("{}", json!({"schema_version":1,"frames":results}));
    Ok(())
}
