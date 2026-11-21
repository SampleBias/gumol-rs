// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Evaluate the configured Amber system at its input coordinates, without propagation.

use gumol_core::sys::compute::Forces;
use gumol_core::units;
use gumol_input::Input;
use std::error::Error;
use std::io::{BufWriter, Write};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args_os().skip(1);
    let config = args.next().ok_or("expected an Amber input TOML")?;
    let output = args.next().ok_or("expected a new force output path")?;
    if args.next().is_some() {
        return Err("expected only an input and output path".into());
    }
    let mut system = Input::new(config)?.validate()?.system;
    if system.coulomb_potential().is_none() {
        return Err("this comparison requires an Amber Coulomb solver".into());
    }
    let kj = units::to(1.0, "kJ/mol")?;
    let force_unit = units::to(1.0, "kJ/mol/nm")?;
    system.enable_neighbor_list();
    let energy = system.energy_evaluator();
    let bonded = kj * (energy.bonds() + energy.angles() + energy.dihedrals());
    let lj = kj * (energy.pairs() + energy.pairs_tail());
    let mut forces = Vec::new();
    Forces.compute_without_coulomb(&system, &mut forces);
    // Release the short-range pair list before PME allocates its own list.
    system.clear_neighbor_list();
    let coulomb = system.coulomb_potential().unwrap();
    let electrostatic = kj * coulomb.energy(&system);
    coulomb.forces(&system, &mut forces);
    if ![bonded, lj, electrostatic].iter().all(|v| v.is_finite())
        || forces.iter().any(|force| (0..3).any(|i| !force[i].is_finite()))
    {
        return Err("nonfinite energy or force".into());
    }
    let mut file = BufWriter::new(std::fs::File::create_new(output)?);
    for f in &forces {
        writeln!(
            file,
            "{:.9} {:.9} {:.9}",
            f[0] * force_unit,
            f[1] * force_unit,
            f[2] * force_unit
        )?;
    }
    file.flush()?;
    println!(
        "{}",
        serde_json::json!({
            "atoms": forces.len(), "bonded_kJ_mol": bonded, "lj_kJ_mol": lj,
            "coulomb_kJ_mol": electrostatic, "potential_kJ_mol": bonded + lj + electrostatic
        })
    );
    Ok(())
}
