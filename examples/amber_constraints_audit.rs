// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Report the number of degrees of freedom frozen by Amber hydrogen-bond
//! constraints. This is a diagnostic, not a validation of constraint targets.

use std::{env, fs};

use gumol_input::{read_amber, AmberOptions};
use gumol_sim::md::{ConstraintPolicy, Integrator, VelocityVerlet};

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(
        args.len(),
        3,
        "usage: amber_constraints_audit topology.prmtop coordinates.inpcrd"
    );
    let topology = fs::read_to_string(&args[1]).expect("read topology");
    let coordinates = fs::read_to_string(&args[2]).expect("read coordinates");
    let options = AmberOptions {
        cutoff: Some(10.0),
        ..AmberOptions::default()
    };
    let system = read_amber(&topology, &coordinates, &options).expect("load Amber system");
    let integrator =
        VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
    let three_atom_molecules = system.molecules().filter(|molecule| molecule.size() == 3).count();
    println!("atoms {}", system.size());
    println!("three_atom_molecules {three_atom_molecules}");
    println!("frozen_degrees {}", integrator.constrained_degrees_of_freedom(&system));
}
