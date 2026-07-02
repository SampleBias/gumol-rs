// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
#![allow(dead_code, clippy::needless_return)]

use gumol::energy::{LennardJones, PairInteraction};
use gumol::input::InteractionsInput;
use gumol::units;
use gumol::{Molecule, Particle, System, TrajectoryBuilder, UnitCell, Vector3D};
use std::path::Path;

use rand::{Rng, SeedableRng};
use rand_xorshift::XorShiftRng;

const LJ_SPACING: f64 = 3.4;
const LJ_CUTOFF: f64 = 8.5;

/// Homogeneous Lennard-Jones argon box with `n_atoms` particles on a cubic lattice.
pub fn make_lj_argon(n_atoms: usize) -> System {
    let side = ((n_atoms as f64).cbrt().ceil() as usize).max(1);
    let cell_length = side as f64 * LJ_SPACING + 5.0;
    let mut system = System::with_cell(UnitCell::cubic(cell_length));

    let mut count = 0;
    'outer: for i in 0..side {
        for j in 0..side {
            for k in 0..side {
                if count >= n_atoms {
                    break 'outer;
                }
                let position = Vector3D::new(
                    i as f64 * LJ_SPACING,
                    j as f64 * LJ_SPACING,
                    k as f64 * LJ_SPACING,
                );
                system.add_molecule(Molecule::new(Particle::with_position("Ar", position)));
                count += 1;
            }
        }
    }

    let lj = Box::new(LennardJones {
        sigma: units::from(3.4, "A").expect("sigma"),
        epsilon: units::from(1.0, "kJ/mol").expect("epsilon"),
    });
    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(lj, units::from(LJ_CUTOFF, "A").expect("cutoff")),
    );

    system
}

/// Neutral alternating-charge lattice for electrostatic scaling benchmarks.
pub fn make_charged_lattice(n_atoms: usize) -> System {
    let side = ((n_atoms as f64).cbrt().ceil() as usize).max(1);
    let spacing = 3.5;
    let cell_length = side as f64 * spacing + 5.0;
    let mut system = System::with_cell(UnitCell::cubic(cell_length));

    let mut count = 0;
    'outer: for i in 0..side {
        for j in 0..side {
            for k in 0..side {
                if count >= n_atoms {
                    break 'outer;
                }
                let position =
                    Vector3D::new(i as f64 * spacing, j as f64 * spacing, k as f64 * spacing);
                let mut particle = Particle::with_position("Ion", position);
                particle.charge = if count % 2 == 0 { 1.0 } else { -1.0 };
                system.add_molecule(Molecule::new(particle));
                count += 1;
            }
        }
    }

    system
}

pub const SCALING_SIZES: [usize; 4] = [500, 2000, 5000, 10000];

pub fn get_system(name: &str) -> System {
    let data = Path::new(file!()).parent().unwrap().join("..").join("data");

    let system = data.join(String::from(name) + ".pdb");
    let mut system = TrajectoryBuilder::new()
        .open(system)
        .and_then(|mut trajectory| trajectory.read())
        .unwrap();

    let interactions = data.join(String::from(name) + ".toml");
    InteractionsInput::new(interactions)
        .and_then(|input| input.read(&mut system))
        .unwrap();

    return system;
}

pub fn get_rng() -> XorShiftRng {
    XorShiftRng::from_seed([
        145, 59, 58, 50, 238, 182, 97, 28, 107, 149, 227, 40, 90, 109, 196, 129,
    ])
}

pub fn move_rigid_molecule(system: &System) -> (usize, Vec<Vector3D>) {
    let mut rng = get_rng();

    let molid = rng.gen_range(0..system.molecules().count());
    let molecule = system.molecule(molid);
    let delta = Vector3D::new(rng.gen(), rng.gen(), rng.gen());
    let mut positions = Vec::new();
    for position in molecule.particles().position {
        positions.push(position + delta);
    }

    return (molid, positions);
}

pub fn move_all_rigid_molecule(mut system: System) -> System {
    let mut rng = get_rng();

    for mut molecule in system.molecules_mut() {
        let delta = Vector3D::new(rng.gen(), rng.gen(), rng.gen());
        for position in molecule.particles_mut().position {
            *position += delta;
        }
    }

    return system;
}
