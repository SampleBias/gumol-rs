// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Neighbor-list consistency and auto-enable regression tests (Dev 08 / Dev 03).

use approx::assert_relative_eq;
use gumol::energy::{LennardJones, PairInteraction};
use gumol::sim::{MolecularDynamics, Simulation};
use gumol::sys::compute::{Compute, Forces};
use gumol::sys::NeighborList;
use gumol::units;
use gumol::{Molecule, Particle, System, UnitCell, Vector3D};

fn lj_lattice(n_side: usize, spacing: f64, cell_length: f64, cutoff: f64) -> System {
    let mut system = System::with_cell(UnitCell::cubic(cell_length));
    let n = n_side * n_side * n_side;
    for i in 0..n {
        let x = (i % n_side) as f64 * spacing;
        let y = ((i / n_side) % n_side) as f64 * spacing;
        let z = (i / (n_side * n_side)) as f64 * spacing;
        let mut particle = Particle::new("Ar");
        particle.position = Vector3D::new(x, y, z);
        system.add_molecule(Molecule::new(particle));
    }

    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(
            Box::new(LennardJones {
                epsilon: units::from(1.0, "kJ/mol").unwrap(),
                sigma: units::from(3.0, "A").unwrap(),
            }),
            cutoff,
        ),
    );
    system
}

fn assert_forces_agree(system: &System, cutoff: f64) {
    let mut with_nl = system.clone();
    with_nl.set_neighbor_list(NeighborList::new(cutoff));
    with_nl.update_neighbor_list();

    let mut without_nl = system.clone();
    without_nl.clear_neighbor_list();

    let forces_direct = Forces.compute(&without_nl);
    let forces_nl = Forces.compute(&with_nl);

    for (direct, nl) in forces_direct.iter().zip(forces_nl.iter()) {
        assert_relative_eq!(direct[0], nl[0], epsilon = 1e-10);
        assert_relative_eq!(direct[1], nl[1], epsilon = 1e-10);
        assert_relative_eq!(direct[2], nl[2], epsilon = 1e-10);
    }
}

/// F1: NL force path matches O(N²) fallback (guards Newton's-third-law refactor).
#[test]
fn lj_forces_neighbor_list_matches_direct() {
    assert_forces_agree(&lj_lattice(3, 3.0, 20.0, 10.0), 10.0);
    assert_forces_agree(&lj_lattice(5, 2.5, 30.0, 12.0), 12.0);
}

/// F9: displacement beyond half the skin between rebuilds triggers a rebuild.
#[test]
fn skin_displacement_triggers_neighbor_list_rebuild() {
    let mut system = System::with_cell(UnitCell::cubic(100.0));
    for pos in [Vector3D::new(0.0, 0.0, 0.0), Vector3D::new(5.0, 0.0, 0.0)] {
        let mut particle = Particle::new("Ar");
        particle.position = pos;
        system.add_molecule(Molecule::new(particle));
    }
    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(
            Box::new(LennardJones {
                epsilon: units::from(1.0, "kJ/mol").unwrap(),
                sigma: units::from(3.0, "A").unwrap(),
            }),
            10.0,
        ),
    );

    let mut nl = NeighborList::with_update_frequency(10.0, 1000);
    nl.update(&system);
    let pairs_before = nl.npairs();
    assert!(pairs_before > 0);

    // Skin is 30% of cutoff (= 3.0 Å); rebuild when max displacement > 1.5 Å.
    system.particles_mut().position[0] = Vector3D::new(2.0, 0.0, 0.0);
    system.step = 1;
    nl.update(&system);

    assert!(
        nl.max_displacement() <= nl.cutoff() * 0.3 * 0.5 + 1e-10,
        "displacement tracker should reset after rebuild"
    );
    assert_eq!(nl.npairs(), pairs_before);
    assert!(
        !nl.needs_update(1),
        "list rebuilt at step 1 should not immediately need another rebuild"
    );
}

/// Auto-enable neighbor list for N ≥ 500 and keep forces consistent with the direct path.
#[test]
fn auto_neighbor_list_large_system() {
    let cutoff = 10.0;
    let system = lj_lattice(8, 2.5, 30.0, cutoff);
    assert!(system.size() >= 500);
    assert!(system.neighbor_list().is_none());

    let md = MolecularDynamics::new(units::from(1.0, "fs").unwrap());
    let mut simulation = Simulation::new(Box::new(md));
    let mut running = system.clone();

    // One setup step via run(0): enables NL without propagating.
    simulation.run(&mut running, 0);

    assert!(
        running.neighbor_list().is_some(),
        "Simulation should auto-enable a neighbor list for {} atoms",
        running.size()
    );

    assert_forces_agree(&running, cutoff);
}

fn pair_at(distance: f64) -> System {
    let mut system = System::with_cell(UnitCell::cubic(60.0));
    for x in [0.0, distance] {
        system
            .add_molecule(Molecule::new(Particle::with_position("Ar", Vector3D::new(x, 0.0, 0.0))));
    }
    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.0,
                epsilon: 1.0,
            }),
            10.0,
        ),
    );
    system.enable_neighbor_list();
    system
}

fn compare_current_list(system: &System) {
    let mut direct = system.clone();
    direct.clear_neighbor_list();
    for (a, b) in system.forces().iter().zip(direct.forces()) {
        for axis in 0..3 {
            assert_relative_eq!(a[axis], b[axis], epsilon = 1e-10, max_relative = 1e-10);
        }
    }
    assert_relative_eq!(system.potential_energy(), direct.potential_energy(), epsilon = 1e-10);
    assert_relative_eq!(system.virial().trace(), direct.virial().trace(), epsilon = 1e-10);
}

#[test]
fn force_scratch_is_safe_for_nested_parallel_simulations() {
    use rayon::prelude::*;
    let system = pair_at(4.0);
    let expected = system.forces();
    (0..128).into_par_iter().for_each(|_| {
        let actual = system.forces();
        for (a, b) in actual.iter().zip(&expected) {
            assert_relative_eq!(a[0], b[0], epsilon = 1e-12);
        }
    });
}

#[test]
fn unbounded_potential_disables_a_finite_neighbor_list() {
    let mut system = pair_at(20.0);
    system.cell = UnitCell::infinite();
    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.0,
                epsilon: 1.0,
            }),
            f64::INFINITY,
        ),
    );
    system.update_neighbor_list();
    assert!(system.neighbor_list().is_none());
    assert!(system.forces()[0].norm() > 0.0);
}

#[test]
fn pair_entering_cutoff_is_retained_between_rebuilds() {
    let mut system = pair_at(10.1);
    let generation = system.neighbor_list().unwrap().generation();
    system.particles_mut().position[1][0] = 9.9;
    system.step = 1;
    system.update_neighbor_list();
    assert_eq!(system.neighbor_list().unwrap().generation(), generation);
    assert!(system.forces()[0].norm() > 0.0);
    compare_current_list(&system);
}

#[test]
fn cell_and_cutoff_changes_invalidate_neighbors() {
    let mut system = pair_at(20.0);
    let generation = system.neighbor_list().unwrap().generation();
    system.cell = UnitCell::cubic(29.0);
    system.update_neighbor_list();
    assert_ne!(system.neighbor_list().unwrap().generation(), generation);
    compare_current_list(&system);

    system.cell = UnitCell::cubic(60.0);
    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::new(
            Box::new(LennardJones {
                sigma: 3.0,
                epsilon: 1.0,
            }),
            25.0,
        ),
    );
    system.update_neighbor_list();
    assert_eq!(system.neighbor_list().unwrap().cutoff(), 25.0);
    compare_current_list(&system);
}

#[test]
fn periodic_unwrapped_positions_use_the_same_cell_partition() {
    let mut system = lj_lattice(6, 8.0, 53.0, 10.0);
    // Different periodic images must not affect neighbor membership.
    for (i, p) in system.particles_mut().position.iter_mut().enumerate() {
        p[0] += 53.0 * (i % 5) as f64;
        p[1] -= 53.0 * (i % 3) as f64;
    }
    system.enable_neighbor_list();
    compare_current_list(&system);
    let nl = system.neighbor_list().unwrap();
    let (offsets, neighbors) = nl.adjacency();
    assert_eq!(offsets.len(), system.size() + 1);
    assert_eq!(neighbors.len(), 2 * nl.npairs());
}

#[test]
fn verlet_rebuilds_after_drift_before_evaluating_forces() {
    use gumol_sim::md::{Integrator, VelocityVerlet};
    let mut listed = pair_at(14.0);
    listed.particles_mut().velocity[1][0] = -5.0;
    let mut direct = listed.clone();
    direct.clear_neighbor_list();
    let mut a = VelocityVerlet::new(1.0);
    let mut b = VelocityVerlet::new(1.0);
    a.setup(&mut listed);
    b.setup(&mut direct);
    a.integrate(&mut listed);
    b.integrate(&mut direct);
    for i in 0..2 {
        for axis in 0..3 {
            assert_relative_eq!(
                listed.particles().velocity[i][axis],
                direct.particles().velocity[i][axis],
                epsilon = 1e-12
            );
        }
    }
    compare_current_list(&listed);
}
