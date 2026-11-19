//! Synthetic CPU probes. Build once; run with fixed RAYON_NUM_THREADS and /usr/bin/time -v.
//! Usage: cpu_baseline <mc|mc-dense|pme|pme-forces|neighbor|thin> <atoms> <iterations>
use gumol::{
    EnergyCache, LennardJones, Molecule, PairInteraction, Particle, System, UnitCell, Vector3D,
};
use std::{hint::black_box, time::Instant};

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let workload = args.get(1).map_or("mc", String::as_str);
    let n: usize = args.get(2).map_or(2000, |s| s.parse().unwrap());
    let iterations: usize = args.get(3).map_or(100, |s| s.parse().unwrap());
    assert!(n >= 64 && iterations > 0 && n.is_multiple_of(2));
    let side = (n as f64).cbrt().ceil() as usize;
    let length = side as f64 * 3.5;
    let cell = match workload {
        "neighbor" => UnitCell::triclinic(length, length, length, 75.0, 85.0, 70.0),
        "thin" => UnitCell::ortho(
            7.5,
            (n as f64 / 2.0).sqrt().ceil() * 3.5,
            (n as f64 / 2.0).sqrt().ceil() * 3.5,
        ),
        _ => UnitCell::cubic(length),
    };
    let mut system = System::with_cell(cell);
    for i in 0..n {
        let fraction = if workload == "thin" {
            let width = (n as f64 / 2.0).sqrt().ceil() as usize;
            Vector3D::new(
                (i % 2) as f64 / 2.0,
                (i / 2 % width) as f64 / width as f64,
                (i / 2 / width) as f64 / width as f64,
            )
        } else {
            Vector3D::new((i % side) as f64, (i / side % side) as f64, (i / side / side) as f64)
                / side as f64
        };
        let mut particle = Particle::with_position("Ar", cell.matrix() * fraction);
        if workload.starts_with("pme") {
            particle.charge = if i % 2 == 0 { 1.0 } else { -1.0 };
        }
        system.add_molecule(Molecule::new(particle));
    }
    system.set_pair_potential(
        ("Ar", "Ar"),
        PairInteraction::force_shifted(
            Box::new(LennardJones {
                sigma: 2.5,
                epsilon: 0.01,
            }),
            if workload == "mc-dense" { 6.0 } else { 3.5 },
        ),
    );
    let mut checksum = 0.0;
    let setup = Instant::now();
    let mut cache = EnergyCache::new();
    if workload.starts_with("mc") {
        cache.init(&system);
    }
    if workload.starts_with("pme") {
        #[cfg(feature = "pme")]
        system.set_coulomb_potential(Box::new(gumol::SharedPme::new(gumol::Pme::new(
            5.0, 1.0, 4, None,
        ))));
        #[cfg(not(feature = "pme"))]
        panic!("build with --features pme");
    }
    let setup_ms = setup.elapsed().as_secs_f64() * 1000.0;
    let start = Instant::now();
    let mut forces = Vec::new();
    for step in 0..iterations {
        match workload {
            "mc" | "mc-dense" => {
                let atom = step % n;
                let new = system.particles().position[atom] + Vector3D::new(0.01, 0.0, 0.0);
                checksum += black_box(cache.move_molecule_cost(&system, atom, &[new]));
                system.particles_mut().position[atom] = new;
                cache.update(&mut system);
            }
            "pme" | "pme-forces" => {
                system.particles_mut().position[0][0] += 1e-4;
                system.forces_into(&mut forces);
                checksum += black_box(forces[0][0]);
                if workload == "pme" {
                    checksum += black_box(system.potential_energy() + system.virial().trace());
                }
            }
            "neighbor" | "thin" => {
                system.clear_neighbor_list();
                system.enable_neighbor_list();
                checksum += black_box(system.neighbor_list().unwrap().npairs()) as f64;
            }
            _ => panic!("unknown workload"),
        }
    }
    println!("{{\"workload\":\"{}\",\"atoms\":{},\"iterations\":{},\"setup_ms\":{},\"elapsed_ms\":{},\"checksum\":{}}}",
        workload, n, iterations, setup_ms, start.elapsed().as_secs_f64()*1000.0, checksum);
}
