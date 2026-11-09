// Gumol, an extensible molecular simulation engine — BSD license
//! Device-required static Amber POPC diagnostic; see POPC_AMBER_GPU_PROTOCOL.md.

#[cfg(not(all(feature = "gpu", feature = "pme")))]
fn main() {
    panic!("requires gpu and pme features");
}

#[cfg(all(feature = "gpu", feature = "pme"))]
fn main() {
    use std::{env, fs};

    use gumol::{
        gpu::{GpuAccelerator, GpuForceProvider},
        units, ForceProvider, Vector3D,
    };
    use gumol_input::{read_amber_with_pme_order, AmberCoulomb, AmberOptions};
    use serde_json::json;

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 4, "expected topology, coordinates, reference forces");
    let top = fs::read_to_string(&args[1]).expect("topology");
    let coordinates = fs::read_to_string(&args[2]).expect("coordinates");
    let reference = fs::read_to_string(&args[3]).expect("reference forces");
    let reference: Vec<[f64; 3]> = reference
        .lines()
        .map(|line| {
            let values: Vec<f64> =
                line.split_whitespace().map(|s| s.parse().expect("reference number")).collect();
            assert_eq!(values.len(), 3);
            [values[0], values[1], values[2]]
        })
        .collect();
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: 0.5,
        ..AmberOptions::default()
    };
    let mut system =
        read_amber_with_pme_order(&top, &coordinates, &options, 6).expect("Amber import");
    assert_eq!(system.size(), 8273);
    assert_eq!(reference.len(), system.size());
    system.enable_neighbor_list();
    let coulomb = system.coulomb_potential().expect("Coulomb solver");
    let cpu_energy = coulomb.energy(&system);
    let mut cpu_coulomb = vec![Vector3D::zero(); system.size()];
    coulomb.forces(&system, &mut cpu_coulomb);
    let cpu_virial = coulomb.atomic_virial(&system);
    let cpu_total = system.forces();
    let gpu = GpuAccelerator::new().expect("CUDA device required");
    let result = gpu
        .evaluate_coulomb(&system)
        .expect("GPU Coulomb error")
        .expect("GPU Coulomb required");
    let mut max_coulomb_force = 0.0_f64;
    let mut max_coulomb_virial = 0.0_f64;
    let close =
        |a: f64, b: f64| a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-8 + 1e-8 * b.abs();
    assert!(close(result.energy, cpu_energy), "Coulomb energy");
    for (actual, expected) in result.forces.iter().zip(&cpu_coulomb) {
        for axis in 0..3 {
            max_coulomb_force = max_coulomb_force.max((actual[axis] - expected[axis]).abs());
            assert!(close(actual[axis], expected[axis]), "Coulomb force");
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            max_coulomb_virial =
                max_coulomb_virial.max((result.virial[i][j] - cpu_virial[i][j]).abs());
            assert!(close(result.virial[i][j], cpu_virial[i][j]), "Coulomb virial {i},{j}");
        }
    }
    let coulomb_energy_difference = (result.energy - cpu_energy).abs();
    let provider = GpuForceProvider::new(gpu).with_strict_mode(true);
    let total = provider.forces(&system);
    assert_eq!(provider.stats().snapshot(), (1, 0, 0));
    assert_eq!(provider.stats().coulomb_snapshot(), (1, 0, 0));
    let mut max_cpu = 0.0_f64;
    let mut max_reference = 0.0_f64;
    for (i, (gpu_force, cpu_force)) in total.iter().zip(&cpu_total).enumerate() {
        for axis in 0..3 {
            let g = units::to(gpu_force[axis], "kJ/mol/nm").unwrap();
            let c = units::to(cpu_force[axis], "kJ/mol/nm").unwrap();
            let r = reference[i][axis];
            assert!(g.is_finite() && c.is_finite() && r.is_finite());
            max_cpu = max_cpu.max((g - c).abs());
            max_reference = max_reference.max((g - r).abs());
            assert!((g - c).abs() <= 1e-5 + 1e-7 * c.abs(), "CPU force {i} {axis}: {g} vs {c}");
            assert!((g - r).abs() <= 0.01 + 1e-4 * r.abs(), "OpenMM force {i} {axis}: {g} vs {r}");
        }
    }
    println!(
        "{}",
        json!({"atoms": system.size(), "pair_stats": provider.stats().snapshot(),
        "coulomb_stats": provider.stats().coulomb_snapshot(), "max_total_force_cpu_kj_mol_nm": max_cpu,
        "max_total_force_openmm_kj_mol_nm": max_reference,
        "coulomb_energy_difference_internal": coulomb_energy_difference,
        "max_coulomb_force_difference_internal": max_coulomb_force,
        "max_coulomb_virial_difference_internal": max_coulomb_virial})
    );
}
