// Gumol — BSD license
//! Device-required exploratory WALP23/POPC diagnostic; see its Phase 2 protocol.

#[cfg(not(all(feature = "gpu", feature = "pme")))]
fn main() {
    panic!("requires gpu and pme features");
}

#[cfg(all(feature = "gpu", feature = "pme"))]
fn main() {
    use gumol::{
        gpu::{GpuAccelerator, GpuForceProvider},
        units, ForceProvider, Vector3D,
    };
    use gumol_input::{read_amber_with_pme_order, AmberCoulomb, AmberOptions};
    use serde_json::json;
    use std::{env, fs};

    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected topology and coordinates");
    let top = fs::read_to_string(&args[1]).expect("topology");
    let crd = fs::read_to_string(&args[2]).expect("coordinates");
    let options = AmberOptions {
        cutoff: Some(10.0),
        coulomb: AmberCoulomb::Pme,
        ewald_accuracy: 1e-9,
        pme_spacing: 0.5,
        ..AmberOptions::default()
    };
    let mut system = read_amber_with_pme_order(&top, &crd, &options, 6).expect("Amber import");
    assert_eq!(system.size(), 30976);
    system.enable_neighbor_list();
    let coulomb = system.coulomb_potential().expect("Coulomb solver");
    let cpu_energy = coulomb.energy(&system);
    let mut cpu_forces = vec![Vector3D::zero(); system.size()];
    coulomb.forces(&system, &mut cpu_forces);
    let cpu_virial = coulomb.atomic_virial(&system);
    let gpu = GpuAccelerator::new().expect("CUDA device required");
    let output = gpu
        .evaluate_coulomb(&system)
        .expect("GPU Coulomb error")
        .expect("GPU Coulomb required");
    let close =
        |a: f64, b: f64| a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-8 + 1e-8 * b.abs();
    assert!(close(output.energy, cpu_energy), "Coulomb energy");
    let mut max_force = 0.0_f64;
    let mut max_virial = 0.0_f64;
    for (actual, expected) in output.forces.iter().zip(&cpu_forces) {
        for i in 0..3 {
            max_force = max_force.max((actual[i] - expected[i]).abs());
            assert!(close(actual[i], expected[i]), "Coulomb force");
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            max_virial = max_virial.max((output.virial[i][j] - cpu_virial[i][j]).abs());
            assert!(close(output.virial[i][j], cpu_virial[i][j]), "Coulomb virial {i},{j}");
        }
    }
    let energy_difference = (output.energy - cpu_energy).abs();
    let provider = GpuForceProvider::new(gpu).with_strict_mode(true);
    let force = provider.forces(&system);
    assert_eq!(provider.stats().snapshot(), (1, 0, 0));
    assert_eq!(provider.stats().coulomb_snapshot(), (1, 0, 0));
    let physical: Vec<[f64; 3]> = force
        .iter()
        .map(|v| std::array::from_fn(|i| units::to(v[i], "kJ/mol/nm").unwrap()))
        .collect();
    assert!(physical.iter().all(|v| v.iter().all(|x| x.is_finite())));
    println!(
        "{}",
        json!({"atoms": system.size(), "forces_kj_mol_nm": physical,
        "pair_stats": provider.stats().snapshot(), "coulomb_stats": provider.stats().coulomb_snapshot(),
        "coulomb_energy_difference_internal": energy_difference,
        "max_coulomb_force_difference_internal": max_force,
        "max_coulomb_virial_difference_internal": max_virial})
    );
}
