// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! CPU/GPU dispatch logic for force computation.
//!
//! Determines when to use GPU vs CPU based on system characteristics
//! and GPU profile.
//!
//! Pair compatibility is independent of Coulomb. Wolf and Ewald/PME real space
//! use [`crate::coulomb_gpu_compatible`]; reciprocal space stays on the CPU.

use gumol_core::{CellShape, PairRestriction, ParticleKind, System};
use std::collections::BTreeSet;

use crate::profile::GpuProfile;

/// Parameters extracted from a system for GPU compatibility check.
#[derive(Clone, Debug)]
pub struct GpuCompatibility {
    /// Whether the system can use the GPU path
    pub compatible: bool,
    /// Lennard-Jones sigma (if homogeneous LJ)
    pub sigma: f64,
    /// Lennard-Jones epsilon (if homogeneous LJ)
    pub epsilon: f64,
    /// Cutoff distance
    pub cutoff: f64,
    /// Reason for incompatibility (if not compatible)
    pub reason: Option<String>,
    /// Whether neighbor list should be used (if available)
    pub use_neighbor_list: bool,
    /// Whether the system uses the generalized (multi-potential) GPU path
    /// instead of the legacy homogeneous-LJ path.
    pub use_generalized_kernel: bool,
    /// Per-atom type indices (type index for each atom)
    pub atom_types: Vec<i32>,
    /// Flat GPU parameter table (n_types * n_types * 24 doubles)
    pub pair_params_table: Vec<f64>,
    /// Number of distinct atom types
    pub n_types: usize,
}

/// Check if a system is compatible with GPU acceleration.
///
/// Requirements:
/// - Every configured pair interaction must have an exact GPU representation
/// - Bonded terms and global potentials are added separately on the CPU.
///   Real-space Coulomb has its own device path.
/// - Periodic orthorhombic, triclinic, or infinite cell
/// - Particle count within profile limits
///
/// Additionally checks if neighbor list should be used based on system size.
pub fn check_gpu_compatibility(system: &System, profile: &GpuProfile) -> GpuCompatibility {
    let n_atoms = system.size();

    let incompatible = |reason: String| GpuCompatibility {
        compatible: false,
        sigma: 0.0,
        epsilon: 0.0,
        cutoff: 0.0,
        reason: Some(reason),
        use_neighbor_list: false,
        use_generalized_kernel: false,
        atom_types: Vec::new(),
        pair_params_table: Vec::new(),
        n_types: 0,
    };

    if n_atoms < profile.min_atoms_for_gpu {
        return incompatible(format!(
            "Too few atoms ({} < {})",
            n_atoms, profile.min_atoms_for_gpu
        ));
    }

    if n_atoms < 2 {
        return incompatible("At least two atoms are required".into());
    }

    if n_atoms > profile.max_atoms {
        return incompatible(format!("Too many atoms ({} > {})", n_atoms, profile.max_atoms));
    }

    // Bonded interactions are handled on CPU by GpuForceProvider, not a blocker
    // for pair-force GPU computation.

    let kinds: Vec<ParticleKind> = system
        .particles()
        .kind
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    for &a in &kinds {
        for &b in &kinds {
            if let Some(pair) = system.interactions().pair((a, b)) {
                if pair.gpu_params().is_none() {
                    return incompatible(
                        "A configured pair potential or force-shift mode is unsupported".into(),
                    );
                }
                if pair.restriction() == PairRestriction::IntraMolecular {
                    return incompatible(
                        "Intramolecular-only pair interactions require CPU forces".into(),
                    );
                }
            }
        }
    }
    let use_neighbor_list = system.neighbor_list().is_some();

    // First, try the fast path: homogeneous LJ (legacy orthorhombic kernel)
    if system.cell.shape() != CellShape::Triclinic {
        if let Some(compat) = try_homogeneous_lj(system, &kinds, use_neighbor_list) {
            return compat;
        }
    }

    // Second, try the generalized kernel path for mixed potentials
    if let Some(compat) = try_generalized_kernel(system, &kinds, use_neighbor_list) {
        return compat;
    }

    incompatible("No pair potentials support GPU computation".to_string())
}

/// Try to use the fast homogeneous LJ kernel path.
fn try_homogeneous_lj(
    system: &System,
    kinds: &[ParticleKind],
    use_neighbor_list: bool,
) -> Option<GpuCompatibility> {
    let potential = system.pair_potential(0, 1)?;
    let (sigma, epsilon) = potential.lj_params()?;
    let cutoff = potential.cutoff();

    // Verify all pair types are identical LJ
    for &kind_i in kinds {
        for &kind_j in kinds {
            let p = system.interactions().pair((kind_i, kind_j))?;
            if p.lj_params() != Some((sigma, epsilon)) || p.cutoff() != cutoff {
                return None;
            }
        }
    }

    Some(GpuCompatibility {
        compatible: true,
        sigma,
        epsilon,
        cutoff,
        reason: None,
        use_neighbor_list,
        use_generalized_kernel: false,
        atom_types: Vec::new(),
        pair_params_table: Vec::new(),
        n_types: 0,
    })
}

/// Try to build a generalized GPU parameter table for mixed-potential systems.
fn try_generalized_kernel(
    system: &System,
    all_kinds: &[ParticleKind],
    use_neighbor_list: bool,
) -> Option<GpuCompatibility> {
    let n_types = all_kinds.len();

    if n_types == 0 {
        return None;
    }

    // Build atom type index mapping: particle kind -> integer type index
    let atom_types = system
        .particles()
        .kind
        .iter()
        .map(|kind| all_kinds.binary_search(kind).expect("kind collected above") as i32)
        .collect();

    // Build the pair parameter table
    let params_per_pair = 24;
    let mut table = vec![0.0_f64; n_types * n_types * params_per_pair];
    let mut max_cutoff = 0.0_f64;
    let mut any_gpu_pair = false;

    for (ti, &kind_i) in all_kinds.iter().enumerate() {
        for (tj, &kind_j) in all_kinds.iter().enumerate() {
            if let Some(pair) = system.interactions().pair((kind_i, kind_j)) {
                if let Some(params) = pair.gpu_params() {
                    let cutoff = pair.cutoff();
                    let offset = (ti * n_types + tj) * params_per_pair;
                    table[offset..offset + params_per_pair].copy_from_slice(&params);
                    max_cutoff = max_cutoff.max(cutoff);
                    any_gpu_pair = true;
                }
            }
        }
    }

    if !any_gpu_pair {
        return None;
    }

    Some(GpuCompatibility {
        compatible: true,
        sigma: 0.0,
        epsilon: 0.0,
        cutoff: max_cutoff,
        reason: None,
        use_neighbor_list,
        use_generalized_kernel: true,
        atom_types,
        pair_params_table: table,
        n_types,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Harmonic, LennardJones, Molecule, PairInteraction, Particle, UnitCell};

    fn mixture() -> System {
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        for (name, x) in [("Ar", 0.0), ("Ar", 4.0), ("Ne", 8.0)] {
            system.add_molecule(Molecule::new(Particle::with_position(name, [x, 0.0, 0.0].into())));
        }
        for (names, epsilon) in [
            (("Ar", "Ar"), 1.0),
            (("Ar", "Ne"), 2.0),
            (("Ne", "Ne"), 3.0),
        ] {
            system.set_pair_potential(
                names,
                PairInteraction::new(
                    Box::new(LennardJones {
                        sigma: 3.0,
                        epsilon,
                    }),
                    10.0,
                ),
            );
        }
        system
    }

    fn profile() -> GpuProfile {
        GpuProfile::custom("test").min_atoms_for_gpu(2).build()
    }

    #[test]
    fn different_lj_parameters_use_generalized_kernel() {
        let result = check_gpu_compatibility(&mixture(), &profile());
        assert!(result.compatible && result.use_generalized_kernel);
        assert_eq!(result.n_types, 2);
        assert_ne!(result.pair_params_table[3], result.pair_params_table[27]);
    }

    #[test]
    fn one_unsupported_pair_rejects_the_whole_gpu_dispatch() {
        let mut system = mixture();
        system.set_pair_potential(
            ("Ar", "Ne"),
            PairInteraction::new(Box::new(Harmonic { k: 1.0, x0: 3.0 }), 10.0),
        );
        assert!(!check_gpu_compatibility(&system, &profile()).compatible);
    }

    #[test]
    fn triclinic_geometry_and_force_shift_use_generalized_gpu() {
        let mut system = mixture();
        system.cell = UnitCell::triclinic(40.0, 40.0, 40.0, 80.0, 90.0, 90.0);
        let triclinic = check_gpu_compatibility(&system, &profile());
        assert!(triclinic.compatible && triclinic.use_generalized_kernel);
        system.cell = UnitCell::cubic(40.0);
        system.set_pair_potential(
            ("Ar", "Ar"),
            PairInteraction::force_shifted(
                Box::new(LennardJones {
                    sigma: 3.0,
                    epsilon: 1.0,
                }),
                10.0,
            ),
        );
        let compat = check_gpu_compatibility(&system, &profile());
        assert!(compat.compatible && compat.use_generalized_kernel);
        assert_ne!(compat.pair_params_table[20], 0.0);
    }

    #[test]
    fn missing_pairs_are_zero_in_the_generalized_table() {
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        for name in ["Ar", "Ar", "Ne"] {
            system.add_molecule(Molecule::new(Particle::new(name)));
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
        let result = check_gpu_compatibility(&system, &profile());
        assert!(result.compatible && result.use_generalized_kernel);
        assert_eq!(result.pair_params_table[25], 0.0);
    }
}
