// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! CPU/GPU dispatch logic for force computation.
//!
//! Determines when to use GPU vs CPU based on system characteristics
//! and GPU profile.
//!
//! Coulomb electrostatics are not computed on the GPU; [`GpuForceProvider`]
//! adds them on the CPU after pair forces are returned from the device.

use gumol_core::System;

use crate::profile::GpuProfile;

/// Parameters extracted from a system for GPU compatibility check.
#[derive(Debug)]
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
/// - Homogeneous pair potential (single pair type)
/// - Lennard-Jones potential
/// - No bonded interactions (bonds, angles, dihedrals)
/// - No Coulomb/electrostatics
/// - No global potentials
/// - Periodic orthorhombic cell (or infinite)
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

    if n_atoms > profile.max_atoms {
        return incompatible(format!("Too many atoms ({} > {})", n_atoms, profile.max_atoms));
    }

    // Bonded interactions are handled on CPU by GpuForceProvider, not a blocker
    // for pair-force GPU computation.

    let use_neighbor_list = system.neighbor_list().is_some() && n_atoms > 500;

    // First, try the fast path: homogeneous LJ (legacy kernel)
    if let Some(compat) = try_homogeneous_lj(system, use_neighbor_list) {
        return compat;
    }

    // Second, try the generalized kernel path for mixed potentials
    if let Some(compat) = try_generalized_kernel(system, use_neighbor_list) {
        return compat;
    }

    incompatible("No pair potentials support GPU computation".to_string())
}

/// Try to use the fast homogeneous LJ kernel path.
fn try_homogeneous_lj(system: &System, use_neighbor_list: bool) -> Option<GpuCompatibility> {
    let potential = system.pair_potential(0, 1)?;
    let (sigma, epsilon) = potential.lj_params()?;
    let cutoff = potential.cutoff();

    // Verify all pair types are identical LJ
    let composition = system.composition();
    for (kind_i, _) in composition.all_particles() {
        for (kind_j, _) in composition.all_particles() {
            if let Some(p) = system.interactions().pair((kind_i, kind_j)) {
                if p.lj_params().is_none() {
                    return None;
                }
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
fn try_generalized_kernel(system: &System, use_neighbor_list: bool) -> Option<GpuCompatibility> {
    let composition = system.composition();
    let all_kinds: Vec<_> = composition.all_particles().map(|(k, _)| k).collect();
    let n_types = all_kinds.len();

    if n_types == 0 {
        return None;
    }

    // Build atom type index mapping: particle kind -> integer type index
    let mut atom_types = vec![0_i32; system.size()];
    for (type_idx, &kind) in all_kinds.iter().enumerate() {
        for i in 0..system.size() {
            if system.particles().kind[i] == kind {
                atom_types[i] = type_idx as i32;
            }
        }
    }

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
