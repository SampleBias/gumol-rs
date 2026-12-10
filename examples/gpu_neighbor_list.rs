// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Example demonstrating GPU acceleration with neighbor lists for large systems.
//!
//! Run with: `cargo run --example gpu_neighbor_list --features gpu`
//! Requires CUDA toolkit and NVIDIA GPU.

#[cfg(feature = "gpu")]
use gumol_core::{LennardJones, Molecule, PairInteraction, Particle, System, UnitCell, Vector3D};
#[cfg(feature = "gpu")]
use gumol_gpu::{GpuAccelerator, GpuForceProvider};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    #[cfg(not(feature = "gpu"))]
    {
        eprintln!("Error: GPU feature not enabled");
        eprintln!("Run with: cargo run --example gpu_neighbor_list --features gpu");
        Err("GPU feature required".into())
    }

    #[cfg(feature = "gpu")]
    {
        println!("=== GPU Neighbor List Example ===\n");

        // Check if GPU is available
        if !GpuAccelerator::is_available() {
            eprintln!("Error: CUDA device not available");
            eprintln!("This example requires an NVIDIA GPU with CUDA support");
            return Err("GPU not available".into());
        }

        // Create GPU accelerator with default profile
        let accelerator = GpuAccelerator::new()?;
        println!("GPU: {}", accelerator.device_info());
        println!("Profile: {}\n", accelerator.profile());

        // Create a simple Lennard-Jones system
        let mut system = System::with_cell(UnitCell::cubic(20.0));

        // Add atoms on a simple cubic lattice
        let n_per_dim = 10;
        let n_atoms = n_per_dim * n_per_dim * n_per_dim;
        let spacing = 20.0 / n_per_dim as f64;

        println!("Creating system with {} atoms...", n_atoms);
        for i in 0..n_per_dim {
            for j in 0..n_per_dim {
                for k in 0..n_per_dim {
                    let x = (i as f64 + 0.5) * spacing;
                    let y = (j as f64 + 0.5) * spacing;
                    let z = (k as f64 + 0.5) * spacing;
                    let position = Vector3D::new(x, y, z);
                    let particle = Particle::with_position("Ar", position);
                    system.add_molecule(Molecule::new(particle));
                }
            }
        }

        // Set Lennard-Jones potential
        let lj = LennardJones {
            sigma: 3.405,
            epsilon: 1.0,
        };
        let pair = PairInteraction::new(Box::new(lj), 10.0);
        system.set_pair_potential(("Ar", "Ar"), pair);

        println!("System created with {} atoms\n", system.size());

        // Enable neighbor list for efficient O(N) force computation
        println!("Enabling neighbor list for O(N) force computation...");
        system.enable_neighbor_list();

        if let Some(neighbor_list) = system.neighbor_list() {
            println!(
                "Neighbor list: {} cells, {} pairs\n",
                neighbor_list.ncells()[0] * neighbor_list.ncells()[1] * neighbor_list.ncells()[2],
                neighbor_list.npairs()
            );
        }

        // Set up GPU force provider
        println!("Setting up GPU force provider...");
        let force_provider = GpuForceProvider::new(accelerator);
        system.set_force_provider(std::sync::Arc::new(force_provider));

        // Compute forces
        println!("\nComputing forces on GPU with neighbor list...");
        let forces = system.forces();

        // Print some statistics
        println!("Force computation complete!");
        println!("Number of atoms: {}", system.size());
        println!("Force range:");
        let fx: Vec<_> = forces.iter().map(|f| f[0]).collect();
        let fy: Vec<_> = forces.iter().map(|f| f[1]).collect();
        let fz: Vec<_> = forces.iter().map(|f| f[2]).collect();
        println!(
            "  X: [{:.6}, {:.6}] (max abs: {:.6})",
            fx.iter().cloned().fold(f64::NAN, f64::min),
            fx.iter().cloned().fold(f64::NAN, f64::max),
            fx.iter().map(|&v| v.abs()).fold(0.0_f64, f64::max)
        );
        println!(
            "  Y: [{:.6}, {:.6}] (max abs: {:.6})",
            fy.iter().cloned().fold(f64::NAN, f64::min),
            fy.iter().cloned().fold(f64::NAN, f64::max),
            fy.iter().map(|&v| v.abs()).fold(0.0_f64, f64::max)
        );
        println!(
            "  Z: [{:.6}, {:.6}] (max abs: {:.6})",
            fz.iter().cloned().fold(f64::NAN, f64::min),
            fz.iter().cloned().fold(f64::NAN, f64::max),
            fz.iter().map(|&v| v.abs()).fold(0.0_f64, f64::max)
        );

        println!("\n=== Performance Notes ===");
        println!("For systems with > 500 atoms, GPU acceleration with neighbor lists");
        println!("provides O(N) scaling instead of O(N²).");
        println!("\nTo disable neighbor list and use O(N²) naive GPU kernel:");
        println!("  system.clear_neighbor_list();");
        println!("\nTo manually update neighbor list (e.g., after particle moves):");
        println!("  system.update_neighbor_list();");

        Ok(())
    }
}
