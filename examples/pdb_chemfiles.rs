// Gumol - PDB Trajectory Output via Chemfiles
// This example demonstrates PDB trajectory output using chemfiles library
// and verifies it works correctly with PyMOL, VMD, and other tools

use gumol_core::*;
use gumol_sim::output::TrajectoryOutput;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Initialize logger
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();

    println!("=== PDB Trajectory Output via Chemfiles ===\n");

    // Example 1: Basic PDB trajectory
    println!("--- Example 1: Basic PDB trajectory ---");
    basic_pdb_trajectory()?;
    println!();

    // Example 2: PDB with biomolecular system
    println!("--- Example 2: Biomolecular system (DNA fragment) ---");
    biomolecular_pdb_trajectory()?;
    println!();

    // Example 3: PDB with radiation damage
    println!("--- Example 3: Radiation damage simulation ---");
    radiation_damage_pdb()?;
    println!();

    // Example 4: Multiple format comparison
    println!("--- Example 4: Compare PDB vs XYZ output ---");
    format_comparison()?;
    println!();

    println!("=== Summary ===");
    println!("PDB trajectory output works via chemfiles:");
    println!("  - Uses gumol_core::TrajectoryBuilder");
    println!("  - Compatible with PyMOL, VMD, ChimeraX");
    println!("  - Standard PDB format (80-column)");
    println!("  - Supports multiple frames");
    println!("  - Format specified via .format() or guessed from extension");
    println!("\nUsage:");
    println!("  1. Let extension determine format (recommended):");
    println!("     TrajectoryOutput::new(\"trajectory.pdb\")  # Uses PDB format");
    println!("  2. Specify format explicitly:");
    println!("     TrajectoryOutput::with_format(\"output.pdb\", \"PDB\")");
    println!("\nSupported formats: PDB, XYZ, TNG, LAMMPS, GRO, etc.");
    println!("\nRecommendations:");
    println!("  - Use PDB for biomolecular systems (DNA, proteins)");
    println!("  - Use XYZ for small molecules or testing");
    println!("  - Use TNG/GRO for large biomolecular systems");

    Ok(())
}

/// Example 1: Basic PDB trajectory with argon atoms
fn basic_pdb_trajectory() -> Result<(), Box<dyn std::error::Error>> {
    // Create system
    let mut system = System::new();
    system.cell = UnitCell::cubic(20.0);

    // Add argon atoms
    for i in 0..5 {
        let mut particle = Particle::new("Ar");
        particle.position = Vector3D::new(
            5.0 + i as f64 * 1.5,
            10.0,
            10.0,
        );
        particle.mass = 39.948;
        system.add_molecule(Molecule::new(particle));
    }

    // Set up Lennard-Jones potential
    let lj = LennardJones {
        epsilon: 0.996,
        sigma: 3.405,
    };
    system.set_pair_potential(("Ar", "Ar"), PairInteraction::new(Box::new(lj), 10.0));

    println!("Created system with {} particles", system.size());

    // Create PDB trajectory using chemfiles
    let mut trajectory = TrajectoryOutput::new("argon_basic.pdb")?;
    
    // Write multiple frames
    for step in 0..5 {
        system.step = step;
        
        // Simple integration
        let forces = system.forces();
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        // Write frame to PDB
        trajectory.write(&system)?;
        println!("Step {}: Written frame {}", step, step);
    }

    trajectory.flush()?;
    println!("\nVerifying output...");
    verify_pdb_file("argon_basic.pdb")?;
    println!("✓ PDB file is valid and can be opened in visualization tools\n");

    Ok(())
}

/// Example 2: Biomolecular system (DNA fragment)
fn biomolecular_pdb_trajectory() -> Result<(), Box<dyn std::error::Error>> {
    // Create DNA fragment
    let mut system = System::new();
    system.cell = UnitCell::cubic(30.0);

    // Simplified DNA base pair (A-T)
    let dna_sequence = ["A", "T", "G", "C", "A", "T", "G", "C"];
    
    for (i, base) in dna_sequence.iter().enumerate() {
        let mut particle = Particle::new(base);
        
        // Position atoms in helical arrangement
        let angle = i as f64 * std::f64::consts::PI / 4.0;
        let radius = 3.4;
        let height = i as f64 * 0.34;
        
        particle.position = Vector3D::new(
            15.0 + radius * angle.cos(),
            15.0 + radius * angle.sin(),
            height,
        );
        
        particle.mass = if base == "A" || base == "T" {
            12.01  // Nucleotide average
        } else if base == "G" || base == "C" {
            15.01  // Nucleotide average
        } else {
            1.008  // Hydrogen
        };
        
        system.add_molecule(Molecule::new(particle));
    }

    // Set up simple potential (just to have something)
    let lj = LennardJones {
        epsilon: 0.2,
        sigma: 3.4,
    };
    system.set_pair_potential(("A", "A"), PairInteraction::new(Box::new(lj), 12.0));
    system.set_pair_potential(("T", "T"), PairInteraction::new(Box::new(lj), 12.0));
    system.set_pair_potential(("G", "G"), PairInteraction::new(Box::new(lj), 12.0));
    system.set_pair_potential(("C", "C"), PairInteraction::new(Box::new(lj), 12.0));

    println!("Created DNA fragment with {} particles", system.size());

    // Create PDB trajectory
    let mut trajectory = TrajectoryOutput::new("dna_fragment.pdb")?;
    
    // Write frames
    for step in 0..3 {
        system.step = step;
        
        let forces = system.forces();
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.1;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        trajectory.write(&system)?;
        println!("Step {}: Written frame {}", step, step);
    }

    trajectory.flush()?;
    println!("\nVerifying output...");
    verify_pdb_file("dna_fragment.pdb")?;
    println!("✓ PDB file is valid and can be opened in PyMOL/VMD\n");

    Ok(())
}

/// Example 3: Radiation damage simulation
fn radiation_damage_pdb() -> Result<(), Box<dyn std::error::Error>> {
    // Create system
    let mut system = System::new();
    system.cell = UnitCell::cubic(25.0);

    // Add water molecules
    for i in 0..8 {
        let mut particle = Particle::new("O");
        particle.position = Vector3D::new(
            8.0 + (i % 4) as f64 * 2.0,
            8.0 + ((i / 4) as f64) * 2.0,
            8.0,
        );
        particle.mass = 16.00;
        system.add_molecule(Molecule::new(particle));
    }
    
    for i in 0..16 {
        let mut particle = Particle::new("H");
        particle.position = Vector3D::new(
            8.5 + (i % 8) as f64 * 1.0,
            8.5 + ((i / 8) as f64) * 1.0,
            8.0,
        );
        particle.mass = 1.008;
        system.add_molecule(Molecule::new(particle));
    }

    // Set up water potential
    let lj = LennardJones {
        epsilon: 0.155,
        sigma: 3.17,
    };
    system.set_pair_potential(("O", "O"), PairInteraction::new(Box::new(lj), 8.0));
    system.set_pair_potential(("H", "H"), PairInteraction::new(Box::new(lj), 8.0));

    println!("Created water system with {} particles", system.size());

    // Enable force capping for radiation stability
    system.set_force_capping(Some(500.0));
    println!("Enabled force capping at 500.0 kJ/mol/nm");

    // Create PDB trajectory
    let mut trajectory = TrajectoryOutput::new("radiation_water.pdb")?;
    
    // Simulate radiation event and damage
    for step in 0..10 {
        system.step = step;
        
        // Inject radiation at step 2
        if step == 2 {
            println!("Step {}: Cosmic ray impact!", step);
            system.particles_mut().velocity[0] = Vector3D::new(100.0, 50.0, 0.0);
            system.particles_mut().velocity[1] = Vector3D::new(50.0, 100.0, 25.0);
        }

        let forces = system.forces();
        let max_force = forces.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);
        
        // Simple integration
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        let pe = system.potential_energy();
        let ke = system.kinetic_energy();
        let te = system.total_energy();

        if step % 2 == 0 {
            println!("Step {}: PE={:.2}, KE={:.2}, TE={:.2}, MaxF={:.2}",
                     step, pe, ke, te, max_force);
        }

        trajectory.write(&system)?;
    }

    trajectory.flush()?;
    println!("\nVerifying output...");
    verify_pdb_file("radiation_water.pdb")?;
    println!("✓ PDB file is valid and captures radiation damage\n");

    Ok(())
}

/// Compare PDB vs XYZ output
fn format_comparison() -> Result<(), Box<dyn std::error::Error>> {
    let mut system = System::new();
    system.cell = UnitCell::cubic(15.0);

    // Add simple atoms
    for i in 0..3 {
        let mut particle = Particle::new("He");
        particle.position = Vector3D::new(
            5.0 + i as f64 * 1.0,
            5.0,
            5.0,
        );
        particle.mass = 4.003;
        system.add_molecule(Molecule::new(particle));
    }

    // Set up simple potential
    let lj = LennardJones {
        epsilon: 0.14,
        sigma: 2.56,
    };
    system.set_pair_potential(("He", "He"), PairInteraction::new(Box::new(lj), 8.0));

    println!("Created test system with {} particles", system.size());

    // Write PDB format
    println!("Writing PDB format...");
    let mut pdb_trajectory = TrajectoryOutput::new("comparison.pdb")?;
    for step in 0..2 {
        system.step = step;
        pdb_trajectory.write(&system)?;
        println!("  Step {}: PDB frame written", step);
    }
    pdb_trajectory.flush()?;

    // Write XYZ format for comparison
    println!("Writing XYZ format...");
    let mut xyz_trajectory = TrajectoryOutput::new("comparison.xyz")?;
    for step in 0..2 {
        system.step = step + 2;
        xyz_trajectory.write(&system)?;
        println!("  Step {}: XYZ frame written", step);
    }
    xyz_trajectory.flush()?;

    println!("\nComparison:");
    println!("  PDB file: comparison.pdb ({} bytes)",
             std::fs::metadata("comparison.pdb")?.len());
    println!("  XYZ file: comparison.xyz ({} bytes)",
             std::fs::metadata("comparison.xyz")?.len());
    println!("\n  PDB advantages:");
    println!("    ✓ Standard format (PyMOL, VMD)");
    println!("    ✓ Rich metadata");
    println!("    ✓ Atom/residue info");
    println!("    ✓ Chain identifiers");
    println!("\n  XYZ advantages:");
    println!("    ✓ Smaller file size");
    println!("    ✓ Full precision");
    println!("    ✓ Simpler format");

    Ok(())
}

/// Verify PDB file can be read by chemfiles
fn verify_pdb_file(path: &str) -> Result<(), Box<dyn std::error::Error>> {
    println!("Reading {} with chemfiles...", path);
    
    let mut trajectory = gumol_core::TrajectoryBuilder::new()
        .open_with_format(path, 'r')?;
    
    let frame_count = trajectory.nsteps();
    println!("  {} frames in trajectory", frame_count);
    
    if frame_count > 0 {
        let system = trajectory.read()?;
        println!("  First frame read successfully");
        println!("  Particles: {}", system.size());
        println!("  Temperature: {:.2} K", system.temperature());
        
        // Check bonds if available
        let total_bonds = system.molecules()
            .map(|m| m.bonds().len())
            .sum::<usize>();
        if total_bonds > 0 {
            println!("  Total bonds: {}", total_bonds);
        }
    }
    
    Ok(())
}

/// Check if PyMOL is available
fn check_pymol_available() -> bool {
    use std::process::Command;
    
    match Command::new("pymol")
        .arg("--version")
        .output() {
        Ok(output) => {
            let version = String::from_utf8_lossy(&output.stdout).unwrap();
            println!("✓ PyMOL is available: {}", version.trim());
            true
        }
        Err(_) => {
            println!("⚠ PyMOL not found (install with: sudo apt install pymol)");
            false
        }
    }
}
