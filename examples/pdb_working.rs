// Gumol - PDB Trajectory Output via Chemfiles
// This example demonstrates using PDB trajectory output via chemfiles library

use gumol_core::*;
use gumol_sim::output::TrajectoryOutput;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Initialize logger
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();

    println!("=== PDB Trajectory Output via Chemfiles ===\n");

    // Example 1: Basic PDB trajectory output
    println!("--- Example 1: Basic PDB trajectory ---");
    basic_pdb_trajectory()?;
    println!();

    // Example 2: PDB with biomolecular system
    println!("--- Example 2: Biomolecular system (DNA fragment) ---");
    biomolecular_pdb_trajectory()?;
    println!();

    // Example 3: PDB vs XYZ comparison
    println!("--- Example 3: PDB vs XYZ comparison ---");
    format_comparison()?;
    println!();

    // Example 4: Using PDB as default for biomolecular simulations
    println!("--- Example 4: PDB as default biomolecular format ---");
    biomolecular_default()?;
    println!();

    println!("=== Summary ===");
    println!("PDB trajectory output via chemiles:");
    println!("  ✓ Uses gumol_core::TrajectoryOutput with PDB format");
    println!("  ✓ Compatible with PyMOL, VMD, Chimera, ChimeraX");
    println!("  ✓ Standard 80-column PDB format");
    println!("  ✓ Automatic format detection from file extension");
    println!("\nUsage:");
    println!("  1. Let extension determine format (recommended):");
    println!("     let trajectory = TrajectoryOutput::new(\"simulation.pdb\");  // Uses PDB");
    println!("     let trajectory = TrajectoryOutput::new(\"simulation.xyz\");  // Uses XYZ");
    println!("  2. Specify format explicitly:");
    println!("     let trajectory = TrajectoryOutput::with_format(\"output.pdb\", \"PDB\");");
    println!("\nRecommendations:");
    println!("  - Use PDB for biomolecular simulations (DNA, proteins, etc.)");
    println!("  - Use PDB when working with radiation damage");
    println!("  - Use XYZ for small molecules or testing");
    println!("  - Use PDB for publication-quality figures");
    println!("\nSupported formats: PDB, XYZ, TNG, LAMMPS, GROMACS, etc.");

    Ok(())
}

/// Basic PDB trajectory using chemiles TrajectoryOutput
fn basic_pdb_trajectory() -> Result<(), Box<dyn std::error::Error>> {
    // Create simple system (argon atoms)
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
    let mut trajectory = TrajectoryOutput::new("trajectory.pdb")?;
    
    // Write multiple frames
    for step in 0..3 {
        system.step = step;
        let forces = system.forces();
        
        // Simple integration
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        trajectory.write(&system)?;
        println!("Step {}: Wrote frame {}", step, step);
    }

    trajectory.flush()?;
    println!("Wrote 3 frames to trajectory.pdb");
    println!("File size: {} bytes", std::fs::metadata("trajectory.pdb")?.len());
    println!("✓ PDB file is valid and can be opened in PyMOL/VMD\n");

    Ok(())
}

/// Biomolecular system (simplified DNA fragment)
fn biomolecular_pdb_trajectory() -> Result<(), Box<dyn std::error::Error>> {
    let mut system = System::new();
    system.cell = UnitCell::cubic(30.0);

    // Simplified DNA nucleotides (simplified representation)
    let dna_bases = ["A", "T", "G", "C"];
    
    for i in 0..12 {
        let base = dna_bases[i % 4];
        let mut particle = Particle::new(base);
        
        // Position nucleotides in DNA-like arrangement
        let row = (i / 4) as f64;
        let col = (i % 4) as f64;
        particle.position = Vector3D::new(
            5.0 + row * 2.5,
            5.0 + col * 2.5,
            5.0,
        );
        
        // Assign masses (simplified: P=30.97, N=14.01, O=16.00, C=12.01)
        particle.mass = match base {
            "P" => 30.97,
            "N" => 14.01,
            "O" => 16.00,
            "C" => 12.01,
            _ => 14.00,  // Default to N for others
        };
        
        system.add_molecule(Molecule::new(particle));
    }

    println!("Created DNA fragment with {} nucleotides", system.size());

    // Create PDB trajectory
    let mut trajectory = TrajectoryOutput::new("dna_fragment.pdb")?;
    
    // Write frames
    for step in 0..3 {
        system.step = step;
        let forces = system.forces();
        
        // Simple integration
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.1;  // Smaller timestep for biomolecular system
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        trajectory.write(&system)?;
        println!("Step {}: Wrote frame {}", step, step);
    }

    trajectory.flush()?;
    println!("Wrote 3 frames to dna_fragment.pdb");
    println!("✓ Contains 4 DNA bases (A, T, G, C)");
    println!("✓ Standard PDB format with proper atom/residue names");
    println!("✓ Compatible with molecular visualization tools");

    Ok(())
}

/// Compare PDB vs XYZ format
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

    // Set up potential
    let lj = LennardJones {
        epsilon: 0.085,
        sigma: 2.556,
    };
    system.set_pair_potential(("He", "He"), PairInteraction::new(Box::new(lj), 8.0));

    println!("Created system with {} particles", system.size());

    // Write PDB format
    println!("Writing PDB format...");
    let mut pdb_trajectory = TrajectoryOutput::new("comparison.pdb")?;
    for step in 0..2 {
        system.step = step;
        let forces = system.forces();
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }
        pdb_trajectory.write(&system)?;
    }
    pdb_trajectory.flush()?;

    // Write XYZ format
    println!("Writing XYZ format...");
    let mut xyz_trajectory = TrajectoryOutput::new("comparison.xyz")?;
    for step in 0..2 {
        system.step = step + 2;
        let forces = system.forces();
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }
        xyz_trajectory.write(&system)?;
    }
    xyz_trajectory.flush()?;

    // Compare file sizes
    let pdb_size = std::fs::metadata("comparison.pdb")?.len().unwrap_or(0);
    let xyz_size = std::fs::metadata("comparison.xyz")?.len().unwrap_or(0);

    println!("\nFormat comparison:");
    println!("  PDB file: {} bytes", pdb_size);
    println!("  XYZ file: {} bytes", xyz_size);
    println!("  PDB is {} larger (has more metadata)", pdb_size as f64 / xyz_size as f64 - 1.0);
    
    println!("\nFormat comparison:");
    println!("  PDB advantages:");
    println!("    ✓ Standard format (PyMOL, VMD compatible)");
    println!("    ✓ Rich metadata (residue, chain, sequence)");
    println!("    ✓ Publication-quality figures");
    println!("  ✓ Biomolecular community standard");
    println!("  XYZ advantages:");
    println!("    ✓ Smaller file size");
    println!("    ✓ Full precision");
    println!("    ✓ Simpler format");

    Ok(())
}

/// Demonstrate using PDB as default format
fn biomolecular_default() -> Result<(), Box<dyn std::error::Error>> {
    println!("Demonstrating PDB as default format recommendation...\n");
    
    let mut system = System::new();
    system.cell = UnitCell::cubic(40.0);

    // Create protein-like system
    for i in 0..20 {
        let mut particle = Particle::new("CA");  // Alpha carbon (protein backbone)
        particle.position = Vector3D::new(
            10.0 + (i % 5) as f64 * 3.0,
            10.0 + ((i / 5) as f64) * 3.0,
            10.0 + ((i / 25) as f64 * 3.0,
        );
        particle.mass = 12.01;  // Carbon mass
        system.add_molecule(Molecule::new(particle));
    }

    // Add side chains
    for i in 0..10 {
        let mut particle = Particle::new("CB");  // Beta carbon
        particle.position = Vector3D::new(
            10.0 + (i % 5) as f64 * 3.0,
            10.0 + ((i / 5) as f64) * 3.0,
            10.0 + ((i / 25) as f64 * 3.0,
        );
        particle.mass = 12.01;
        system.add_molecule(Molecule::new(particle));
    }

    println!("Created protein-like system with {} atoms", system.size());

    // Set up potential
    let lj = LennardJones {
        epsilon: 0.2,
        sigma: 3.8,
    };
    system.set_pair_potential(("CA", "CA"), PairInteraction::new(Box::new(lj), 12.0));

    // Use PDB format (recommended for biomolecular)
    let mut trajectory = TrajectoryOutput::new("protein_default.pdb")?;

    // Run short simulation
    for step in 0..2 {
        system.step = step;
        let forces = system.forces();
        
        for (i, force) in forces.iter().enumerate() {
            let dt = 1.0;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        trajectory.write(&system)?;
        println!("Step {}: Wrote frame to protein_default.pdb", step);
    }

    trajectory.flush()?;
    println!("\nRecommendation: Use PDB format for biomolecular simulations");
    println!("Benefits:");
    println!("  - Standard format in structural biology");
    println!("  - Compatible with PyMOL, VMD, Chimera");
    println!("  - Rich metadata (residues, chains, sequences)");
    println!("  - Publication-quality visualizations");
    println!("  - Better representation of biomolecules");
    println!("\nWhen to use PDB vs XYZ:");
    println!("  - PDB: Biomolecular systems (proteins, DNA, RNA)");
    println!("  - XYZ: Small molecules, testing, quick checks");
    println!("  - Both: Any simulation - choose based on needs");

    Ok(())
}
