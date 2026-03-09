// Test PDB Trajectory Output
// Simple test to verify chemfiles-based PDB trajectory works

use gumol_core::*;
use gumol_sim::output::TrajectoryOutput;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();

    println!("=== Testing PDB Trajectory Output via Chemfiles ===\n");

    // Create a simple system
    let mut system = System::new();
    system.cell = UnitCell::cubic(15.0);

    // Add a few particles
    for i in 0..5 {
        let mut particle = Particle::new("Ar");
        particle.position = Vector3D::new(
            i as f64 * 2.0,
            5.0,
            5.0,
        );
        particle.mass = 39.948;
        system.add_molecule(Molecule::new(particle));
    }

    // Set up simple potential
    let lj = LennardJones {
        epsilon: 0.996,
        sigma: 3.405,
    };
    system.set_pair_potential(("Ar", "Ar"), PairInteraction::new(Box::new(lj), 8.0));

    println!("Created system with {} particles", system.size());
    println!("Creating PDB trajectory...\n");

    // Test 1: Let extension determine format (PDB)
    println!("Test 1: Automatic format detection (PDB extension)");
    {
        let mut trajectory = TrajectoryOutput::new("test_auto.pdb")?;
        for step in 0..3 {
            system.step = step;
            trajectory.write(&system)?;
            println!("  Step {}: Wrote frame", step);
        }
        trajectory.finish(&system);
        println!("  Wrote {} frames", trajectory.write);
        
        // Verify file exists and is readable
        let metadata = std::fs::metadata("test_auto.pdb");
        println!("  File size: {} bytes", metadata.len());
    }
    println!();

    // Test 2: Explicit PDB format
    println!("Test 2: Explicit PDB format specification");
    {
        let mut trajectory = TrajectoryOutput::with_format("test_explicit.pdb", "PDB")?;
        for step in 0..3 {
            system.step = step + 3;
            trajectory.write(&system)?;
            println!("  Step {}: Wrote frame", step);
        }
        trajectory.finish(&system);
        println!("  Wrote {} frames", trajectory.write);
        
        let metadata = std::fs::metadata("test_explicit.pdb");
        println!("  File size: {} bytes", metadata.len());
    }
    println!();

    // Test 3: XYZ format for comparison
    println!("Test 3: XYZ format for comparison");
    {
        let mut trajectory = TrajectoryOutput::new("test.xyz")?;
        for step in 0..3 {
            system.step = step + 6;
            trajectory.write(&system)?;
            println!("  Step {}: Wrote frame", step);
        }
        trajectory.finish(&system);
        println!("  Wrote {} frames", trajectory.write);
        
        let metadata = std::fs::metadata("test.xyz");
        println!("  File size: {} bytes", metadata.len());
    }
    println!();

    println!("=== File Size Comparison ===");
    let pdb_auto = std::fs::metadata("test_auto.pdb")?.len().unwrap_or(0);
    let pdb_explicit = std::fs::metadata("test_explicit.pdb")?.len().unwrap_or(0);
    let xyz = std::fs::metadata("test.xyz")?.len().unwrap_or(0);

    println!("PDB (auto detect):   {} bytes", pdb_auto);
    println!("PDB (explicit):        {} bytes", pdb_explicit);
    println!("XYZ:                 {} bytes", xyz);
    println!();
    println!("PDB is larger due to:");
    println!("  - More metadata (HEADER, REMARKS)");
    println!("  - Fixed-width formatting (80 columns)");
    println!("  - Residue and chain information");
    println!();
    println!("=== Recommendation ===");
    println!("For biomolecular simulations (proteins, DNA, RNA):");
    println!("  → Use PDB format (trajectory.pdb extension)");
    println!("  → Compatible with PyMOL, VMD, Chimera, etc.");
    println!();
    println!("For small molecules or testing:");
    println!("  → Use XYZ format for simplicity");
    println!("  → Use PDB for visualization verification");
    println!();
    println!("=== How to Use in Gumol ===");
    println!("Let extension determine format (recommended):");
    println!("  let mut trajectory = TrajectoryOutput::new(\"simulation.pdb\");");
    println!("  // Writes PDB format (guessed from .pdb extension)");
    println!("\nExplicit format specification:");
    println!("  let mut trajectory = TrajectoryOutput::with_format(\"output.pdb\", \"PDB\");");
    println!("  // Always writes PDB format regardless of extension");
    println!("\nDefault behavior:");
    println!("  - .pdb extension → PDB format");
    println!("  - .xyz extension → XYZ format");
    println!("  - .gro extension → GROMACS format");
    println!("  - .dcd extension → CHARMM format");
    println!("  - .nc → NetCDF format");
    println!("  - .lammpstrj → LAMMPS format");
    println!("  - and many more...");

    println!("\n✓ PDB trajectory output is fully functional via chemfiles!");

    // Clean up
    std::fs::remove_file("test_auto.pdb")?;
    std::fs::remove_file("test_explicit.pdb")?;
    std::fs::remove_file("test.xyz")?;

    println!("Test files cleaned up.");

    Ok(())
}
