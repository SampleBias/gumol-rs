// Gumol - ForceCap Component Example
// This example demonstrates using the ForceCap component directly
// for modular force capping in simulation pipelines

use gumol_core::force_cap::ForceCap;
use gumol_core::*;
use gumol_sim::md::Integrator;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Initialize logger
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();

    println!("=== ForceCap Component Example ===\n");

    // Example 1: Using ForceCap directly
    println!("--- Example 1: Using ForceCap directly ---");
    {
        let forces = vec![
            Vector3D::new(100.0, 0.0, 0.0),
            Vector3D::new(0.0, 1000.0, 0.0), // Will be capped
            Vector3D::new(0.0, 0.0, 50.0),
            Vector3D::new(0.0, 2000.0, 0.0), // Will be capped
        ];

        println!("Original forces:");
        for (i, f) in forces.iter().enumerate() {
            println!("  Particle {}: {:.2}", i, f.norm());
        }

        // Create ForceCap component
        let force_cap = ForceCap::new(Some(500.0));

        // Apply force capping
        let mut forces_capped = forces.clone();
        force_cap.apply(&mut forces_capped);

        println!("\nCapped forces (cap = 500.0):");
        for (i, f) in forces_capped.iter().enumerate() {
            println!("  Particle {}: {:.2}", i, f.norm());
        }

        println!("Capped {} forces", force_cap.capped_count());
    }
    println!();

    // Example 2: ForceCap with custom warning threshold
    println!("--- Example 2: Custom warning threshold ---");
    {
        let forces = vec![
            Vector3D::new(0.0, 450.0, 0.0), // Approaches cap
            Vector3D::new(0.0, 550.0, 0.0), // Exceeds cap
        ];

        // Create ForceCap with 80% warning threshold
        let force_cap = ForceCap::with_warning_threshold(Some(500.0), 0.8);

        println!("Warning threshold: {:.0}% of cap", force_cap.get_warning_threshold() * 100.0);

        let mut forces_capped = forces.clone();
        force_cap.apply(&mut forces_capped);

        println!("Forces capped: {}", force_cap.capped_count());
    }
    println!();

    // Example 3: ForceCap in simulation pipeline
    println!("--- Example 3: ForceCap in simulation pipeline ---");
    simulate_with_force_cap()?;
    println!();

    // Example 4: ForceCap with System integration
    println!("--- Example 4: ForceCap with System API ---");
    simulate_system_force_cap()?;
    println!();

    println!("=== Summary ===");
    println!("ForceCap component provides modular force capping:");
    println!("  - Can be used directly on force vectors");
    println!("  - Integrates with System force_capping API");
    println!("  - Thread-safe for parallel computation");
    println!("  - Customizable warning thresholds");
    println!("  - Can be used anywhere in simulation pipeline");

    Ok(())
}

/// Simulate with ForceCap in custom pipeline
fn simulate_with_force_cap() -> Result<(), Box<dyn std::error::Error>> {
    let mut system = System::new();
    system.cell = UnitCell::cubic(20.0);

    // Add some particles
    for i in 0..5 {
        let mut particle = Particle::new("Ar");
        particle.position = Vector3D::new(5.0 + i as f64 * 1.0, 10.0, 10.0);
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

    // Create ForceCap component
    let force_cap = ForceCap::new(Some(500.0));

    // Simulation loop
    for step in 0..3 {
        // Compute forces
        let mut forces = system.forces();

        // Apply force capping directly
        force_cap.apply(&mut forces);

        // Check results
        let max_force = forces.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);
        println!(
            "Step {}: Max force = {:.2}, Capped = {}",
            step,
            max_force,
            force_cap.capped_count()
        );

        // Reset counter for next step
        force_cap.reset_counter();
    }

    Ok(())
}

/// Simulate with System's force capping API
fn simulate_system_force_cap() -> Result<(), Box<dyn std::error::Error>> {
    let mut system = System::new();
    system.cell = UnitCell::cubic(20.0);

    // Add some particles
    for i in 0..5 {
        let mut particle = Particle::new("Ar");
        particle.position = Vector3D::new(5.0 + i as f64 * 1.0, 10.0, 10.0);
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

    // Use System's force capping API
    system.set_force_capping(Some(500.0));

    // Simulation loop
    for step in 0..3 {
        let forces = system.forces();
        let max_force = forces.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);
        println!("Step {}: Max force = {:.2}", step, max_force);
    }

    // Disable force capping
    system.disable_force_capping();
    println!("Force capping disabled");

    Ok(())
}
