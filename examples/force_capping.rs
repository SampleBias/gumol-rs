// Gumol - Force Capping Example
// This example demonstrates force capping for radiation damage simulations
//
// Force capping is critical for radiation damage simulations to prevent
// numerical instability when high-energy particles generate extremely large forces.

use gumol_core::*;
use gumol_sim::md::Integrator;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Initialize logger
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();

    println!("=== Force Capping Example for Radiation Damage ===\n");

    // Create a simple system with argon atoms
    let mut system = System::new();
    system.cell = UnitCell::cubic(20.0);  // 20 nm cubic box

    // Add some argon atoms
    for i in 0..10 {
        let mut particle = Particle::new("Ar");
        particle.mass = 39.948;  // Argon mass in amu
        particle.position = Vector3D::new(
            5.0 + i as f64 * 1.0,
            10.0,
            10.0,
        );
        particle.velocity = Vector3D::new(0.0, 0.0, 0.0);
        system.add_molecule(Molecule::new(particle));
    }

    // Set up Lennard-Jones potential
    let pair = PairInteraction::new(
        Box::new(LennardJones {
            epsilon: 0.996,  // kJ/mol
            sigma: 3.405,    // Angstroms
        }),
        10.0,  // Cutoff distance in Angstroms
    );

    system.set_pair_potential(("Ar", "Ar"), pair);

    println!("System created with {} particles\n", system.size());

    // Compute forces WITHOUT force capping
    println!("--- Computing forces WITHOUT force capping ---");
    system.disable_force_capping();
    let forces_uncapped = system.forces();

    let max_force_uncapped = forces_uncapped.iter()
        .map(|f| f.norm())
        .fold(0.0_f64, f64::max);

    println!("Maximum force (uncapped): {:.2} kJ/mol/nm", max_force_uncapped);
    println!();

    // Now enable force capping
    println!("--- Enabling force capping at 500.0 kJ/mol/nm ---");
    system.set_force_capping(Some(500.0));

    // Compute forces WITH force capping
    let forces_capped = system.forces();

    let max_force_capped = forces_capped.iter()
        .map(|f| f.norm())
        .fold(0.0_f64, f64::max);

    println!("Maximum force (capped): {:.2} kJ/mol/nm", max_force_capped);
    println!();

    // Compare results
    println!("--- Comparison ---");
    println!("Force reduction: {:.2}%",
             100.0 * (1.0 - max_force_capped / max_force_uncapped));
    println!();

    // Simulate a radiation damage scenario
    println!("=== Simulating Radiation Damage ===\n");

    // Give one particle a high-energy "kick" (simulating radiation impact)
    let high_energy_particle = 0;
    system.particles_mut().velocity[high_energy_particle] = Vector3D::new(
        500.0,  // Very high velocity in nm/fs
        0.0,
        0.0,
    );

    println!("Particle {} given high-energy radiation kick (500 nm/fs)", high_energy_particle);
    println!();

    // Run a few MD steps WITHOUT force capping
    println!("--- MD Integration WITHOUT force capping ---");
    system.disable_force_capping();
    let mut integrator = gumol_sim::md::VelocityVerlet::new(0.5);  // 0.5 fs timestep
    integrator.setup(&system);

    for step in 0..5 {
        integrator.integrate(&mut system);
        let forces = system.forces();
        let max_f = forces.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);
        println!("Step {}: Max force = {:.2} kJ/mol/nm", step, max_f);
    }
    println!();

    // Reset system
    system.particles_mut().velocity[high_energy_particle] = Vector3D::new(500.0, 0.0, 0.0);

    // Run a few MD steps WITH force capping
    println!("--- MD Integration WITH force capping (500.0 kJ/mol/nm) ---");
    system.set_force_capping(Some(500.0));
    let mut integrator_capped = gumol_sim::md::VelocityVerlet::new(0.5);
    integrator_capped.setup(&system);

    for step in 0..5 {
        integrator_capped.integrate(&mut system);
        let forces = system.forces();
        let max_f = forces.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);
        println!("Step {}: Max force = {:.2} kJ/mol/nm", step, max_f);
    }
    println!();

    println!("=== Summary ===");
    println!("Force capping successfully limited extreme forces during radiation event");
    println!("This prevents numerical instability and allows stable simulation");
    println!("of radiation damage in biological systems.");
    println!();
    println!("Recommendations:");
    println!("- Set force cap based on your system and timestep");
    println!("- Typical values: 100-1000 kJ/mol/nm for radiation simulations");
    println!("- Monitor warnings for forces approaching the cap");
    println!("- Disable force capping for normal simulations without radiation");

    Ok(())
}
