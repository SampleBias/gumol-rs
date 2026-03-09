// Gumol - PDB Trajectory Output Example for Radiation Work
// This example demonstrates PDB trajectory output with radiation-specific metadata

use gumol_core::*;
use gumol_sim::output::PDBOutput;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Initialize logger
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();

    println!("=== PDB Trajectory Output for Radiation Work ===\n");

    // Example 1: Basic PDB output
    println!("--- Example 1: Basic PDB trajectory ---");
    basic_pdb_output()?;
    println!();

    // Example 2: PDB with radiation metadata
    println!("--- Example 2: PDB with radiation metadata ---");
    radiation_pdb_output()?;
    println!();

    // Example 3: PDB with damaged atom tracking
    println!("--- Example 3: PDB with damaged atom tracking ---");
    damaged_atom_tracking()?;
    println!();

    // Example 4: Full radiation simulation with PDB output
    println!("--- Example 4: Full radiation simulation ---");
    full_radiation_simulation()?;
    println!();

    println!("=== Summary ===");
    println!("PDB output provides:");
    println!("  - Standard PDB format (compatible with PyMOL, VMD, etc.)");
    println!("  - Radiation-specific metadata in REMARK records");
    println!("  - Beam energy and type information");
    println!("  - Damaged atom tracking");
    println!("  - Force magnitude tracking (occupancy column)");
    println!("  - Energy information (B-factor column)");
    println!("  - Multiple frame support for trajectories");

    Ok(())
}

/// Basic PDB trajectory output
fn basic_pdb_output() -> Result<(), Box<dyn std::error::Error>> {
    // Create a simple system
    let mut system = System::new();
    system.cell = UnitCell::cubic(20.0);

    // Add argon atoms
    for i in 0..10 {
        let mut particle = Particle::new("Ar");
        particle.position = Vector3D::new(
            5.0 + i as f64 * 1.0,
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

    // Create PDB output with radiation metadata
    let mut pdb_output = PDBOutput::new("trajectory_basic.pdb")?;
    pdb_output.set_simulation_type("equilibration");

    // Write multiple frames
    for step in 0..5 {
        system.step = step;
        let forces = system.forces();

        // Simple integration (update positions)
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        // Write frame
        pdb_output.write(&system)?;
        println!("Step {}: Written frame {}", step, pdb_output.frame_count());
    }

    pdb_output.flush()?;
    println!("Wrote {} frames to trajectory_basic.pdb", pdb_output.frame_count());

    Ok(())
}

/// PDB output with radiation metadata
fn radiation_pdb_output() -> Result<(), Box<dyn std::error::Error>> {
    // Create system
    let mut system = System::new();
    system.cell = UnitCell::cubic(25.0);

    // Add particles
    for i in 0..8 {
        let mut particle = Particle::new("C");
        particle.position = Vector3D::new(
            8.0 + (i % 4) as f64 * 2.0,
            8.0 + (i / 4) as f64 * 2.0,
            8.0,
        );
        particle.mass = 12.011;  // Carbon mass
        system.add_molecule(Molecule::new(particle));
    }

    // Set up simple LJ potential
    let lj = LennardJones {
        epsilon: 0.2,
        sigma: 3.4,
    };
    system.set_pair_potential(("C", "C"), PairInteraction::new(Box::new(lj), 10.0));

    println!("Created system with {} particles", system.size());

    // Create PDB output with radiation metadata
    let mut pdb_output = PDBOutput::new("trajectory_radiation.pdb")?;
    pdb_output.set_simulation_type("radiation_damage");
    pdb_output.set_beam_energy(10.0);  // 10 MeV proton
    pdb_output.set_beam_type("proton");

    // Simulate radiation event
    println!("Simulating radiation event...");

    for step in 0..5 {
        system.step = step;

        // Inject high-energy particle at step 2
        if step == 2 {
            println!("Step {}: Injecting high-energy particle", step);
            system.particles_mut().velocity[0] = Vector3D::new(100.0, 0.0, 0.0);
        }

        let forces = system.forces();
        let max_force = forces.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);
        
        // Integration
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        println!("Step {}: Max force = {:.2} kJ/mol/nm", step, max_force);

        // Write frame
        pdb_output.write(&system)?;
    }

    pdb_output.flush()?;
    println!("Wrote {} frames to trajectory_radiation.pdb", pdb_output.frame_count());

    Ok(())
}

/// PDB output with damaged atom tracking
fn damaged_atom_tracking() -> Result<(), Box<dyn std::error::Error>> {
    // Create system
    let mut system = System::new();
    system.cell = UnitCell::cubic(20.0);

    // Add particles
    for i in 0..6 {
        let mut particle = Particle::new("N");
        particle.position = Vector3D::new(
            5.0 + (i % 3) as f64 * 1.0,
            10.0,
            10.0,
        );
        particle.mass = 14.007;  // Nitrogen mass
        system.add_molecule(Molecule::new(particle));
    }

    // Set up simple potential
    let lj = LennardJones {
        epsilon: 0.3,
        sigma: 3.3,
    };
    system.set_pair_potential(("N", "N"), PairInteraction::new(Box::new(lj), 10.0));

    println!("Created system with {} particles", system.size());

    // Create PDB output with damage tracking
    let mut pdb_output = PDBOutput::new("trajectory_damage.pdb")?;
    pdb_output.set_simulation_type("radiation_damage_tracking");
    pdb_output.set_beam_energy(50.0);  // 50 MeV alpha particle
    pdb_output.set_beam_type("alpha");

    // Simulate with damage tracking
    println!("Simulating with damaged atom tracking...");

    for step in 0..5 {
        system.step = step;

        // Identify damaged atoms (high force atoms)
        let forces = system.forces();
        let mut damaged = Vec::new();
        for (i, force) in forces.iter().enumerate() {
            if force.norm() > 100.0 {
                damaged.push(i);
            }
        }

        // Mark damaged atoms in output
        if !damaged.is_empty() {
            pdb_output.set_damaged_atoms(&damaged);
            println!("Step {}: Damaged atoms: {:?}", step, damaged);
        } else {
            pdb_output.clear_damaged_atoms();
        }

        // Simple integration
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        // Write frame
        pdb_output.write(&system)?;
    }

    pdb_output.flush()?;
    println!("Wrote {} frames to trajectory_damage.pdb", pdb_output.frame_count());

    Ok(())
}

/// Full radiation simulation with PDB output
fn full_radiation_simulation() -> Result<(), Box<dyn std::error::Error>> {
    // Create system (DNA fragment)
    let mut system = System::new();
    system.cell = UnitCell::cubic(30.0);

    // Add nucleotides (simplified representation)
    for i in 0..10 {
        let mut particle = if i % 4 == 0 {
            Particle::new("P")  // Phosphorus
        } else if i % 4 == 1 {
            Particle::new("O")  // Oxygen
        } else if i % 4 == 2 {
            Particle::new("C")  // Carbon
        } else {
            Particle::new("H")  // Hydrogen
        };

        particle.position = Vector3D::new(
            5.0 + (i % 4) as f64 * 3.0,
            10.0 + (i / 4) as f64 * 3.0,
            10.0,
        );
        particle.mass = if i % 4 == 0 {
            30.97  // P
        } else if i % 4 == 1 {
            16.00  // O
        } else if i % 4 == 2 {
            12.01  // C
        } else {
            1.008  // H
        };
        system.add_molecule(Molecule::new(particle));
    }

    // Set up simple potential
    let lj = LennardJones {
        epsilon: 0.2,
        sigma: 3.4,
    };
    system.set_pair_potential(("A", "A"), PairInteraction::new(Box::new(lj), 12.0));

    println!("Created DNA fragment with {} particles", system.size());

    // Create PDB output
    let mut pdb_output = PDBOutput::new("radiation_simulation.pdb")?;
    pdb_output.set_simulation_type("DNA_radiation_damage");
    pdb_output.set_beam_energy(100.0);  // 100 MeV heavy ion
    pdb_output.set_beam_type("iron");

    // Enable force capping for stability
    system.set_force_capping(Some(500.0));
    println!("Enabled force capping at 500.0 kJ/mol/nm");

    // Simulation loop
    println!("Running radiation damage simulation...");
    for step in 0..10 {
        system.step = step;

        // Inject radiation at step 3
        if step == 3 {
            println!("Step {}: Radiation strike!", step);
            system.particles_mut().velocity[0] = Vector3D::new(200.0, 100.0, 50.0);
        }

        let forces = system.forces();
        let max_force = forces.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);
        let pe = system.potential_energy();
        let ke = system.kinetic_energy();
        let te = system.total_energy();

        // Identify damaged atoms
        let damaged: Vec<usize> = forces.iter()
            .enumerate()
            .filter(|&(_, f)| f.norm() > 200.0)
            .map(|(i, _)| i)
            .collect();

        if !damaged.is_empty() {
            pdb_output.set_damaged_atoms(&damaged);
            println!("Step {}: {} atoms damaged", step, damaged.len());
        } else {
            pdb_output.clear_damaged_atoms();
        }

        // Simple integration
        for (i, force) in forces.iter().enumerate() {
            let dt = 0.5;
            let mass = system.particles().mass[i];
            let acceleration = force / mass;
            system.particles_mut().velocity[i] += acceleration * dt;
            system.particles_mut().position[i] += system.particles().velocity[i] * dt;
        }

        println!("Step {}: Max F = {:.2}, PE = {:.2}, KE = {:.2}, TE = {:.2}",
                 step, max_force, pe, ke, te);

        // Write frame
        pdb_output.write(&system)?;
    }

    pdb_output.flush()?;
    println!("\nSimulation complete!");
    println!("Wrote {} frames to radiation_simulation.pdb", pdb_output.frame_count());
    println!("File can be opened in PyMOL, VMD, Chimera, etc.");

    Ok(())
}
