// Test with smaller system to debug SIGFPE
#![allow(clippy::cast_lossless)]

use gumol_core::energy::{LennardJones, PairInteraction};
use gumol_core::units;
use gumol_core::{Molecule, Particle, System, UnitCell, Vector3D};

use gumol_sim::output::{EnergyOutput, TrajectoryOutput};
use gumol_sim::{BoltzmannVelocities, InitVelocities};
use gumol_sim::{MolecularDynamics, Simulation};

#[cfg(feature = "gpu")]
use gumol_gpu::{GpuAccelerator, GpuForceProvider, GpuProfile};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut system = System::with_cell(UnitCell::cubic(35.0));

    // Create a cubic crystal of Argon (3^3 = 27 atoms for easier debugging)
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                let position = Vector3D::new(i as f64 * 3.4, j as f64 * 3.4, k as f64 * 3.4);
                let particle = Particle::with_position("Ar", position);
                system.add_molecule(Molecule::new(particle));
            }
        }
    }

    println!("Created system with {} atoms", system.size());

    let lj = Box::new(LennardJones {
        sigma: units::from(3.4, "A")?,
        epsilon: units::from(1.0, "kJ/mol")?,
    });
    system.set_pair_potential(("Ar", "Ar"), PairInteraction::new(lj, units::from(8.5, "A")?));

    println!("Setting velocities...");
    let mut velocities = BoltzmannVelocities::new(units::from(300.0, "K")?);
    velocities.seed(129);

    println!("About to call init()...");
    velocities.init(&mut system);
    println!("Velocities initialized successfully");

    println!("Temperature after init: {}", system.temperature());

    // Enable GPU acceleration when available
    #[cfg(feature = "gpu")]
    {
        if GpuAccelerator::is_available() {
            let profile = GpuProfile::gtx_1050();
            let accelerator = GpuAccelerator::with_profile(profile)?;
            println!("GPU: {} ({})", accelerator.device_info(), accelerator.profile().name);
            system.set_force_provider(std::sync::Arc::new(GpuForceProvider::new(accelerator)));
        } else {
            println!("GPU not available, using CPU");
        }
    }

    #[cfg(not(feature = "gpu"))]
    {
        println!("Build with --features gpu for GPU acceleration");
    }

    let md = MolecularDynamics::new(units::from(1.0, "fs")?);
    let mut simulation = Simulation::new(Box::new(md));

    let trajectory_out = Box::new(TrajectoryOutput::new("trajectory_small.xyz")?);
    simulation.add_output_with_frequency(trajectory_out, 10);

    let energy_out = Box::new(EnergyOutput::new("energy_small.dat")?);
    simulation.add_output(energy_out);

    println!("Starting simulation...");
    simulation.run(&mut system, 100);
    println!("Simulation complete!");

    println!("Final temperature: {}", system.temperature());
    println!(
        "Final energy: E_pot={}, E_kin={}",
        system.potential_energy(),
        system.kinetic_energy()
    );

    Ok(())
}
