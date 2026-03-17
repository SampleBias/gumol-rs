use gumol_core::{TrajectoryBuilder, read_molecule};

fn main() {
    eprintln!("Step 1: Reading binary.pdb...");
    let mut trajectory = TrajectoryBuilder::new()
        .open("examples/data/binary.pdb")
        .expect("Failed to open binary.pdb");

    eprintln!("Step 2: Reading frame...");
    let system = trajectory.read().expect("Failed to read frame");
    eprintln!("  System has {} atoms", system.size());

    eprintln!("Step 3: Reading CO2.pdb molecule...");
    let co2 = read_molecule("examples/data/CO2.pdb").expect("Failed to read CO2");
    eprintln!("  CO2 has {} atoms", co2.size());

    eprintln!("Step 4: Reading H2O.pdb molecule...");
    let h2o = read_molecule("examples/data/H2O.pdb").expect("Failed to read H2O");
    eprintln!("  H2O has {} atoms", h2o.size());

    eprintln!("Step 5: All reads successful!");
}
