use gumol_core::TrajectoryBuilder;
use std::io::Write;

fn main() {
    // Test 1: Simple XYZ file (no chemfiles PDB parsing)
    eprintln!("Test 1: XYZ file...");
    let result = TrajectoryBuilder::new()
        .open("examples/data/xenon.xyz");
    match result {
        Ok(mut t) => {
            eprintln!("  Opened XYZ. Reading...");
            match t.read() {
                Ok(s) => eprintln!("  Read {} atoms", s.size()),
                Err(e) => eprintln!("  Read error: {}", e),
            }
        }
        Err(e) => eprintln!("  Open error: {}", e),
    }

    // Test 2: A minimal PDB
    eprintln!("Test 2: Minimal PDB...");
    let mut tmpfile = tempfile::Builder::new().suffix(".pdb").tempfile().unwrap();
    write!(tmpfile, "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1\nHETATM    1  O   RES X   1       0.000   0.000   0.000  1.00  0.00           O\nEND\n").unwrap();
    let result = TrajectoryBuilder::new().open(tmpfile.path());
    match result {
        Ok(mut t) => {
            eprintln!("  Opened minimal PDB. Reading...");
            match t.read() {
                Ok(s) => eprintln!("  Read {} atoms", s.size()),
                Err(e) => eprintln!("  Read error: {}", e),
            }
        }
        Err(e) => eprintln!("  Open error: {}", e),
    }

    // Test 3: The actual binary.pdb
    eprintln!("Test 3: binary.pdb...");
    let result = TrajectoryBuilder::new()
        .open("examples/data/binary.pdb");
    match result {
        Ok(mut t) => {
            eprintln!("  Opened binary.pdb. Reading...");
            match t.read() {
                Ok(s) => eprintln!("  Read {} atoms", s.size()),
                Err(e) => eprintln!("  Read error: {}", e),
            }
        }
        Err(e) => eprintln!("  Open error: {}", e),
    }

    eprintln!("All tests completed.");
}
