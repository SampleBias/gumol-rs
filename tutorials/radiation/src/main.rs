//! Radiation workflow tutorial stub — points to TOML examples and docs/WORKFLOWS.md.
//!
//! Run from repo root:
//! ```text
//! cargo run --manifest-path tutorials/radiation/Cargo.toml --release
//! ```
//!
//! For end-to-end CLI workflows, prefer:
//! ```text
//! cargo build --release
//! ./target/release/gumol examples/water_md_force_cap.toml
//! ./target/release/gumol examples/cascade_argon.toml
//! ./target/release/gumol examples/protein_radiation_report.toml
//! ```

use gumol::input::Input;
use gumol::sim::radiation::run_radiation_report;

fn main() {
    println!("Gumol radiation workflow tutorial\n");
    println!("Full guide: docs/WORKFLOWS.md\n");
    println!("TOML examples (run with ./target/release/gumol <file>):");
    println!("  Tier 1 — MD + force capping:  examples/water_md_force_cap.toml");
    println!("  Tier 2 — Material cascade:    examples/cascade_argon.toml");
    println!("  Tier 3 — PDB + radiation:     examples/protein_radiation_report.toml");
    println!();

    // Smoke: parse the Tier 3 fixture and run the radiation report (no MD).
    let path = "examples/protein_radiation_report.toml";
    match Input::new(path) {
        Ok(input) => match input.read() {
            Ok(config) => {
                if let Some(ref rad) = config.radiation {
                    println!("Running radiation report from {path} ...");
                    if let Err(err) = run_radiation_report(rad, &config.system) {
                        eprintln!("radiation report failed: {err}");
                        std::process::exit(1);
                    }
                    println!("Radiation report completed.");
                } else {
                    eprintln!("no [radiation] block in {path}");
                    std::process::exit(1);
                }
            }
            Err(err) => {
                eprintln!("failed to read {path}: {err}");
                std::process::exit(1);
            }
        },
        Err(err) => {
            eprintln!("invalid input {path}: {err}");
            std::process::exit(1);
        }
    }
}
