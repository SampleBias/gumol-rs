// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Saving properties of a system during a simulation

use gumol_core::System;

/// The `Output` trait defines the interface for all the quantities outputted by
/// the simulation during the run. An Output can be a text or a binary data
/// file, an image, a text log, …
pub trait Output {
    /// Whether this output uses a fresh, non-overwriting destination for a resumed segment.
    ///
    /// Custom implementations returning true are responsible for that guarantee.
    fn supports_experimental_npt_resume(&self) -> bool {
        false
    }
    /// Whether skipping integration steps would invalidate this output.
    fn requires_every_step(&self) -> bool {
        false
    }
    /// Function called once at the beginning of the simulation, which allows
    /// for some setup of the output if needed.
    fn setup(&mut self, _: &System) {}

    /// Write the output from the system.
    fn write(&mut self, system: &System);

    /// Write with physical time in fs when it is known. Existing outputs may
    /// ignore the time; `None` means that no physical time is available.
    fn write_with_time(&mut self, system: &System, _time_fs: Option<f64>) {
        self.write(system);
    }

    /// Function called once at the end of the simulation.
    fn finish(&mut self, _: &System) {}
}

mod tests;

macro_rules! write_output {
    ($this: expr, $($args: expr),* $(,)*) => (
        if let Err(err) = writeln!(&mut $this.file, $($args,)*) {
            panic!("could not write to file '{}': {}", $this.path.display(), err);
        }
    );
}

macro_rules! flush_output {
    ($this: expr) => {
        if let Err(err) = $this.file.flush() {
            panic!("could not flush file '{}': {}", $this.path.display(), err);
        }
    };
}

mod cell;
pub use self::cell::CellOutput;

mod constraints;
pub use self::constraints::ConstraintHistoryOutput;

mod stress;
pub use self::stress::StressOutput;

mod energy;
pub use self::energy::EnergyOutput;

mod custom;
pub use self::custom::{CustomOutput, CustomOutputError};

mod forces;
pub use self::forces::ForcesOutput;

mod properties;
pub use self::properties::PropertiesOutput;

mod trajectory;
pub use self::trajectory::TrajectoryOutput;

mod simple_xyz;
pub use self::simple_xyz::SimpleXYZOutput;

mod pdb;
pub use self::pdb::PDBOutput;

mod analysis;
pub use self::analysis::AnalysisOutput;
