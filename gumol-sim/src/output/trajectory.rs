// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::path::Path;

use super::Output;

use gumol_core::System;
use gumol_core::{OpenMode, Trajectory, TrajectoryBuilder, TrajectoryError};

/// The `TrajectoryOutput` allows to write the trajectory of the system to a
/// file, using any format supported by the [Chemfiles][chemfiles] library.
///
/// [chemfiles]: http://chemfiles.github.io
pub struct TrajectoryOutput {
    file: Trajectory,
    requires_time: bool,
}

impl TrajectoryOutput {
    /// Create a new `TrajectoryOutput` writing to `filename`. The file is
    /// replaced if it already exists. The file format is guessed from the
    /// extension. Please refer to the list of [supported formats][formats]
    /// for more information.
    ///
    /// [formats]: http://chemfiles.org/chemfiles/latest/formats.html
    pub fn new<P>(path: P) -> Result<TrajectoryOutput, TrajectoryError>
    where
        P: AsRef<Path>,
    {
        let requires_time =
            path.as_ref().extension().and_then(|ext| ext.to_str()).is_some_and(|ext| {
                ["gro", "xtc", "trr"].iter().any(|name| ext.eq_ignore_ascii_case(name))
            });
        let builder = TrajectoryBuilder::new().mode(OpenMode::Write);
        Ok(TrajectoryOutput {
            file: builder.open(path)?,
            requires_time,
        })
    }

    /// Create a new `TrajectoryOutput` writing to `filename` using the given
    /// `format`. The file is replaced if it already exists.
    ///
    /// Please refer to the list of [supported formats][formats] for more
    /// information.
    ///
    /// [formats]: http://chemfiles.org/chemfiles/latest/formats.html
    pub fn with_format<P>(path: P, format: &str) -> Result<TrajectoryOutput, TrajectoryError>
    where
        P: AsRef<Path>,
    {
        let builder = TrajectoryBuilder::new().mode(OpenMode::Write).format(format);
        Ok(TrajectoryOutput {
            file: builder.open(path)?,
            requires_time: ["gro", "xtc", "trr"]
                .iter()
                .any(|name| format.eq_ignore_ascii_case(name)),
        })
    }
}

impl Output for TrajectoryOutput {
    fn write(&mut self, system: &System) {
        self.write_with_time(system, system.simulation_time_fs());
    }

    fn write_with_time(&mut self, system: &System, time_fs: Option<f64>) {
        assert!(time_fs.is_some() || !self.requires_time,
            "trajectory format requires known physical time; choose a format without physical timestamps or establish a time origin");
        self.file.write_with_time(system, time_fs).unwrap_or_else(|err| {
            panic!("Error while writing trajectory: {err}");
        });
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::test_output;
    use super::*;
    use gumol_core::{Molecule, Particle, UnitCell};

    #[test]
    fn direct_timed_trajectory_write_requires_a_clock() {
        let dir = tempfile::tempdir().unwrap();
        for extension in ["gro", "xtc", "trr"] {
            let path = dir.path().join(format!("trajectory.{extension}"));
            let mut output = TrajectoryOutput::new(path).unwrap();
            let mut system = System::with_cell(UnitCell::cubic(10.0));
            system.add_molecule(Molecule::new(Particle::new("Ar")));
            assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(
                || output.write(&system)
            ))
            .is_err());
            system.set_simulation_time_fs(Some(2.0));
            output.write(&system);
        }
    }

    #[test]
    fn cell() {
        test_output(
            |path| Box::new(TrajectoryOutput::with_format(path, "XYZ").unwrap()),
            "2
            Properties=species:S:1:pos:R:3 Lattice=\"10 0 0 0 10 0 0 0 10\"
            F 0 0 0
            F 1.3 0 0
            ",
        );
    }
}
