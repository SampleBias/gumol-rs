// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Simple XYZ trajectory output that bypasses chemfiles to avoid SIGFPE

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use super::Output;
use gumol_core::System;

/// Simple XYZ trajectory output that writes directly without using chemfiles.
///
/// This avoids potential SIGFPE issues in the chemfiles C library
/// when converting System to Frame.
pub struct SimpleXYZOutput {
    file: BufWriter<File>,
    path: PathBuf,
}

impl SimpleXYZOutput {
    /// Create a new `SimpleXYZOutput` writing to `filename`.
    /// The file is replaced if it already exists.
    pub fn new<P>(path: P) -> std::io::Result<SimpleXYZOutput>
    where
        P: AsRef<Path>,
    {
        let file = BufWriter::new(File::create(path.as_ref())?);
        Ok(SimpleXYZOutput {
            file,
            path: path.as_ref().to_owned(),
        })
    }
}

impl Output for SimpleXYZOutput {
    fn write(&mut self, system: &System) {
        // Extended XYZ: 3×3 cell matrix (row-major), orthorhombic edges along x, y, z.
        let a = system.cell.a();
        let b = system.cell.b();
        let c = system.cell.c();
        let header = format!(
            "{}\nLattice=\"{} {} {} {} {} {} {} {} {}\"",
            system.size(),
            a,
            0.0,
            0.0,
            0.0,
            b,
            0.0,
            0.0,
            0.0,
            c
        );
        write_output!(self, "{}", header);

        // Write atoms
        let particles = system.particles();
        for i in 0..system.size() {
            let name = &particles.name[i];
            let pos = &particles.position[i];
            write_output!(self, "{} {:.6} {:.6} {:.6}", name, pos[0], pos[1], pos[2]);
        }

        // Flush to ensure data is written
        flush_output!(self);
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::test_output;
    use super::*;

    #[test]
    fn simple_xyz() {
        test_output(
            |path| Box::new(SimpleXYZOutput::new(path).unwrap()),
            "2
Lattice=\"10 0 0 0 10 0 0 0 10\"
F 0.000000 0.000000 0.000000
F 1.300000 0.000000 0.000000
",
        );
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn write_failure_is_reported() {
        let mut output = SimpleXYZOutput::new("/dev/full").unwrap();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            output.write(&super::super::tests::testing_system());
        }));
        assert!(result.is_err());
    }
}
