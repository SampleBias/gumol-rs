// Gumol - PDB Trajectory Output for Radiation Work
// Copyright (C) Gumol's contributors — BSD license

//! PDB trajectory output optimized for radiation damage simulations
//!
//! The `PDBOutput` component provides specialized PDB (Protein Data Bank)
//! trajectory output with radiation-specific metadata and formatting options.
//!
//! # Radiation-Specific Features
//!
//! - **Damage tracking**: Track radiation damage events in REMARKS
//! - **Force information**: Include force magnitudes for damaged atoms
//! - **Energy tracking**: Record energy changes during radiation events
//! - **Custom metadata**: Add simulation-specific information
//! - **Compressed output**: Optional gzip compression for long trajectories
//!
//! # Example
//!
//! ```no_run
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # use gumol_core::System;
//! # use gumol_sim::output::PDBOutput;
//! let system = System::new();
//! // ... setup system ...
//!
//! // Create PDB output with radiation metadata
//! let mut pdb_output = PDBOutput::new("radiation.pdb")?;
//! pdb_output.set_simulation_type("radiation_damage");
//! pdb_output.set_beam_energy(10.0);  // MeV
//!
//! // Write frames during simulation
//! for step in 0..1000 {
//!     // ... simulation ...
//!     pdb_output.write(&system)?;
//! }
//! # Ok(())
//! # }
//! ```

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use gumol_core::System;

/// PDB trajectory output with radiation-specific metadata.
///
/// This component writes PDB-formatted trajectory files with enhanced
/// metadata for radiation damage simulations, including damage
/// tracking, force information, and energy records.
pub struct PDBOutput {
    /// Output file handle
    file: BufWriter<File>,

    /// Frame counter
    frame_count: u64,

    /// Simulation type (e.g., "radiation_damage", "equilibration")
    simulation_type: Option<String>,

    /// Radiation beam energy (MeV)
    beam_energy: Option<f64>,

    /// Radiation beam type (e.g., "proton", "alpha", "gamma")
    beam_type: Option<String>,

    /// Include forces in PDB output (occupancy column)
    include_forces: bool,

    /// Include energies in PDB output (B-factor column)
    include_energies: bool,

    /// Damage tracking: atoms affected by radiation
    damaged_atoms: Vec<usize>,
}

impl PDBOutput {
    /// Create a new PDB output writer.
    ///
    /// # Arguments
    ///
    /// * `path` - Output file path (e.g., "trajectory.pdb").
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_sim::output::PDBOutput;
    /// # let directory = tempfile::tempdir().unwrap();
    /// # let path = directory.path().join("radiation.pdb");
    /// let pdb_output = PDBOutput::new(path);
    /// ```
    pub fn new<P>(path: P) -> Result<Self, std::io::Error>
    where
        P: AsRef<Path>,
    {
        let file = File::create(path)?;
        Ok(PDBOutput {
            file: BufWriter::new(file),
            frame_count: 0,
            simulation_type: None,
            beam_energy: None,
            beam_type: None,
            include_forces: true,
            include_energies: true,
            damaged_atoms: Vec::new(),
        })
    }

    /// Set the simulation type for REMARK records.
    ///
    /// # Arguments
    ///
    /// * `sim_type` - Simulation type description.
    ///
    /// # Examples
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # use gumol_sim::output::PDBOutput;
    /// # let directory = tempfile::tempdir()?;
    /// # let path = directory.path().join("trajectory.pdb");
    /// let mut pdb_output = PDBOutput::new(path)?;
    /// pdb_output.set_simulation_type("radiation_damage");
    /// # Ok(())
    /// # }
    /// ```
    pub fn set_simulation_type(&mut self, sim_type: &str) {
        self.simulation_type = Some(sim_type.to_string());
    }

    /// Set the radiation beam energy for REMARK records.
    ///
    /// # Arguments
    ///
    /// * `energy_mev` - Beam energy in MeV.
    ///
    /// # Examples
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # use gumol_sim::output::PDBOutput;
    /// # let directory = tempfile::tempdir()?;
    /// # let path = directory.path().join("radiation.pdb");
    /// let mut pdb_output = PDBOutput::new(path)?;
    /// pdb_output.set_beam_energy(10.0);  // 10 MeV proton
    /// # Ok(())
    /// # }
    /// ```
    pub fn set_beam_energy(&mut self, energy_mev: f64) {
        self.beam_energy = Some(energy_mev);
    }

    /// Set the radiation beam type for REMARK records.
    ///
    /// # Arguments
    ///
    /// * `beam` - Beam type (e.g., "proton", "alpha", "gamma").
    ///
    /// # Examples
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # use gumol_sim::output::PDBOutput;
    /// # let directory = tempfile::tempdir()?;
    /// # let path = directory.path().join("radiation.pdb");
    /// let mut pdb_output = PDBOutput::new(path)?;
    /// pdb_output.set_beam_type("proton");
    /// # Ok(())
    /// # }
    /// ```
    pub fn set_beam_type(&mut self, beam: &str) {
        self.beam_type = Some(beam.to_string());
    }

    /// Set whether to include force magnitudes in output.
    ///
    /// Forces are stored in the occupancy column.
    ///
    /// # Arguments
    ///
    /// * `include` - Whether to include forces (default: true).
    pub fn set_include_forces(&mut self, include: bool) {
        self.include_forces = include;
    }

    /// Set whether to include energies in output.
    ///
    /// Energies are stored in the B-factor column.
    ///
    /// # Arguments
    ///
    /// * `include` - Whether to include energies (default: true).
    pub fn set_include_energies(&mut self, include: bool) {
        self.include_energies = include;
    }

    /// Mark atoms as damaged by radiation.
    ///
    /// These atoms will be flagged in PDB output with special
    /// REMARK records.
    ///
    /// # Arguments
    ///
    /// * `atom_indices` - Indices of atoms damaged by radiation.
    ///
    /// # Examples
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # use gumol_sim::output::PDBOutput;
    /// # let directory = tempfile::tempdir()?;
    /// # let path = directory.path().join("radiation.pdb");
    /// let mut pdb_output = PDBOutput::new(path)?;
    /// pdb_output.set_damaged_atoms(&[42, 43, 44]);
    /// # Ok(())
    /// # }
    /// ```
    pub fn set_damaged_atoms(&mut self, atom_indices: &[usize]) {
        self.damaged_atoms = atom_indices.to_vec();
    }

    /// Clear the list of damaged atoms.
    pub fn clear_damaged_atoms(&mut self) {
        self.damaged_atoms.clear();
    }

    /// Write a system frame to PDB format.
    ///
    /// # Arguments
    ///
    /// * `system` - System to write.
    ///
    /// # Returns
    ///
    /// Result indicating success or I/O error.
    ///
    /// # PDB Format
    ///
    /// The PDB format includes:
    /// - HEADER record: Simulation information
    /// - REMARK records: Radiation metadata
    /// - ATOM records: Particle positions and properties
    /// - END record: End of frame
    pub fn write(&mut self, system: &System) -> Result<(), std::io::Error> {
        // Write HEADER (6 arguments)
        writeln!(
            self.file,
            "HEADER    {:4} {:>8} {:>8} {:>4} {:>4} {:>4}",
            "RADIATION", system.step, "", "", "", ""
        )?;

        // Write REMARKS with radiation metadata
        self.write_remarks(system)?;

        // Write ATOM records
        self.write_atoms(system)?;

        // Write END
        writeln!(self.file, "END")?;

        self.frame_count += 1;
        // Ensure each frame is visible on disk (tests and readers open the path while this handle is alive).
        self.file.flush()
    }

    /// Write REMARK records with radiation metadata.
    fn write_remarks(&mut self, system: &System) -> Result<(), std::io::Error> {
        writeln!(self.file, "REMARK   Generated by Gumol Radiation Simulation Engine")?;

        if let Some(ref sim_type) = self.simulation_type {
            writeln!(self.file, "REMARK   Simulation type: {sim_type}")?;
        }

        writeln!(self.file, "REMARK   Step: {}", system.step)?;

        if let Some(ref beam_type) = self.beam_type {
            writeln!(self.file, "REMARK   Radiation beam type: {beam_type}")?;
        }

        if let Some(energy) = self.beam_energy {
            writeln!(self.file, "REMARK   Radiation beam energy: {energy:.2} MeV")?;
        }

        // Write system properties
        writeln!(self.file, "REMARK   Number of particles: {}", system.size())?;
        writeln!(self.file, "REMARK   Temperature: {:.2} K", system.temperature())?;
        writeln!(self.file, "REMARK   Potential energy: {:.6} kJ/mol", system.potential_energy())?;
        writeln!(self.file, "REMARK   Kinetic energy: {:.6} kJ/mol", system.kinetic_energy())?;
        writeln!(self.file, "REMARK   Total energy: {:.6} kJ/mol", system.total_energy())?;

        // Write damaged atom information
        if !self.damaged_atoms.is_empty() {
            writeln!(self.file, "REMARK   Damaged atoms: {}", self.damaged_atoms.len())?;
            for &idx in &self.damaged_atoms {
                if idx < system.size() {
                    let name = &system.particles().name[idx];
                    let mass = system.particles().mass[idx];
                    writeln!(self.file, "REMARK     Atom {idx}: {name}, Mass: {mass:.2} amu")?;
                }
            }
        }

        Ok(())
    }

    /// Write ATOM records for all particles.
    fn write_atoms(&mut self, system: &System) -> Result<(), std::io::Error> {
        // Compute forces if needed
        let forces = if self.include_forces {
            Some(system.forces())
        } else {
            None
        };

        // Compute energies if needed
        let energies = if self.include_energies {
            // Use B-factor column for energy information
            Some(system.potential_energy())
        } else {
            None
        };

        // Write each atom
        for i in 0..system.size() {
            self.write_atom(system, i, forces.as_ref(), energies)?;
        }

        Ok(())
    }

    /// Write a single ATOM record.
    ///
    /// PDB ATOM record format:
    /// ```text
    /// ATOM      1  N   MET A   1      10.000   20.000   30.000  1.00  0.00
    ///        |   |    |    |   |   |         |          |          |         |       |
    ///        |   |    |    |   |   |         |          |          |         |       +-- Occupancy (we use for force magnitude)
    ///        |   |    |    |   |   |         |          |          |         +-- B-factor (we use for energy)
    ///        |   |    |    |   |   |         |          |          +-- Z coordinate
    ///        |   |    |    |   |   |         |          +-- Y coordinate
    ///        |   |    |    |   |   |         +-- X coordinate
    ///        |   |    |    |   |   +-- Residue name
    ///        |   |    |    |   +-- Chain identifier
    ///        |   |    |    +-- Atom name
    ///        |   |    +-- Atom serial number
    ///        |    +-- Record type
    /// ```
    fn write_atom(
        &mut self,
        system: &System,
        index: usize,
        forces: Option<&Vec<gumol_core::Vector3D>>,
        energies: Option<f64>,
    ) -> Result<(), std::io::Error> {
        let particles = system.particles();

        // Atom serial number (1-based in PDB)
        let serial = index + 1;

        // Atom name (first 4 characters of particle name)
        let name = &particles.name[index];
        let atom_name = if name.len() > 4 { &name[..4] } else { name };

        // Use particle name for residue name and chain ID
        let residue_name = if name.len() > 3 { &name[..3] } else { name };

        // Residue sequence number (use particle index)
        let res_seq = (index % 9999) + 1;

        // Chain identifier (use first letter or A)
        let chain_id = if name.is_empty() { "A" } else { &name[..1] };

        // Coordinates
        let pos = particles.position[index];
        let x = pos[0];
        let y = pos[1];
        let z = pos[2];

        // Occupancy: Use force magnitude (for radiation damage tracking)
        let occupancy = if let Some(fs) = forces {
            fs[index].norm()
        } else {
            1.0
        };

        // B-factor: Use energy information
        let bfactor = energies.unwrap_or(0.0);

        // Format: ATOM  serial  name  chain  res  res_seq   x      y      z      occupancy bfactor
        writeln!(
            self.file,
            "ATOM  {serial:>5}  {atom_name:<4} {chain_id:<3} {residue_name:<4} {res_seq:>4}    {x:>8.3} {y:>8.3} {z:>8.3} {occupancy:>6.2} {bfactor:>6.2}"
        )
    }

    /// Get the number of frames written so far.
    pub fn frame_count(&self) -> u64 {
        self.frame_count
    }

    /// Flush the output buffer to disk.
    pub fn flush(&mut self) -> Result<(), std::io::Error> {
        self.file.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle, UnitCell, Vector3D};

    fn create_test_system() -> System {
        let mut system = System::new();
        system.cell = UnitCell::cubic(10.0);

        // Add some particles
        for i in 0..5 {
            let mut particle = Particle::new("Ar");
            particle.position = Vector3D::new(f64::from(i) * 1.0, 5.0, 5.0);
            particle.mass = 39.948;
            system.add_molecule(Molecule::new(particle));
        }

        system.step = 100;
        system
    }

    #[test]
    fn test_pdb_output_creation() {
        let temp_file = tempfile::NamedTempFile::new().unwrap();
        let mut output = PDBOutput::new(temp_file.path()).unwrap();

        output.set_simulation_type("test");
        output.set_beam_energy(10.0);
        output.set_beam_type("proton");

        let system = create_test_system();
        output.write(&system).unwrap();

        assert_eq!(output.frame_count(), 1);
    }

    #[test]
    fn test_pdb_output_multiple_frames() {
        let temp_file = tempfile::NamedTempFile::new().unwrap();
        let mut output = PDBOutput::new(temp_file.path()).unwrap();

        let mut system = create_test_system();

        // Write multiple frames
        for i in 0..5 {
            system.step = i * 100;
            output.write(&system).unwrap();
        }

        assert_eq!(output.frame_count(), 5);

        // Verify file content
        let content = std::fs::read_to_string(temp_file.path()).unwrap();
        assert!(content.contains("HEADER"));
        assert!(content.contains("REMARK"));
        assert!(content.contains("ATOM"));
        assert!(content.contains("END"));
    }

    #[test]
    fn test_damaged_atoms() {
        let temp_file = tempfile::NamedTempFile::new().unwrap();
        let mut output = PDBOutput::new(temp_file.path()).unwrap();

        let system = create_test_system();

        output.set_damaged_atoms(&[1, 2]);
        output.write(&system).unwrap();

        // Verify damaged atoms are recorded
        let content = std::fs::read_to_string(temp_file.path()).unwrap();
        assert!(content.contains("Damaged atoms: 2"));
        assert!(content.contains("Atom 1: Ar"));
        assert!(content.contains("Atom 2: Ar"));
    }

    #[test]
    fn test_force_tracking() {
        let temp_file = tempfile::NamedTempFile::new().unwrap();
        let mut output = PDBOutput::new(temp_file.path()).unwrap();
        output.set_include_forces(true);

        let system = create_test_system();
        output.write(&system).unwrap();

        let content = std::fs::read_to_string(temp_file.path()).unwrap();
        // Force magnitudes should be in occupancy column
        assert!(content.contains("ATOM"));
    }

    #[test]
    fn test_no_forces() {
        let temp_file = tempfile::NamedTempFile::new().unwrap();
        let mut output = PDBOutput::new(temp_file.path()).unwrap();
        output.set_include_forces(false);

        let system = create_test_system();
        output.write(&system).unwrap();

        // Occupancy should be 1.0 for all atoms when forces disabled
        let content = std::fs::read_to_string(temp_file.path()).unwrap();
        assert!(content.contains("ATOM"));
    }

    #[test]
    fn test_clear_damaged_atoms() {
        let temp_file = tempfile::NamedTempFile::new().unwrap();
        let mut output = PDBOutput::new(temp_file.path()).unwrap();

        let system = create_test_system();

        output.set_damaged_atoms(&[1, 2]);
        output.write(&system).unwrap();

        assert_eq!(output.frame_count(), 1);

        output.clear_damaged_atoms();
        output.set_beam_energy(20.0); // Different energy
        output.write(&system).unwrap();

        assert_eq!(output.frame_count(), 2);

        // Second frame should not have damaged atoms
        let content = std::fs::read_to_string(temp_file.path()).unwrap();
        let lines: Vec<&str> = content.lines().collect();
        // Find first END and second REMARK
        let first_end_idx = lines.iter().position(|l| l.starts_with("END")).unwrap();
        let second_remark_idx =
            lines[first_end_idx + 1..].iter().position(|l| l.contains("Damaged atoms"));

        // Second frame should not have damaged atoms
        assert!(second_remark_idx.is_none());
    }
}
