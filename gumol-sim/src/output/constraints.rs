// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::fs::{File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use gumol_core::{DegreesOfFreedom, System};
use serde_json::json;

use super::Output;
use crate::md::ConstraintMonitor;

/// JSON-lines history of all constrained distances at every completed MD step.
///
/// Each row records the maximum error over all hydrogen-bond and rigid-water
/// distances, measured before trajectory rounding and after all MD controls.
/// Targets are recorded in the header. Existing files are never overwritten.
/// Rows are flushed after every step, and the completed file is synchronized
/// at finish. An interrupted run may have an incomplete tail; only a complete,
/// contiguous history with an end record can describe a completed attempt.
/// This checks geometry, not constraint forces, pressure or ensemble validity.
pub struct ConstraintHistoryOutput {
    file: BufWriter<File>,
    path: PathBuf,
    monitor: Option<ConstraintMonitor>,
    start: Option<u64>,
    last: Option<u64>,
    failed: bool,
    finished: bool,
}

impl ConstraintHistoryOutput {
    /// Create a new history, failing if the destination already exists.
    pub fn new(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        Ok(Self {
            file: BufWriter::new(OpenOptions::new().write(true).create_new(true).open(path)?),
            path: path.to_owned(),
            monitor: None,
            start: None,
            last: None,
            failed: false,
            finished: false,
        })
    }

    fn record(&mut self, value: &serde_json::Value) {
        serde_json::to_writer(&mut self.file, value)
            .unwrap_or_else(|e| panic!("could not write '{}': {e}", self.path.display()));
        writeln!(&mut self.file)
            .and_then(|()| self.file.flush())
            .unwrap_or_else(|e| panic!("could not flush '{}': {e}", self.path.display()));
    }
}

impl Output for ConstraintHistoryOutput {
    fn supports_experimental_npt_resume(&self) -> bool {
        true
    }
    fn requires_every_step(&self) -> bool {
        true
    }

    fn setup(&mut self, system: &System) {
        assert!(self.start.is_none(), "constraint history cannot be reused");
        self.failed = true;
        let monitor = ConstraintMonitor::hydrogen_bonds(system)
            .unwrap_or_else(|e| panic!("constraint history setup: {e}"));
        let geometry = monitor
            .inspect(system)
            .unwrap_or_else(|e| panic!("constraint history initial geometry: {e}"));
        assert!(geometry.distances > 0, "constraint history requires active constraints");
        assert!(
            matches!(system.simulated_degrees_of_freedom, DegreesOfFreedom::Frozen(n) if n >= geometry.distances),
            "constraint history requires constrained molecular dynamics"
        );
        self.record(&json!({
            "schema_version": 1, "kind": "constraint-history", "initial_step": system.step,
            "atoms": system.size(), "constraint_count": geometry.distances,
            "relative_tolerance": geometry.tolerance, "distance_unit": "angstrom",
            "targets": monitor.targets(), "initial_maximum_relative_error": geometry.maximum_relative_error
        }));
        self.monitor = Some(monitor);
        self.start = Some(system.step);
        self.last = Some(system.step);
        self.failed = false;
    }

    fn write(&mut self, system: &System) {
        assert!(!self.failed && !self.finished, "constraint history is invalid or finished");
        self.failed = true;
        let expected = self
            .last
            .and_then(|s| s.checked_add(1))
            .expect("constraint history is not initialized or step overflowed");
        assert_eq!(system.step, expected, "constraint history requires contiguous steps");
        let geometry = self
            .monitor
            .as_ref()
            .expect("constraint history is not initialized")
            .inspect(system)
            .unwrap_or_else(|e| panic!("constraint history step {}: {e}", system.step));
        self.record(&json!({
            "kind": "step", "step": system.step, "constraint_count": geometry.distances,
            "maximum_relative_error": geometry.maximum_relative_error
        }));
        self.last = Some(system.step);
        self.failed = false;
    }

    fn finish(&mut self, system: &System) {
        assert!(!self.failed && !self.finished, "constraint history is invalid or finished");
        self.failed = true;
        assert_eq!(self.last, Some(system.step), "constraint history is missing final steps");
        let start = self.start.expect("constraint history is not initialized");
        // Also inspect the final state in case it changed after the last row.
        let _ = self
            .monitor
            .as_ref()
            .expect("constraint history is not initialized")
            .inspect(system)
            .unwrap_or_else(|e| panic!("constraint history final geometry: {e}"));
        self.record(&json!({"kind": "end", "final_step": system.step,
                            "completed_steps": system.step - start}));
        self.file
            .get_ref()
            .sync_all()
            .unwrap_or_else(|e| panic!("could not synchronize '{}': {e}", self.path.display()));
        self.finished = true;
        self.failed = false;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::{ConstraintPolicy, Control, MolecularDynamics, VelocityVerlet};
    use crate::Simulation;
    use gumol_core::{Harmonic, Molecule, Particle, UnitCell, Vector3D};
    use std::panic::{catch_unwind, AssertUnwindSafe};

    fn water() -> System {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let mut oxygen = Particle::with_position("O", Vector3D::new(19.5, 5.0, 5.0));
        oxygen.mass = 16.0;
        let mut molecule = Molecule::new(oxygen);
        for position in [[20.5, 5.0, 5.0], [19.5, 6.0, 5.0]] {
            let mut hydrogen = Particle::with_position("H", position.into());
            hydrogen.mass = 1.0;
            molecule.add_particle_bonded_to(0, hydrogen);
        }
        system.add_molecule(molecule);
        system.set_bond_potential(("O", "H"), Box::new(Harmonic { k: 1.0, x0: 1.0 }));
        system.set_angle_potential(
            ("H", "O", "H"),
            Box::new(Harmonic {
                k: 1.0,
                x0: std::f64::consts::FRAC_PI_2,
            }),
        );
        system
    }

    fn md() -> MolecularDynamics {
        MolecularDynamics::from_integrator(Box::new(
            VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
        ))
    }

    #[test]
    fn history_covers_every_completed_step_and_records_water_hh_target() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("history.jsonl");
        let mut system = water();
        system.step = 42;
        let mut simulation = Simulation::new(Box::new(md()));
        simulation.add_output(Box::new(ConstraintHistoryOutput::new(&path).unwrap()));
        simulation.run(&mut system, 4);
        let rows: Vec<serde_json::Value> = std::fs::read_to_string(&path)
            .unwrap()
            .lines()
            .map(|line| serde_json::from_str(line).unwrap())
            .collect();
        assert_eq!(rows.len(), 6);
        assert_eq!(rows[0]["constraint_count"], 3);
        assert_eq!(rows[0]["targets"][2][0], 1);
        assert_eq!(rows[0]["targets"][2][1], 2);
        assert!((rows[0]["targets"][2][2].as_f64().unwrap() - 2.0_f64.sqrt()).abs() < 1e-15);
        for (i, row) in rows[1..5].iter().enumerate() {
            assert_eq!(row["step"], 43 + i as u64);
            assert_eq!(row["constraint_count"], 3);
            assert!(row["maximum_relative_error"].as_f64().unwrap() < 1e-12);
        }
        assert_eq!(rows[5], json!({"kind": "end", "final_step": 46, "completed_steps": 4}));
        assert!(ConstraintHistoryOutput::new(&path).is_err());
    }

    #[test]
    fn monitor_checks_hh_periodic_images_and_changed_particle_identity() {
        let mut system = water();
        let monitor = ConstraintMonitor::hydrogen_bonds(&system).unwrap();
        system.particles_mut().position[1][0] -= 20.0;
        assert!(monitor.inspect(&system).unwrap().maximum_relative_error < 1e-12);
        let angle = 1.7_f64;
        system.particles_mut().position[2] =
            Vector3D::new(19.5 + angle.cos(), 5.0 + angle.sin(), 5.0);
        let error = monitor.inspect(&system).unwrap_err();
        assert!(error.contains("1-2") || error.contains("2-1"), "{error}");
        system.particles_mut().mass[0] = 17.0;
        assert!(monitor.inspect(&system).unwrap_err().contains("identities or topology"));
    }

    struct DistortAfterIntegration;
    impl Control for DistortAfterIntegration {
        fn control(&mut self, system: &mut System) {
            system.particles_mut().position[1][0] += 0.1;
        }
    }

    #[test]
    fn postintegration_distortion_cannot_produce_a_completed_history() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("failed.jsonl");
        let mut system = water();
        let mut propagator = md();
        propagator.add_control(Box::new(DistortAfterIntegration));
        let mut simulation = Simulation::new(Box::new(propagator));
        simulation.add_output(Box::new(ConstraintHistoryOutput::new(&path).unwrap()));
        assert!(catch_unwind(AssertUnwindSafe(|| simulation.run(&mut system, 4))).is_err());
        let text = std::fs::read_to_string(path).unwrap();
        assert_eq!(text.lines().count(), 1);
        assert!(!text.contains("\"kind\":\"end\""));
    }

    #[test]
    fn histories_reject_skipped_steps_and_frequency_greater_than_one() {
        let dir = tempfile::tempdir().unwrap();
        let mut simulation = Simulation::new(Box::new(md()));
        let output = ConstraintHistoryOutput::new(dir.path().join("sampled.jsonl")).unwrap();
        assert!(catch_unwind(AssertUnwindSafe(
            || simulation.add_output_with_frequency(Box::new(output), 2)
        ))
        .is_err());
        let mut output = ConstraintHistoryOutput::new(dir.path().join("skipped.jsonl")).unwrap();
        let mut system = water();
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(3);
        output.setup(&system);
        system.step = 2;
        assert!(catch_unwind(AssertUnwindSafe(|| output.write(&system))).is_err());
        assert!(catch_unwind(AssertUnwindSafe(|| output.finish(&system))).is_err());
    }
}
