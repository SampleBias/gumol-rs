// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Components for recovery. A phase-space snapshot alone is not a checkpoint:
//! integrator, thermostat, output and run provenance must also be restored.

use gumol_core::{CellShape, System, Vector3D};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::fs::{self, File, OpenOptions};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

static TEMP_SEQUENCE: AtomicU64 = AtomicU64::new(0);

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct PhaseSpaceEnvelope {
    version: u8,
    component: String,
    sha256: String,
    payload: String,
}

struct TemporaryFile(Option<PathBuf>);

impl Drop for TemporaryFile {
    fn drop(&mut self) {
        if let Some(path) = &self.0 {
            let _ = fs::remove_file(path);
        }
    }
}

fn create_temporary(parent: &Path, destination: &Path) -> Result<(TemporaryFile, File), String> {
    for _ in 0..100 {
        let sequence = TEMP_SEQUENCE.fetch_add(1, Ordering::Relaxed);
        let path = parent.join(format!(".gumol-phase-{}-{sequence}.tmp", std::process::id()));
        if path.file_name() == destination.file_name() {
            continue;
        }
        match OpenOptions::new().write(true).create_new(true).open(&path) {
            Ok(file) => return Ok((TemporaryFile(Some(path)), file)),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(format!("cannot create phase-space temporary file: {error}")),
        }
    }
    Err("cannot allocate a unique phase-space temporary file".into())
}

/// Fixed-cell positions, velocities, step and physical time for an existing system.
///
/// `input_sha256` is supplied by the caller and must identify the validated
/// topology and simulation inputs. This type compares that identifier but does
/// not compute it or verify that the supplied system came from those inputs.
/// It does not capture interactions, thermostat, integrator or output state.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FixedCellPhaseSpace {
    version: u8,
    input_sha256: String,
    particle_signature_sha256: String,
    cell_shape: String,
    cell_bits: [[String; 3]; 3],
    step: String,
    time_fs_bits: String,
    position_bits: Vec<[String; 3]>,
    velocity_bits: Vec<[String; 3]>,
}

fn valid_digest(digest: &str) -> bool {
    digest.len() == 64 && digest.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

fn bits(value: f64) -> String {
    format!("{:016x}", value.to_bits())
}

// This detects many changes of atom ordering or parameters; it is not a
// topology hash and cannot distinguish identical atoms exchanged in order.
fn particle_signature(system: &System) -> String {
    let particles = system.particles();
    let mut hash = Sha256::new();
    for index in 0..system.size() {
        let name = particles.name[index].as_bytes();
        hash.update((name.len() as u64).to_le_bytes());
        hash.update(name);
        hash.update(particles.mass[index].to_bits().to_le_bytes());
        hash.update(particles.charge[index].to_bits().to_le_bytes());
    }
    format!("{:x}", hash.finalize())
}

fn number(encoded: &str) -> Result<f64, String> {
    if encoded.len() != 16 || !encoded.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("invalid floating-point encoding".into());
    }
    let value = f64::from_bits(u64::from_str_radix(encoded, 16).map_err(|e| e.to_string())?);
    if !value.is_finite() {
        return Err("non-finite phase-space value".into());
    }
    Ok(value)
}

fn cell_shape(system: &System) -> &'static str {
    match system.cell.shape() {
        CellShape::Infinite => "infinite",
        CellShape::Orthorhombic => "orthorhombic",
        CellShape::Triclinic => "triclinic",
    }
}

impl FixedCellPhaseSpace {
    /// Capture finite phase-space values and a known physical time.
    pub fn capture(system: &System, input_sha256: &str) -> Result<Self, String> {
        let time = system.simulation_time_fs().ok_or("physical time is unknown")?;
        let matrix = system.cell.matrix();
        let positions = system
            .particles()
            .position
            .iter()
            .map(|v| std::array::from_fn(|i| bits(v[i])))
            .collect();
        let velocities = system
            .particles()
            .velocity
            .iter()
            .map(|v| std::array::from_fn(|i| bits(v[i])))
            .collect();
        let state = Self {
            version: 1,
            input_sha256: input_sha256.to_owned(),
            particle_signature_sha256: particle_signature(system),
            cell_shape: cell_shape(system).into(),
            cell_bits: std::array::from_fn(|i| std::array::from_fn(|j| bits(matrix[i][j]))),
            step: system.step.to_string(),
            time_fs_bits: bits(time),
            position_bits: positions,
            velocity_bits: velocities,
        };
        state.validate()?;
        Ok(state)
    }

    fn validate(&self) -> Result<(), String> {
        if self.version != 1
            || !valid_digest(&self.input_sha256)
            || !valid_digest(&self.particle_signature_sha256)
        {
            return Err("invalid phase-space version or input digest".into());
        }
        if !matches!(self.cell_shape.as_str(), "infinite" | "orthorhombic" | "triclinic") {
            return Err("invalid cell shape".into());
        }
        let _ = self.step.parse::<u64>().map_err(|_| "invalid step")?;
        if number(&self.time_fs_bits)? < 0.0 {
            return Err("negative physical time".into());
        }
        if self.position_bits.is_empty() || self.position_bits.len() != self.velocity_bits.len() {
            return Err("positions and velocities need the same nonzero atom count".into());
        }
        for value in self
            .cell_bits
            .iter()
            .flatten()
            .chain(self.position_bits.iter().flatten())
            .chain(self.velocity_bits.iter().flatten())
        {
            let _ = number(value)?;
        }
        Ok(())
    }

    /// Serialize this component; writing and durable atomic replacement are the caller's responsibility.
    pub fn to_json(&self) -> Result<String, String> {
        serde_json::to_string(self).map_err(|e| e.to_string())
    }

    /// Parse and validate a serialized component without changing a system.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let state: Self = serde_json::from_str(text).map_err(|e| e.to_string())?;
        state.validate()?;
        Ok(state)
    }

    /// Atomically replace a phase-space component file after syncing its data.
    ///
    /// The envelope detects accidental corruption, not malicious changes. This
    /// stores phase space only, not integrator, thermostat, topology or output
    /// state, and is not a simulation checkpoint. The caller owns the destination
    /// and must prevent concurrent writers. The parent directory must exist and
    /// support file and directory synchronization and atomic same-directory rename.
    /// If syncing the directory fails after rename, replacement may have occurred
    /// even though this method returns an error. Filesystems differ in their
    /// durability and replacement guarantees.
    pub fn write_file_atomic<P: AsRef<Path>>(&self, path: P) -> Result<(), String> {
        self.validate()?;
        let destination = path.as_ref();
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        if destination.file_name().is_none() {
            return Err("phase-space destination must have a file name".into());
        }
        let payload = self.to_json()?;
        let envelope = PhaseSpaceEnvelope {
            version: 1,
            component: "fixed-cell-phase-space".into(),
            sha256: format!("{:x}", Sha256::digest(payload.as_bytes())),
            payload,
        };
        let (mut temporary, mut file) = create_temporary(parent, destination)?;
        serde_json::to_writer(&mut file, &envelope).map_err(|e| e.to_string())?;
        file.write_all(b"\n").map_err(|e| e.to_string())?;
        file.sync_all().map_err(|e| e.to_string())?;
        drop(file);
        fs::rename(temporary.0.as_ref().expect("owned temporary file"), destination)
            .map_err(|e| e.to_string())?;
        temporary.0 = None;
        File::open(parent)
            .and_then(|directory| directory.sync_all())
            .map_err(|e| e.to_string())?;
        Ok(())
    }

    /// Read and verify a phase-space component file before using [`Self::restore`].
    ///
    /// A successful read verifies the envelope and internal phase-space fields;
    /// it does not verify topology or the remainder of the simulation state.
    pub fn read_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let mut file = File::open(path).map_err(|e| e.to_string())?;
        let mut text = String::new();
        let _ = file.read_to_string(&mut text).map_err(|e| e.to_string())?;
        let envelope: PhaseSpaceEnvelope =
            serde_json::from_str(&text).map_err(|e| e.to_string())?;
        if envelope.version != 1
            || envelope.component != "fixed-cell-phase-space"
            || !valid_digest(&envelope.sha256)
        {
            return Err("invalid phase-space file version, component or digest".into());
        }
        let digest = format!("{:x}", Sha256::digest(envelope.payload.as_bytes()));
        if digest != envelope.sha256 {
            return Err("phase-space file digest mismatch".into());
        }
        Self::from_json(&envelope.payload)
    }

    /// Apply to a matching fixed-cell system after validating all fields.
    ///
    /// The caller must independently verify that the input digest identifies
    /// this system and restore all other simulation state before continuing.
    pub fn restore(&self, system: &mut System, input_sha256: &str) -> Result<(), String> {
        self.validate()?;
        if !valid_digest(input_sha256) || input_sha256 != self.input_sha256 {
            return Err("input digest does not match saved state".into());
        }
        if system.size() != self.position_bits.len() || cell_shape(system) != self.cell_shape {
            return Err("atom count or cell shape differs from saved state".into());
        }
        if particle_signature(system) != self.particle_signature_sha256 {
            return Err("particle names, masses or charges differ from saved state".into());
        }
        let matrix = system.cell.matrix();
        for i in 0..3 {
            for j in 0..3 {
                if matrix[i][j].to_bits() != number(&self.cell_bits[i][j])?.to_bits() {
                    return Err("cell differs from saved fixed cell".into());
                }
            }
        }
        let decode = |rows: &[[String; 3]]| -> Result<Vec<Vector3D>, String> {
            rows.iter()
                .map(|r| Ok(Vector3D::new(number(&r[0])?, number(&r[1])?, number(&r[2])?)))
                .collect()
        };
        let positions = decode(&self.position_bits)?;
        let velocities = decode(&self.velocity_bits)?;
        let step = self.step.parse::<u64>().map_err(|_| "invalid step")?;
        let time = number(&self.time_fs_bits)?;
        {
            let particles = system.particles_mut();
            particles.position.copy_from_slice(&positions);
            particles.velocity.copy_from_slice(&velocities);
        }
        system.step = step;
        system.set_simulation_time_fs(Some(time));
        system.update_neighbor_list();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::{CSVRRandomState, CSVRThermostat, MolecularDynamics};
    use crate::Simulation;
    use gumol_core::{LennardJones, Molecule, PairInteraction, Particle, UnitCell};

    const INPUT_HASH: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";

    fn system() -> System {
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        for (position, velocity) in [
            ([1.0, 1.0, 1.0], [0.01, 0.02, 0.03]),
            ([5.2, 1.0, 1.0], [-0.02, 0.03, 0.01]),
        ] {
            let mut particle = Particle::new("Ar");
            particle.position = position.into();
            particle.velocity = velocity.into();
            system.add_molecule(Molecule::new(particle));
        }
        system.set_pair_potential(
            ("Ar", "Ar"),
            PairInteraction::new(
                Box::new(LennardJones {
                    epsilon: 1.0,
                    sigma: 3.0,
                }),
                10.0,
            ),
        );
        system
    }

    fn simulation(seed: u64) -> Simulation {
        let mut md = MolecularDynamics::new(1.0);
        md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, seed)));
        Simulation::new(Box::new(md))
    }

    #[test]
    fn fixed_cell_components_resume_a_small_interacting_run() {
        let initial = system();
        let mut uninterrupted = initial.clone();
        let mut partial = initial.clone();
        simulation(17).run(&mut uninterrupted, 30);
        let mut first = simulation(17);
        first.run(&mut partial, 10);
        let phase = FixedCellPhaseSpace::capture(&partial, INPUT_HASH).unwrap();
        #[cfg(unix)]
        let phase = {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("phase.json");
            phase.write_file_atomic(&path).unwrap();
            FixedCellPhaseSpace::read_file(&path).unwrap()
        };
        let rng = first.csvr_random_state().unwrap().to_json();
        let mut recovered = initial;
        phase.restore(&mut recovered, INPUT_HASH).unwrap();
        let mut resumed = simulation(99);
        resumed
            .restore_csvr_random_state(&CSVRRandomState::from_json(&rng).unwrap())
            .unwrap();
        resumed.run(&mut recovered, 20);
        assert_eq!(uninterrupted.step, recovered.step);
        assert_eq!(uninterrupted.simulation_time_fs(), recovered.simulation_time_fs());
        assert_eq!(uninterrupted.particles().position, recovered.particles().position);
        assert_eq!(uninterrupted.particles().velocity, recovered.particles().velocity);
    }

    #[test]
    fn constrained_water_restart_is_only_a_small_diagnostic() {
        use crate::md::{ConstraintPolicy, Integrator, VelocityVerlet};
        use gumol_core::Harmonic;
        let mut initial = System::with_cell(UnitCell::cubic(20.0));
        let angle = 104.52_f64.to_radians();
        let mut oxygen = Particle::with_position("O", [10.0, 10.0, 10.0].into());
        oxygen.velocity = [0.001, 0.002, 0.003].into();
        let mut h1 = Particle::with_position("H", [10.9572, 10.0, 10.0].into());
        h1.velocity = [0.003, -0.004, 0.002].into();
        let mut h2 = Particle::with_position(
            "H",
            [
                10.0 + 0.9572 * angle.cos(),
                10.0 + 0.9572 * angle.sin(),
                10.0,
            ]
            .into(),
        );
        h2.velocity = [-0.002, 0.001, -0.003].into();
        let mut water = Molecule::new(oxygen);
        water.add_particle_bonded_to(0, h1);
        water.add_particle_bonded_to(0, h2);
        initial.add_molecule(water);
        initial.set_bond_potential(("O", "H"), Box::new(Harmonic { k: 1.0, x0: 0.9572 }));
        initial.set_angle_potential(("H", "O", "H"), Box::new(Harmonic { k: 1.0, x0: angle }));
        fn constrained(seed: u64) -> Simulation {
            let integrator =
                VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
            let mut md = MolecularDynamics::from_integrator(Box::new(integrator));
            md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, seed)));
            Simulation::new(Box::new(md))
        }
        let mut uninterrupted = initial.clone();
        let mut partial = initial.clone();
        constrained(17).run(&mut uninterrupted, 100);
        let mut first = constrained(17);
        first.run(&mut partial, 30);
        let phase = FixedCellPhaseSpace::capture(&partial, INPUT_HASH).unwrap().to_json().unwrap();
        let rng = first.csvr_random_state().unwrap().to_json();
        let mut restored = initial;
        FixedCellPhaseSpace::from_json(&phase)
            .unwrap()
            .restore(&mut restored, INPUT_HASH)
            .unwrap();
        let before_setup = restored.clone();
        let mut setup_probe =
            VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        let mut after_setup = restored.clone();
        setup_probe.setup(&mut after_setup);
        let mut resumed = constrained(99);
        resumed
            .restore_csvr_random_state(&CSVRRandomState::from_json(&rng).unwrap())
            .unwrap();
        resumed.run(&mut restored, 70);
        let max_error = |left: &[Vector3D], right: &[Vector3D]| -> f64 {
            left.iter()
                .zip(right)
                .flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).abs()))
                .fold(0.0, f64::max)
        };
        let position_error =
            max_error(uninterrupted.particles().position, restored.particles().position);
        let velocity_error =
            max_error(uninterrupted.particles().velocity, restored.particles().velocity);
        let setup_position_error =
            max_error(before_setup.particles().position, after_setup.particles().position);
        let setup_velocity_error =
            max_error(before_setup.particles().velocity, after_setup.particles().velocity);
        println!("setup changed positions by {setup_position_error:e} A and velocities by {setup_velocity_error:e} A/fs");
        println!("position error {position_error:e} A; velocity error {velocity_error:e} A/fs");
        // Exploratory regression limits chosen after observing this case, not
        // a prospective production restart-equivalence criterion.
        assert!(position_error < 1e-9 && velocity_error < 1e-9);
    }

    #[test]
    fn rejects_invalid_or_mismatched_state_before_mutating_system() {
        let mut source = system();
        assert!(FixedCellPhaseSpace::capture(&source, INPUT_HASH).is_err());
        source.set_simulation_time_fs(Some(5.0));
        source.step = 3;
        let state = FixedCellPhaseSpace::capture(&source, INPUT_HASH).unwrap();
        let mut target = system();
        let before = target.particles().position.to_vec();
        assert!(state.restore(&mut target, &"b".repeat(64)).is_err());
        assert_eq!(target.particles().position, before);
        assert_eq!(target.step, 0);
        assert_eq!(target.simulation_time_fs(), None);
        target.particles_mut().charge[0] = 1.0;
        assert!(state.restore(&mut target, INPUT_HASH).is_err());
        assert_eq!(target.particles().position, before);
        assert_eq!(target.step, 0);
        target.particles_mut().charge[0] = 0.0;
        let mut fewer = System::with_cell(UnitCell::cubic(30.0));
        fewer.add_molecule(Molecule::new(Particle::new("Ar")));
        let before_fewer = fewer.particles().position.to_vec();
        assert!(state.restore(&mut fewer, INPUT_HASH).is_err());
        assert_eq!(fewer.particles().position, before_fewer);
        assert_eq!(fewer.step, 0);
        assert_eq!(fewer.simulation_time_fs(), None);
        target.cell = UnitCell::cubic(31.0);
        assert!(state.restore(&mut target, INPUT_HASH).is_err());
        assert_eq!(target.particles().position, before);
        let mut value: serde_json::Value = serde_json::from_str(&state.to_json().unwrap()).unwrap();
        value["position_bits"][0][0] = serde_json::json!("7ff8000000000000");
        assert!(FixedCellPhaseSpace::from_json(&value.to_string()).is_err());
        value["position_bits"][0][0] = serde_json::json!("0000000000000000");
        value["unknown"] = serde_json::json!(1);
        assert!(FixedCellPhaseSpace::from_json(&value.to_string()).is_err());
    }

    #[test]
    #[cfg(unix)]
    fn phase_space_file_round_trip_and_atomic_replacement() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("phase.json");
        let mut source = system();
        source.set_simulation_time_fs(Some(5.0));
        source.step = 3;
        let first = FixedCellPhaseSpace::capture(&source, INPUT_HASH).unwrap();
        first.write_file_atomic(&path).unwrap();
        let mut target = system();
        FixedCellPhaseSpace::read_file(&path)
            .unwrap()
            .restore(&mut target, INPUT_HASH)
            .unwrap();
        assert_eq!(target.particles().position, source.particles().position);
        assert_eq!(target.particles().velocity, source.particles().velocity);
        assert_eq!(target.step, 3);
        assert_eq!(target.simulation_time_fs(), Some(5.0));

        source.step = 4;
        source.set_simulation_time_fs(Some(6.0));
        FixedCellPhaseSpace::capture(&source, INPUT_HASH)
            .unwrap()
            .write_file_atomic(&path)
            .unwrap();
        FixedCellPhaseSpace::read_file(&path)
            .unwrap()
            .restore(&mut target, INPUT_HASH)
            .unwrap();
        assert_eq!(target.step, 4);
        assert_eq!(target.simulation_time_fs(), Some(6.0));
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    #[cfg(unix)]
    fn phase_space_file_rejects_corruption_and_unrecognized_schema() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("phase.json");
        let mut source = system();
        source.set_simulation_time_fs(Some(5.0));
        FixedCellPhaseSpace::capture(&source, INPUT_HASH)
            .unwrap()
            .write_file_atomic(&path)
            .unwrap();
        let original = fs::read(&path).unwrap();
        let mut envelope: serde_json::Value = serde_json::from_slice(&original).unwrap();
        envelope["payload"] = serde_json::json!("modified");
        fs::write(&path, envelope.to_string()).unwrap();
        assert!(FixedCellPhaseSpace::read_file(&path).err().unwrap().contains("digest mismatch"));
        envelope = serde_json::from_slice(&original).unwrap();
        envelope["version"] = serde_json::json!(2);
        fs::write(&path, envelope.to_string()).unwrap();
        assert!(FixedCellPhaseSpace::read_file(&path).is_err());
        envelope = serde_json::from_slice(&original).unwrap();
        envelope["unknown"] = serde_json::json!(true);
        fs::write(&path, envelope.to_string()).unwrap();
        assert!(FixedCellPhaseSpace::read_file(&path).is_err());
        fs::write(&path, &original[..original.len() / 2]).unwrap();
        assert!(FixedCellPhaseSpace::read_file(&path).is_err());

        // Even a matching envelope digest cannot bypass payload validation.
        envelope = serde_json::from_slice(&original).unwrap();
        let mut payload: serde_json::Value =
            serde_json::from_str(envelope["payload"].as_str().unwrap()).unwrap();
        payload["position_bits"][0][0] = serde_json::json!("7ff8000000000000");
        let payload = payload.to_string();
        envelope["sha256"] = serde_json::json!(format!("{:x}", Sha256::digest(payload.as_bytes())));
        envelope["payload"] = serde_json::json!(payload);
        fs::write(&path, envelope.to_string()).unwrap();
        assert!(FixedCellPhaseSpace::read_file(&path).is_err());
    }

    #[test]
    #[cfg(unix)]
    fn phase_space_failed_replacement_cleans_temporary_file() {
        let dir = tempfile::tempdir().unwrap();
        let destination = dir.path().join("existing-directory");
        fs::create_dir(&destination).unwrap();
        fs::write(destination.join("keep"), b"original").unwrap();
        let mut source = system();
        source.set_simulation_time_fs(Some(5.0));
        let state = FixedCellPhaseSpace::capture(&source, INPUT_HASH).unwrap();
        assert!(state.write_file_atomic(&destination).is_err());
        assert_eq!(fs::read(destination.join("keep")).unwrap(), b"original");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    #[cfg(unix)]
    fn phase_space_invalid_save_preserves_previous_file() {
        let dir = tempfile::tempdir().unwrap();
        let destination = dir.path().join("phase.json");
        let mut source = system();
        source.set_simulation_time_fs(Some(5.0));
        let state = FixedCellPhaseSpace::capture(&source, INPUT_HASH).unwrap();
        state.write_file_atomic(&destination).unwrap();
        let original = fs::read(&destination).unwrap();
        let mut invalid = state.clone();
        invalid.position_bits[0][0] = "7ff8000000000000".into();
        assert!(invalid.write_file_atomic(&destination).is_err());
        assert_eq!(fs::read(&destination).unwrap(), original);
        assert!(FixedCellPhaseSpace::read_file(&destination).is_ok());
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    }
}
