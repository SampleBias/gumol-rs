// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Components for recovery. A phase-space snapshot alone is not a checkpoint:
//! integrator, thermostat, output and run provenance must also be restored.

use crate::md::{
    CSVRRandomState, CSVRThermostat, ConstrainedVelocityVerletState,
    ExperimentalMolecularMonteCarloBarostat, MolecularBarostatState, Thermostat, VelocityVerlet,
    VelocityVerletState,
};
use gumol_core::{CellShape, System, UnitCell, Vector3D};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::fs::{self, File, OpenOptions};
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

static TEMP_SEQUENCE: AtomicU64 = AtomicU64::new(0);

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct RecoveryEnvelope {
    version: u8,
    component: String,
    sha256: String,
    payload: String,
}

fn write_synced_envelope(file: File, envelope: &RecoveryEnvelope) -> Result<(), String> {
    let mut writer = BufWriter::new(file);
    serde_json::to_writer(&mut writer, envelope).map_err(|e| e.to_string())?;
    writer.write_all(b"\n").map_err(|e| e.to_string())?;
    writer.flush().map_err(|e| e.to_string())?;
    writer.get_ref().sync_all().map_err(|e| e.to_string())
}

fn write_envelope(destination: &Path, component: &str, payload: String) -> Result<(), String> {
    let parent = destination
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if destination.file_name().is_none() {
        return Err("recovery destination must have a file name".into());
    }
    let envelope = RecoveryEnvelope {
        version: 1,
        component: component.into(),
        sha256: format!("{:x}", Sha256::digest(payload.as_bytes())),
        payload,
    };
    let (mut temporary, file) = create_temporary(parent, destination)?;
    write_synced_envelope(file, &envelope)?;
    fs::rename(temporary.0.as_ref().expect("owned temporary file"), destination)
        .map_err(|e| e.to_string())?;
    temporary.0 = None;
    File::open(parent)
        .and_then(|directory| directory.sync_all())
        .map_err(|e| e.to_string())?;
    Ok(())
}

// Publish a synced file without ever replacing an existing path. The hard link
// and temporary file are on the same filesystem and the destination parent is
// synchronized; unsupported filesystems return an error rather than falling
// back to a clobbering rename.
fn write_envelope_new(destination: &Path, component: &str, payload: String) -> Result<(), String> {
    let parent = destination
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if destination.file_name().is_none() {
        return Err("recovery destination must have a file name".into());
    }
    let envelope = RecoveryEnvelope {
        version: 1,
        component: component.into(),
        sha256: format!("{:x}", Sha256::digest(payload.as_bytes())),
        payload,
    };
    let (mut temporary, file) = create_temporary(parent, destination)?;
    write_synced_envelope(file, &envelope)?;
    fs::hard_link(temporary.0.as_ref().expect("owned temporary file"), destination)
        .map_err(|e| e.to_string())?;
    fs::remove_file(temporary.0.as_ref().expect("owned temporary file"))
        .map_err(|e| e.to_string())?;
    temporary.0 = None;
    // The link exists even if cleanup or directory sync fails.
    File::open(parent)
        .and_then(|directory| directory.sync_all())
        .map_err(|e| e.to_string())?;
    Ok(())
}

fn read_envelope_bytes(bytes: &[u8], component: &str) -> Result<String, String> {
    let text = std::str::from_utf8(bytes).map_err(|e| e.to_string())?;
    let envelope: RecoveryEnvelope = serde_json::from_str(text).map_err(|e| e.to_string())?;
    if envelope.version != 1 || envelope.component != component || !valid_digest(&envelope.sha256) {
        return Err("invalid recovery file version, component or digest".into());
    }
    let digest = format!("{:x}", Sha256::digest(envelope.payload.as_bytes()));
    if digest != envelope.sha256 {
        return Err("recovery file digest mismatch".into());
    }
    Ok(envelope.payload)
}

fn read_envelope(path: &Path, component: &str) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|e| e.to_string())?;
    read_envelope_bytes(&bytes, component)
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
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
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

/// Fingerprint ordered particles, chemical labels, molecule boundaries and bonds.
/// This is not an identity for potentials, parameters, exclusions, force
/// providers, integrators or the simulation input files.
pub(crate) fn structural_fingerprint(system: &System) -> Result<String, String> {
    let particles = system.particles();
    let mut hash = Sha256::new();
    hash.update(b"gumol-structural-fingerprint-v1\0");
    hash.update((system.size() as u64).to_le_bytes());
    for index in 0..system.size() {
        let name = particles.name[index].as_bytes();
        let mass = particles.mass[index];
        let charge = particles.charge[index];
        if !mass.is_finite() || mass < 0.0 || !charge.is_finite() {
            return Err("structural fingerprint requires finite mass and charge".into());
        }
        hash.update((name.len() as u64).to_le_bytes());
        hash.update(name);
        hash.update(particles.kind[index].0.to_le_bytes());
        hash.update(mass.to_bits().to_le_bytes());
        hash.update(charge.to_bits().to_le_bytes());
    }
    let labels = system.atom_labels();
    hash.update((labels.len() as u64).to_le_bytes());
    for label in labels {
        for value in [&label.atom, &label.residue] {
            hash.update((value.len() as u64).to_le_bytes());
            hash.update(value.as_bytes());
        }
        hash.update((label.residue_number as u64).to_le_bytes());
        hash.update([label.atomic_number]);
    }
    hash.update((system.molecules().count() as u64).to_le_bytes());
    for molecule in system.molecules() {
        let indices = molecule.indexes();
        hash.update((indices.start as u64).to_le_bytes());
        hash.update((indices.end as u64).to_le_bytes());
        let mut bonds: Vec<_> = molecule.bonds().iter().map(|bond| (bond.i(), bond.j())).collect();
        bonds.sort_unstable();
        hash.update((bonds.len() as u64).to_le_bytes());
        for (first, second) in bonds {
            hash.update((first as u64).to_le_bytes());
            hash.update((second as u64).to_le_bytes());
        }
    }
    Ok(format!("{:x}", hash.finalize()))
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

    pub(crate) fn binding_sha256(&self) -> Result<String, String> {
        self.validate()?;
        Ok(format!("{:x}", Sha256::digest(self.to_json()?.as_bytes())))
    }

    pub(crate) fn particle_count(&self) -> usize {
        self.position_bits.len()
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
        write_envelope(path.as_ref(), "fixed-cell-phase-space", self.to_json()?)
    }

    /// Read and verify a phase-space component file before using [`Self::restore`].
    ///
    /// A successful read verifies the envelope and internal phase-space fields;
    /// it does not verify topology or the remainder of the simulation state.
    pub fn read_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        Self::from_json(&read_envelope(path.as_ref(), "fixed-cell-phase-space")?)
    }

    fn verify_system(&self, system: &System, input_sha256: &str) -> Result<(), String> {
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
        Ok(())
    }

    /// Apply to a matching fixed-cell system after validating all fields.
    ///
    /// The caller must independently verify that the input digest identifies
    /// this system and restore all other simulation state before continuing.
    pub fn restore(&self, system: &mut System, input_sha256: &str) -> Result<(), String> {
        self.verify_system(system, input_sha256)?;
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

/// Variable orthorhombic-cell phase space only; not an NPT checkpoint.
///
/// Callers must separately restore the integrator, thermostat, barostat and
/// outputs, and verify that the supplied digests describe the actual inputs.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OrthorhombicPhaseSpace {
    version: u8,
    input_bundle_sha256: String,
    structure_sha256: String,
    phase: FixedCellPhaseSpace,
    binding_sha256: String,
}

impl OrthorhombicPhaseSpace {
    /// Capture the completed-step cell, particles and clock for a verified input.
    pub fn capture(
        system: &System,
        input_sha256: &str,
        input_bundle_sha256: &str,
    ) -> Result<Self, String> {
        let mut state = Self {
            version: 1,
            input_bundle_sha256: input_bundle_sha256.into(),
            structure_sha256: structural_fingerprint(system)?,
            phase: FixedCellPhaseSpace::capture(system, input_sha256)?,
            binding_sha256: String::new(),
        };
        state.binding_sha256 = state.calculate_binding()?;
        state.validate()?;
        Ok(state)
    }

    fn calculate_binding(&self) -> Result<String, String> {
        let mut hash = Sha256::new();
        hash.update(b"gumol-orthorhombic-phase-space-v1\0");
        for item in [
            &self.input_bundle_sha256,
            &self.structure_sha256,
            &self.phase.to_json()?,
        ] {
            hash.update((item.len() as u64).to_le_bytes());
            hash.update(item.as_bytes());
        }
        Ok(format!("{:x}", hash.finalize()))
    }

    fn validate(&self) -> Result<(), String> {
        self.phase.validate()?;
        if self.version != 1
            || !valid_digest(&self.input_bundle_sha256)
            || !valid_digest(&self.structure_sha256)
            || !valid_digest(&self.binding_sha256)
            || self.phase.cell_shape != "orthorhombic"
        {
            return Err("invalid orthorhombic phase-space header".into());
        }
        for i in 0..3 {
            for j in 0..3 {
                let x = number(&self.phase.cell_bits[i][j])?;
                if (i == j && x <= 0.0) || (i != j && x.to_bits() != 0) {
                    return Err("invalid orthorhombic cell matrix".into());
                }
            }
        }
        if self.binding_sha256 != self.calculate_binding()? {
            return Err("orthorhombic phase-space binding mismatch".into());
        }
        Ok(())
    }

    /// Encode the component and its accidental-corruption binding.
    pub fn to_json(&self) -> Result<String, String> {
        self.validate()?;
        serde_json::to_string(self).map_err(|e| e.to_string())
    }

    /// Parse and validate without mutating the target system.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let state: Self = serde_json::from_str(text).map_err(|e| e.to_string())?;
        state.validate()?;
        Ok(state)
    }

    /// Atomically store this component; durability and caller ownership match fixed-cell recovery.
    pub fn write_file_atomic<P: AsRef<Path>>(&self, path: P) -> Result<(), String> {
        write_envelope(path.as_ref(), "orthorhombic-phase-space", self.to_json()?)
    }

    /// Read and verify this component's envelope and binding.
    pub fn read_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        Self::from_json(&read_envelope(path.as_ref(), "orthorhombic-phase-space")?)
    }

    /// Restore into a cloned, verified system and commit only on success.
    pub fn restore(
        &self,
        system: &mut System,
        input_sha256: &str,
        input_bundle_sha256: &str,
    ) -> Result<(), String> {
        self.validate()?;
        if input_bundle_sha256 != self.input_bundle_sha256
            || structural_fingerprint(system)? != self.structure_sha256
        {
            return Err("input bundle or structure differs from saved state".into());
        }
        let mut target = system.clone();
        target.cell = UnitCell::ortho(
            number(&self.phase.cell_bits[0][0])?,
            number(&self.phase.cell_bits[1][1])?,
            number(&self.phase.cell_bits[2][2])?,
        );
        self.phase.restore(&mut target, input_sha256)?;
        *system = target;
        Ok(())
    }
}

/// Completed-step state for fixed-cell hydrogen-constrained velocity Verlet and seeded CSVR.
/// The caller binds the Amber inputs, numerical settings and segment outputs separately.
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConstrainedNvtCheckpoint {
    version: u8,
    phase: FixedCellPhaseSpace,
    integrator: ConstrainedVelocityVerletState,
    thermostat: serde_json::Value,
}

impl ConstrainedNvtCheckpoint {
    /// Snapshot the cache and random stream without advancing or projecting the system.
    pub fn capture(
        system: &System,
        integrator: &VelocityVerlet,
        thermostat: &CSVRThermostat,
        input: &str,
        bundle: &str,
    ) -> Result<Self, String> {
        let count = crate::md::ConstraintMonitor::hydrogen_bonds(system)?.targets().len();
        if count == 0
            || system.simulated_degrees_of_freedom != gumol_core::DegreesOfFreedom::Frozen(count)
        {
            return Err(
                "NVT checkpoint requires the configured constrained degrees of freedom".into()
            );
        }
        Ok(Self {
            version: 1,
            phase: FixedCellPhaseSpace::capture(system, input)?,
            integrator: integrator.capture_constrained_state(system, input, bundle)?,
            thermostat: thermostat.random_state()?.to_json(),
        })
    }

    /// Publish a new checksummed checkpoint and synchronize its directory.
    pub fn write_file_new(&self, path: &Path) -> Result<(), String> {
        write_envelope_new(
            path,
            "constrained-nvt",
            serde_json::to_string(self).map_err(|e| e.to_string())?,
        )
    }

    /// Restore into owned components. Continue with integration directly, without ordinary setup.
    pub fn restore_file(
        path: &Path,
        mut system: System,
        mut integrator: VelocityVerlet,
        mut thermostat: CSVRThermostat,
        input: &str,
        bundle: &str,
    ) -> Result<(System, VelocityVerlet, CSVRThermostat), String> {
        let state: Self = serde_json::from_str(&read_envelope(path, "constrained-nvt")?)
            .map_err(|e| e.to_string())?;
        if state.version != 1 {
            return Err("unsupported constrained NVT checkpoint version".into());
        }
        state.phase.restore(&mut system, input)?;
        let count = crate::md::ConstraintMonitor::hydrogen_bonds(&system)?.targets().len();
        if count == 0 {
            return Err("NVT checkpoint has no active constraints".into());
        }
        system.simulated_degrees_of_freedom = gumol_core::DegreesOfFreedom::Frozen(count);
        integrator.restore_constrained_state(&state.integrator, &system, input, bundle)?;
        thermostat.restore_random_state(&CSVRRandomState::from_json(&state.thermostat)?)?;
        Ok((system, integrator, thermostat))
    }
}

/// Unified CLI simulation checkpoint covering unconstrained NVT/NVE, constrained NVT,
/// and experimental molecular NPT runs.
#[derive(Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum CliCheckpoint {
    /// Fixed-cell unconstrained velocity-Verlet state with optional CSVR random stream.
    UnconstrainedNvt {
        /// Schema version (1).
        version: u8,
        /// Input bundle digest supplied by the caller.
        input_bundle_sha256: String,
        /// Exact phase-space coordinates, velocities, step, and time.
        phase: FixedCellPhaseSpace,
        /// Cached velocity-Verlet accelerations and timestep.
        integrator: VelocityVerletState,
        /// Optional built-in CSVR thermostat state.
        thermostat: Option<serde_json::Value>,
    },
    /// Fixed-cell hydrogen-constrained velocity-Verlet state with optional CSVR random stream.
    ConstrainedNvt {
        /// Schema version (1).
        version: u8,
        /// Exact phase-space coordinates, velocities, step, and time.
        phase: FixedCellPhaseSpace,
        /// Cached constrained velocity-Verlet accelerations and targets digest.
        integrator: ConstrainedVelocityVerletState,
        /// Optional built-in CSVR thermostat state.
        thermostat: Option<serde_json::Value>,
    },
    /// Experimental molecular-NPT component bundle.
    ExperimentalNpt {
        /// Saved molecular-NPT checkpoint payload.
        checkpoint: ExperimentalNptCheckpoint,
    },
    /// Canonical C-rescale NPT state (unconstrained or hydrogen-constrained).
    CRescaleNpt {
        /// Schema version (1).
        version: u8,
        /// Exact orthorhombic phase space, cell dimensions, step, and time.
        phase: OrthorhombicPhaseSpace,
        /// Cached C-rescale accelerations, next scaling factors, and PRNG stream.
        integrator: crate::md::CRescaleState,
        /// Optional built-in CSVR thermostat state.
        thermostat: Option<serde_json::Value>,
    },
}

const BINARY_CHECKPOINT_MAGIC: &[u8; 8] = b"GCKPT01\0";
const BINARY_ARRAY_KEYS: &[&str] = &["position_bits", "velocity_bits", "acceleration_bits"];

fn extract_binary_arrays(
    value: &mut serde_json::Value,
    blocks: &mut Vec<Vec<u64>>,
) -> Result<(), String> {
    match value {
        serde_json::Value::Object(map) => {
            for (k, v) in map.iter_mut() {
                if BINARY_ARRAY_KEYS.contains(&k.as_str()) {
                    let rows = v
                        .as_array()
                        .ok_or_else(|| format!("expected array for checkpoint field `{k}`"))?;
                    let mut words = Vec::with_capacity(rows.len() * 3);
                    for row in rows {
                        let triple = row
                            .as_array()
                            .filter(|t| t.len() == 3)
                            .ok_or_else(|| format!("invalid triple in checkpoint field `{k}`"))?;
                        for elem in triple {
                            let hex = elem
                                .as_str()
                                .ok_or_else(|| format!("non-string bit value in `{k}`"))?;
                            let word = u64::from_str_radix(hex, 16)
                                .map_err(|_| format!("invalid hex bit value in `{k}`"))?;
                            words.push(word);
                        }
                    }
                    let idx = blocks.len();
                    blocks.push(words);
                    *v = serde_json::Value::from(idx as u64);
                } else {
                    extract_binary_arrays(v, blocks)?;
                }
            }
        }
        serde_json::Value::Array(items) => {
            for item in items {
                extract_binary_arrays(item, blocks)?;
            }
        }
        _ => {}
    }
    Ok(())
}

fn restore_binary_arrays(value: &mut serde_json::Value, blocks: &[Vec<u64>]) -> Result<(), String> {
    match value {
        serde_json::Value::Object(map) => {
            for (k, v) in map.iter_mut() {
                if BINARY_ARRAY_KEYS.contains(&k.as_str()) {
                    let idx =
                        v.as_u64().ok_or_else(|| format!("invalid binary block index for `{k}`"))?
                            as usize;
                    let words = blocks
                        .get(idx)
                        .ok_or_else(|| format!("missing binary block {idx} for `{k}`"))?;
                    if !words.len().is_multiple_of(3) {
                        return Err(format!("binary block {idx} length not divisible by 3"));
                    }
                    let mut rows = Vec::with_capacity(words.len() / 3);
                    for triple in words.chunks_exact(3) {
                        rows.push(serde_json::Value::Array(vec![
                            serde_json::Value::String(format!("{:016x}", triple[0])),
                            serde_json::Value::String(format!("{:016x}", triple[1])),
                            serde_json::Value::String(format!("{:016x}", triple[2])),
                        ]));
                    }
                    *v = serde_json::Value::Array(rows);
                } else {
                    restore_binary_arrays(v, blocks)?;
                }
            }
        }
        serde_json::Value::Array(items) => {
            for item in items {
                restore_binary_arrays(item, blocks)?;
            }
        }
        _ => {}
    }
    Ok(())
}

fn write_binary_checkpoint(destination: &Path, checkpoint: &CliCheckpoint) -> Result<(), String> {
    use std::io::Write;
    let parent = destination
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    if !parent.is_dir() {
        return Err("checkpoint parent directory does not exist".into());
    }
    let mut meta = serde_json::to_value(checkpoint).map_err(|e| e.to_string())?;
    let mut blocks = Vec::new();
    extract_binary_arrays(&mut meta, &mut blocks)?;
    let meta_bytes = serde_json::to_vec(&meta).map_err(|e| e.to_string())?;

    let (mut temporary, file) = create_temporary(parent, destination)?;
    let mut writer = BufWriter::with_capacity(1 << 20, file);
    let mut hasher = Sha256::new();

    let mut write_hashed = |bytes: &[u8]| -> Result<(), String> {
        hasher.update(bytes);
        writer.write_all(bytes).map_err(|e| e.to_string())
    };

    write_hashed(BINARY_CHECKPOINT_MAGIC)?;
    write_hashed(&(meta_bytes.len() as u64).to_le_bytes())?;
    write_hashed(&meta_bytes)?;
    write_hashed(&(blocks.len() as u64).to_le_bytes())?;
    for block in &blocks {
        write_hashed(&(block.len() as u64).to_le_bytes())?;
        for &word in block {
            write_hashed(&word.to_le_bytes())?;
        }
    }
    let digest = hasher.finalize();
    writer.write_all(&digest).map_err(|e| e.to_string())?;
    writer.flush().map_err(|e| e.to_string())?;
    let file = writer.into_inner().map_err(|e| e.into_error().to_string())?;
    file.sync_all().map_err(|e| e.to_string())?;
    fs::rename(temporary.0.as_ref().expect("owned temporary file"), destination)
        .map_err(|e| e.to_string())?;
    temporary.0 = None;
    File::open(parent)
        .and_then(|directory| directory.sync_all())
        .map_err(|e| e.to_string())?;
    Ok(())
}

fn read_binary_checkpoint(bytes: &[u8]) -> Result<CliCheckpoint, String> {
    if bytes.len() < BINARY_CHECKPOINT_MAGIC.len() + 32 {
        return Err("binary checkpoint file is truncated".into());
    }
    let (body, trailing_sha) = bytes.split_at(bytes.len() - 32);
    let computed = Sha256::digest(body);
    if computed.as_slice() != trailing_sha {
        return Err("binary checkpoint SHA-256 digest mismatch".into());
    }
    let mut cursor = BINARY_CHECKPOINT_MAGIC.len();
    let read_u64 = |cursor: &mut usize| -> Result<u64, String> {
        let end = cursor
            .checked_add(8)
            .ok_or_else(|| "binary checkpoint cursor overflow".to_string())?;
        let slice = body
            .get(*cursor..end)
            .ok_or_else(|| "truncated binary checkpoint header".to_string())?;
        *cursor = end;
        Ok(u64::from_le_bytes(slice.try_into().expect("8 bytes")))
    };
    let meta_len_u64 = read_u64(&mut cursor)?;
    let meta_len = usize::try_from(meta_len_u64)
        .map_err(|_| "binary checkpoint metadata length overflow".to_string())?;
    let meta_end = cursor
        .checked_add(meta_len)
        .ok_or_else(|| "binary checkpoint metadata end overflow".to_string())?;
    let meta_bytes = body
        .get(cursor..meta_end)
        .ok_or_else(|| "truncated binary checkpoint metadata".to_string())?;
    cursor = meta_end;
    let mut meta: serde_json::Value =
        serde_json::from_slice(meta_bytes).map_err(|e| e.to_string())?;

    let block_count_u64 = read_u64(&mut cursor)?;
    let remaining = body.len().saturating_sub(cursor);
    let max_blocks = remaining / 8;
    let block_count = usize::try_from(block_count_u64)
        .ok()
        .filter(|&count| count <= max_blocks)
        .ok_or_else(|| "binary checkpoint block count exceeds remaining payload".to_string())?;
    let mut blocks = Vec::with_capacity(block_count);
    for _ in 0..block_count {
        let word_count_u64 = read_u64(&mut cursor)?;
        let word_count = usize::try_from(word_count_u64)
            .map_err(|_| "binary checkpoint block size overflow".to_string())?;
        let byte_len = word_count
            .checked_mul(8)
            .ok_or_else(|| "binary checkpoint block size overflow".to_string())?;
        let block_end = cursor
            .checked_add(byte_len)
            .ok_or_else(|| "binary checkpoint payload end overflow".to_string())?;
        let raw = body
            .get(cursor..block_end)
            .ok_or_else(|| "truncated binary checkpoint payload".to_string())?;
        cursor = block_end;
        let mut words = Vec::with_capacity(word_count);
        for chunk in raw.chunks_exact(8) {
            words.push(u64::from_le_bytes(chunk.try_into().expect("8 bytes")));
        }
        blocks.push(words);
    }
    if cursor != body.len() {
        return Err("unexpected trailing bytes in binary checkpoint".into());
    }
    restore_binary_arrays(&mut meta, &blocks)?;
    serde_json::from_value(meta).map_err(|e| e.to_string())
}

impl CliCheckpoint {
    /// Atomically write a checksummed CLI checkpoint using buffered I/O and directory sync.
    ///
    /// Paths ending in `.gckpt` use the compact IEEE-754 binary container (`GCKPT01`);
    /// other extensions use the JSON recovery envelope.
    pub fn write_file_atomic<P: AsRef<Path>>(&self, path: P) -> Result<(), String> {
        let path = path.as_ref();
        if path.extension().and_then(|ext| ext.to_str()) == Some("gckpt") {
            return write_binary_checkpoint(path, self);
        }
        let payload = serde_json::to_string(self).map_err(|e| e.to_string())?;
        write_envelope(path, "cli-checkpoint", payload)
    }

    /// Read and verify a checksummed CLI checkpoint (auto-detecting binary `.gckpt` or JSON).
    pub fn read_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let bytes = fs::read(path.as_ref()).map_err(|e| e.to_string())?;
        if bytes.starts_with(BINARY_CHECKPOINT_MAGIC) {
            return read_binary_checkpoint(&bytes);
        }
        let payload = read_envelope_bytes(&bytes, "cli-checkpoint")?;
        serde_json::from_str(&payload).map_err(|e| e.to_string())
    }
}

/// Experimental molecular-NPT component bundle, not a `Simulation` resume API.
///
/// Callers must supply matching completed-step components, independently verify
/// the input and force-field digests, and manage output continuity. It does not
/// establish ensemble validity or support additional controls and force providers.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ExperimentalNptCheckpoint {
    version: u8,
    phase: String,
    integrator: String,
    thermostat: serde_json::Value,
    barostat: serde_json::Value,
    binding_sha256: String,
}

/// Restored, owned component values. A separate driver must execute them in
/// the same ordering as the molecular-NPT algorithm; `Simulation::run` setup
/// is not resume-aware and must not be called on these components as-is.
pub type ExperimentalNptComponents =
    (System, VelocityVerlet, CSVRThermostat, ExperimentalMolecularMonteCarloBarostat);

impl ExperimentalNptCheckpoint {
    /// Capture all four components from the same completed step.
    pub fn capture(
        system: &System,
        integrator: &VelocityVerlet,
        thermostat: &CSVRThermostat,
        barostat: &ExperimentalMolecularMonteCarloBarostat,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<Self, String> {
        if !thermostat.canonical_temperature().is_some_and(|temperature| {
            temperature.is_finite()
                && (temperature - barostat.temperature()).abs() <= 1e-12 * barostat.temperature()
        }) {
            return Err("NPT thermostat and barostat temperatures differ".into());
        }
        Self::capture_components(
            system,
            &integrator.capture_constrained_state(system, input_sha256, bundle_sha256)?,
            &thermostat.random_state().map_err(str::to_owned)?,
            &barostat.capture_random_state(system)?,
            input_sha256,
            bundle_sha256,
        )
    }

    pub(crate) fn capture_components(
        system: &System,
        integrator: &ConstrainedVelocityVerletState,
        thermostat: &CSVRRandomState,
        barostat: &MolecularBarostatState,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<Self, String> {
        let count = crate::md::ConstraintMonitor::hydrogen_bonds(system)?.targets().len();
        if count == 0
            || system.simulated_degrees_of_freedom != gumol_core::DegreesOfFreedom::Frozen(count)
        {
            return Err("NPT system degrees of freedom do not match its constraints".into());
        }
        let mut state = Self {
            version: 1,
            phase: OrthorhombicPhaseSpace::capture(system, input_sha256, bundle_sha256)?
                .to_json()?,
            integrator: integrator.to_json()?,
            thermostat: thermostat.to_json(),
            barostat: barostat.to_json(),
            binding_sha256: String::new(),
        };
        state.binding_sha256 = state.calculate_binding()?;
        state.validate()?;
        Ok(state)
    }

    pub(crate) fn verify_restored_phase(
        &self,
        system: &System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<(), String> {
        self.validate()?;
        if self.phase
            != OrthorhombicPhaseSpace::capture(system, input_sha256, bundle_sha256)?.to_json()?
        {
            return Err("restored phase changed before simulation setup".into());
        }
        Ok(())
    }

    fn calculate_binding(&self) -> Result<String, String> {
        let csvr = CSVRRandomState::from_json(&self.thermostat)?.to_json().to_string();
        let barostat = MolecularBarostatState::from_json(&self.barostat)?.to_json().to_string();
        let mut hash = Sha256::new();
        hash.update(b"gumol-experimental-molecular-npt-bundle-v1\0");
        for item in [&self.phase, &self.integrator, &csvr, &barostat] {
            hash.update((item.len() as u64).to_le_bytes());
            hash.update(item.as_bytes());
        }
        Ok(format!("{:x}", hash.finalize()))
    }

    fn validate(&self) -> Result<(), String> {
        if self.version != 1 || !valid_digest(&self.binding_sha256) {
            return Err("invalid experimental NPT bundle header".into());
        }
        let _ = OrthorhombicPhaseSpace::from_json(&self.phase)?;
        let _ = ConstrainedVelocityVerletState::from_json(&self.integrator)?;
        let _ = CSVRRandomState::from_json(&self.thermostat)?;
        let _ = MolecularBarostatState::from_json(&self.barostat)?;
        if self.binding_sha256 != self.calculate_binding()? {
            return Err("experimental NPT bundle binding mismatch".into());
        }
        Ok(())
    }

    /// Encode the component bundle; its digest detects accidental corruption only.
    pub fn to_json(&self) -> Result<String, String> {
        self.validate()?;
        serde_json::to_string(self).map_err(|e| e.to_string())
    }

    /// Parse components and verify their bundle binding.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let state: Self = serde_json::from_str(text).map_err(|e| e.to_string())?;
        state.validate()?;
        Ok(state)
    }

    /// Atomically store the component bundle in a checked envelope.
    pub fn write_file_atomic<P: AsRef<Path>>(&self, path: P) -> Result<(), String> {
        write_envelope(path.as_ref(), "experimental-molecular-npt", self.to_json()?)
    }

    /// Atomically publish a new checkpoint without replacing an existing path.
    /// The parent must support hard links and directory sync. If directory
    /// an error occurs after publication, the destination can exist despite error.
    pub fn write_file_new<P: AsRef<Path>>(&self, path: P) -> Result<(), String> {
        write_envelope_new(path.as_ref(), "experimental-molecular-npt", self.to_json()?)
    }

    pub(crate) fn validated_parts(
        &self,
    ) -> Result<(&str, &str, &serde_json::Value, &serde_json::Value), String> {
        self.validate()?;
        Ok((&self.phase, &self.integrator, &self.thermostat, &self.barostat))
    }

    /// Read and verify the checked envelope and component bundle.
    pub fn read_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        Self::from_json(&read_envelope(path.as_ref(), "experimental-molecular-npt")?)
    }

    /// Restore to owned components; failures cannot partially mutate caller-owned values.
    /// Callers must verify force settings and avoid any later ordinary setup call.
    pub fn restore_components(
        &self,
        mut system: System,
        mut integrator: VelocityVerlet,
        mut thermostat: CSVRThermostat,
        mut barostat: ExperimentalMolecularMonteCarloBarostat,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<ExperimentalNptComponents, String> {
        self.validate()?;
        if !thermostat.canonical_temperature().is_some_and(|temperature| {
            temperature.is_finite()
                && (temperature - barostat.temperature()).abs() <= 1e-12 * barostat.temperature()
        }) {
            return Err("NPT thermostat and barostat temperatures differ".into());
        }
        OrthorhombicPhaseSpace::from_json(&self.phase)?.restore(
            &mut system,
            input_sha256,
            bundle_sha256,
        )?;
        integrator.restore_constrained_state(
            &ConstrainedVelocityVerletState::from_json(&self.integrator)?,
            &system,
            input_sha256,
            bundle_sha256,
        )?;
        thermostat
            .restore_random_state(&CSVRRandomState::from_json(&self.thermostat)?)
            .map_err(str::to_owned)?;
        barostat.setup(&system)?;
        barostat
            .restore_random_state(&MolecularBarostatState::from_json(&self.barostat)?, &system)?;
        Ok((system, integrator, thermostat, barostat))
    }
}

/// A diagnostic bundle of fixed-cell phase space, unconstrained velocity-Verlet
/// accelerations and a built-in CSVR random stream.
///
/// This is not a complete checkpoint or a resume API. It does not capture or
/// independently verify force-field parameters, force-provider state, controls,
/// output continuity, environment or the origin of its input digests. The caller
/// must supply components from the same completed step and verify those missing
/// properties separately. Constraints and external CSVR generators are rejected.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UnconstrainedMdBundle {
    version: u8,
    input_bundle_sha256: String,
    phase: FixedCellPhaseSpace,
    integrator: VelocityVerletState,
    csvr_random_state: serde_json::Value,
    binding_sha256: String,
}

impl UnconstrainedMdBundle {
    /// Capture the three components and a caller-supplied run input-bundle digest.
    ///
    /// The caller is responsible for verifying both input digests against the
    /// actual prepared system and ensuring the integrator cache and thermostat
    /// correspond to this same system and step.
    pub fn capture(
        system: &System,
        integrator: &VelocityVerlet,
        thermostat: &CSVRThermostat,
        input_sha256: &str,
        input_bundle_sha256: &str,
    ) -> Result<Self, String> {
        let mut bundle = Self {
            version: 1,
            input_bundle_sha256: input_bundle_sha256.into(),
            phase: FixedCellPhaseSpace::capture(system, input_sha256)?,
            integrator: integrator.capture_state(system, input_sha256)?,
            csvr_random_state: thermostat.random_state().map_err(str::to_owned)?.to_json(),
            binding_sha256: String::new(),
        };
        bundle.binding_sha256 = bundle.calculate_binding()?;
        bundle.validate()?;
        Ok(bundle)
    }

    fn calculate_binding(&self) -> Result<String, String> {
        let phase = self.phase.to_json()?;
        let integrator = self.integrator.to_json()?;
        let normalized = CSVRRandomState::from_json(&self.csvr_random_state)?.to_json();
        let state = &normalized["state"];
        // Encode the validated fields in an explicit order, independent of
        // serde_json map ordering or its preserve_order feature.
        let random = format!(
            "{}:{}:{}:{}:{}:{}:{}",
            normalized["algorithm"].as_str().ok_or("missing CSVR algorithm")?,
            state["x"].as_u64().ok_or("missing CSVR x")?,
            state["y"].as_u64().ok_or("missing CSVR y")?,
            state["z"].as_u64().ok_or("missing CSVR z")?,
            state["w"].as_u64().ok_or("missing CSVR w")?,
            normalized["target_kinetic_per_dof_bits"]
                .as_str()
                .ok_or("missing CSVR target")?,
            normalized["tau_bits"].as_str().ok_or("missing CSVR tau")?,
        );
        let mut hash = Sha256::new();
        hash.update(b"gumol-unconstrained-md-bundle-v1\0");
        for item in [&self.input_bundle_sha256, &phase, &integrator, &random] {
            hash.update((item.len() as u64).to_le_bytes());
            hash.update(item.as_bytes());
        }
        Ok(format!("{:x}", hash.finalize()))
    }

    fn validate(&self) -> Result<(), String> {
        if self.version != 1
            || !valid_digest(&self.input_bundle_sha256)
            || !valid_digest(&self.binding_sha256)
        {
            return Err("invalid diagnostic bundle version or input-bundle digest".into());
        }
        self.phase.validate()?;
        self.integrator.verify_phase(&self.phase)?;
        let _ = CSVRRandomState::from_json(&self.csvr_random_state)?;
        if self.binding_sha256 != self.calculate_binding()? {
            return Err("diagnostic bundle component binding mismatch".into());
        }
        Ok(())
    }

    /// Serialize the diagnostic bundle, including its unauthenticated binding digest.
    pub fn to_json(&self) -> Result<String, String> {
        self.validate()?;
        serde_json::to_string(self).map_err(|e| e.to_string())
    }

    /// Parse and cross-check all components without mutating simulation state.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let bundle: Self = serde_json::from_str(text).map_err(|e| e.to_string())?;
        bundle.validate()?;
        Ok(bundle)
    }

    /// Store the bundle in a checksummed file via same-directory atomic rename.
    ///
    /// The file is not authenticated. The caller must prevent concurrent writes
    /// and use a filesystem supporting file and directory sync and atomic rename.
    /// A directory-sync failure after rename can leave the replacement in place
    /// even though this method returns an error.
    pub fn write_file_atomic<P: AsRef<Path>>(&self, path: P) -> Result<(), String> {
        write_envelope(path.as_ref(), "unconstrained-md-diagnostic-bundle", self.to_json()?)
    }

    /// Verify a checksummed file and decode all bundled components.
    pub fn read_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        Self::from_json(&read_envelope(path.as_ref(), "unconstrained-md-diagnostic-bundle")?)
    }

    /// Check a target system and algorithms without changing any of them.
    ///
    /// This checks the supplied digests, particle and cell data, molecular
    /// structure, integrator timestep and constraint policy, and CSVR settings.
    /// Digest origins, force-field identity and all other state remain the
    /// caller's responsibility. Success is not permission to resume a run.
    pub fn verify_component_compatibility(
        &self,
        system: &System,
        integrator: &VelocityVerlet,
        thermostat: &CSVRThermostat,
        input_sha256: &str,
        input_bundle_sha256: &str,
    ) -> Result<(), String> {
        self.validate()?;
        if !valid_digest(input_bundle_sha256) || input_bundle_sha256 != self.input_bundle_sha256 {
            return Err("input-bundle digest does not match diagnostic bundle".into());
        }
        self.phase.verify_system(system, input_sha256)?;
        integrator.verify_state_for_phase(&self.integrator, &self.phase, system)?;
        let saved = CSVRRandomState::from_json(&self.csvr_random_state)?.to_json();
        let current = thermostat.random_state().map_err(str::to_owned)?.to_json();
        for key in ["target_kinetic_per_dof_bits", "tau_bits"] {
            if saved[key] != current[key] {
                return Err("CSVR thermostat settings do not match diagnostic bundle".into());
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::{
        CSVRRandomState, CSVRThermostat, ConstraintPolicy, Integrator, MolecularDynamics,
        Thermostat, VelocityVerlet,
    };
    use crate::Simulation;
    use gumol_core::{LennardJones, Molecule, PairInteraction, Particle, UnitCell};

    const INPUT_HASH: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
    const BUNDLE_HASH: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";

    #[test]
    fn envelope_writers_preserve_escaped_payload_bytes_and_newline() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("checkpoint.json");
        let payload = "\"\\\n".repeat(8193);
        let envelope = RecoveryEnvelope {
            version: 1,
            component: "test".into(),
            sha256: format!("{:x}", Sha256::digest(payload.as_bytes())),
            payload,
        };
        let mut expected = serde_json::to_vec(&envelope).unwrap();
        expected.push(b'\n');
        write_envelope_new(&path, &envelope.component, envelope.payload.clone()).unwrap();
        assert_eq!(fs::read(&path).unwrap(), expected);
        fs::write(&path, b"previous bytes").unwrap();
        write_envelope(&path, &envelope.component, envelope.payload).unwrap();
        assert_eq!(fs::read(&path).unwrap(), expected);
    }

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
    fn orthorhombic_phase_space_restores_variable_cell_atomically() {
        let mut source = system();
        source.cell = UnitCell::ortho(26.0, 29.0, 33.0);
        source.step = 17;
        source.set_simulation_time_fs(Some(17.0));
        source.particles_mut().position[0][0] = 2.345;
        source.particles_mut().velocity[1][1] = -0.123;
        let phase = OrthorhombicPhaseSpace::capture(&source, INPUT_HASH, BUNDLE_HASH).unwrap();
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("variable-cell.json");
        phase.write_file_atomic(&path).unwrap();
        let recovered = OrthorhombicPhaseSpace::read_file(&path).unwrap();
        let mut target = system();
        let before = target.clone();
        assert!(recovered.restore(&mut target, INPUT_HASH, INPUT_HASH).is_err());
        assert_eq!(target.cell, before.cell);
        assert_eq!(target.particles().position, before.particles().position);
        assert!(recovered.restore(&mut target, BUNDLE_HASH, BUNDLE_HASH).is_err());
        assert_eq!(target.cell, before.cell);
        assert_eq!(target.particles().position, before.particles().position);
        recovered.restore(&mut target, INPUT_HASH, BUNDLE_HASH).unwrap();
        assert_eq!(target.cell, source.cell);
        assert_eq!(target.particles().position, source.particles().position);
        assert_eq!(target.particles().velocity, source.particles().velocity);
        assert_eq!(target.step, source.step);
        assert_eq!(target.simulation_time_fs(), source.simulation_time_fs());
        let mut corrupted: serde_json::Value =
            serde_json::from_str(&phase.to_json().unwrap()).unwrap();
        corrupted["phase"]["cell_bits"][0][0] = serde_json::json!("403f000000000000");
        assert!(OrthorhombicPhaseSpace::from_json(&corrupted.to_string()).is_err());
        source.cell = UnitCell::triclinic(26.0, 29.0, 33.0, 80.0, 90.0, 90.0);
        assert!(OrthorhombicPhaseSpace::capture(&source, INPUT_HASH, BUNDLE_HASH).is_err());
    }

    fn diagnostic_bundle() -> (System, VelocityVerlet, CSVRThermostat, UnconstrainedMdBundle) {
        let mut system = system();
        system.set_simulation_time_fs(Some(0.0));
        let mut integrator = VelocityVerlet::new(1.0);
        integrator.setup(&mut system);
        let mut thermostat = CSVRThermostat::with_seed(300.0, 100.0, 17);
        for step in 1..=3 {
            integrator.integrate(&mut system);
            thermostat.apply(&mut system);
            system.step = step;
            system.set_simulation_time_fs(Some(step as f64));
        }
        let bundle = UnconstrainedMdBundle::capture(
            &system,
            &integrator,
            &thermostat,
            INPUT_HASH,
            BUNDLE_HASH,
        )
        .unwrap();
        (system, integrator, thermostat, bundle)
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "keep the complete checkpoint compatibility test together"
    )]
    fn diagnostic_bundle_checks_compatibility_without_mutation() {
        use rand::SeedableRng;
        let (system, integrator, thermostat, bundle) = diagnostic_bundle();
        let encoded = bundle.to_json().unwrap();
        let decoded = UnconstrainedMdBundle::from_json(&encoded).unwrap();
        let mut target = system.clone();
        target.particles_mut().position[0][0] += 0.5;
        target.particles_mut().velocity[0][1] += 0.1;
        let before = FixedCellPhaseSpace::capture(&target, INPUT_HASH).unwrap().to_json().unwrap();
        decoded
            .verify_component_compatibility(
                &target,
                &integrator,
                &thermostat,
                INPUT_HASH,
                BUNDLE_HASH,
            )
            .unwrap();
        assert_eq!(
            FixedCellPhaseSpace::capture(&target, INPUT_HASH).unwrap().to_json().unwrap(),
            before
        );
        assert!(decoded
            .verify_component_compatibility(
                &target,
                &integrator,
                &thermostat,
                INPUT_HASH,
                &"c".repeat(64)
            )
            .is_err());
        assert!(decoded
            .verify_component_compatibility(
                &target,
                &integrator,
                &thermostat,
                &"c".repeat(64),
                BUNDLE_HASH
            )
            .is_err());
        assert!(decoded
            .verify_component_compatibility(
                &target,
                &VelocityVerlet::new(2.0),
                &thermostat,
                INPUT_HASH,
                BUNDLE_HASH
            )
            .is_err());
        let constrained =
            VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        assert!(decoded
            .verify_component_compatibility(
                &target,
                &constrained,
                &thermostat,
                INPUT_HASH,
                BUNDLE_HASH
            )
            .is_err());
        let other_thermostat = CSVRThermostat::with_seed(310.0, 100.0, 17);
        assert!(decoded
            .verify_component_compatibility(
                &target,
                &integrator,
                &other_thermostat,
                INPUT_HASH,
                BUNDLE_HASH
            )
            .is_err());
        let external =
            CSVRThermostat::from_rng(300.0, 100.0, Box::new(rand::rngs::StdRng::seed_from_u64(17)));
        assert!(decoded
            .verify_component_compatibility(
                &target,
                &integrator,
                &external,
                INPUT_HASH,
                BUNDLE_HASH
            )
            .is_err());
        assert!(UnconstrainedMdBundle::capture(
            &target,
            &integrator,
            &external,
            INPUT_HASH,
            BUNDLE_HASH
        )
        .is_err());
        let mut changed_bonds = system.clone();
        let _ = changed_bonds.add_bond(0, 1);
        let bonds_before = FixedCellPhaseSpace::capture(&changed_bonds, INPUT_HASH)
            .unwrap()
            .to_json()
            .unwrap();
        assert!(decoded
            .verify_component_compatibility(
                &changed_bonds,
                &integrator,
                &thermostat,
                INPUT_HASH,
                BUNDLE_HASH
            )
            .is_err());
        assert_eq!(
            FixedCellPhaseSpace::capture(&changed_bonds, INPUT_HASH)
                .unwrap()
                .to_json()
                .unwrap(),
            bonds_before
        );
        assert_eq!(
            FixedCellPhaseSpace::capture(&target, INPUT_HASH).unwrap().to_json().unwrap(),
            before
        );
        target.particles_mut().charge[0] = 1.0;
        let changed = FixedCellPhaseSpace::capture(&target, INPUT_HASH).unwrap().to_json().unwrap();
        assert!(decoded
            .verify_component_compatibility(
                &target,
                &integrator,
                &thermostat,
                INPUT_HASH,
                BUNDLE_HASH
            )
            .is_err());
        assert_eq!(
            FixedCellPhaseSpace::capture(&target, INPUT_HASH).unwrap().to_json().unwrap(),
            changed
        );
        assert_eq!(
            integrator.capture_state(&system, INPUT_HASH).unwrap().to_json().unwrap(),
            bundle.integrator.to_json().unwrap()
        );
        assert_eq!(thermostat.random_state().unwrap().to_json(), bundle.csvr_random_state);
    }

    #[test]
    fn diagnostic_bundle_rejects_mixed_or_invalid_components() {
        let (mut system, mut integrator, mut thermostat, bundle) = diagnostic_bundle();
        let original = bundle.to_json().unwrap();
        integrator.integrate(&mut system);
        thermostat.apply(&mut system);
        system.step += 1;
        system.set_simulation_time_fs(Some(4.0));
        let later = UnconstrainedMdBundle::capture(
            &system,
            &integrator,
            &thermostat,
            INPUT_HASH,
            BUNDLE_HASH,
        )
        .unwrap();
        let mut mixed: serde_json::Value = serde_json::from_str(&original).unwrap();
        mixed["integrator"] =
            serde_json::from_str::<serde_json::Value>(&later.integrator.to_json().unwrap())
                .unwrap();
        assert!(UnconstrainedMdBundle::from_json(&mixed.to_string()).is_err());
        mixed = serde_json::from_str(&original).unwrap();
        mixed["input_bundle_sha256"] = serde_json::json!("c".repeat(64));
        assert!(UnconstrainedMdBundle::from_json(&mixed.to_string())
            .err()
            .unwrap()
            .contains("binding mismatch"));
        mixed = serde_json::from_str(&original).unwrap();
        mixed["csvr_random_state"] =
            CSVRThermostat::with_seed(300.0, 100.0, 18).random_state().unwrap().to_json();
        assert!(UnconstrainedMdBundle::from_json(&mixed.to_string())
            .err()
            .unwrap()
            .contains("binding mismatch"));
        for (key, value) in [
            ("version", serde_json::json!(2)),
            ("input_bundle_sha256", serde_json::json!("bad")),
            ("extra", serde_json::json!(true)),
        ] {
            let mut invalid: serde_json::Value = serde_json::from_str(&original).unwrap();
            invalid[key] = value;
            assert!(UnconstrainedMdBundle::from_json(&invalid.to_string()).is_err());
        }
        let mut invalid: serde_json::Value = serde_json::from_str(&original).unwrap();
        invalid["csvr_random_state"]["state"]["x"] = serde_json::json!(0);
        invalid["csvr_random_state"]["state"]["y"] = serde_json::json!(0);
        invalid["csvr_random_state"]["state"]["z"] = serde_json::json!(0);
        invalid["csvr_random_state"]["state"]["w"] = serde_json::json!(0);
        assert!(UnconstrainedMdBundle::from_json(&invalid.to_string()).is_err());
        let constrained =
            VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        assert!(UnconstrainedMdBundle::capture(
            &system,
            &constrained,
            &thermostat,
            INPUT_HASH,
            BUNDLE_HASH
        )
        .is_err());
        assert!(UnconstrainedMdBundle::capture(
            &system,
            &integrator,
            &thermostat,
            INPUT_HASH,
            "bad"
        )
        .is_err());
    }

    #[test]
    fn diagnostic_bundle_check_does_not_verify_force_field_parameters() {
        let (system, integrator, thermostat, bundle) = diagnostic_bundle();
        let mut changed = system.clone();
        changed.set_pair_potential(
            ("Ar", "Ar"),
            PairInteraction::new(
                Box::new(LennardJones {
                    epsilon: 2.0,
                    sigma: 3.0,
                }),
                10.0,
            ),
        );
        // This success documents a known gap, not restart equivalence.
        assert!(bundle
            .verify_component_compatibility(
                &changed,
                &integrator,
                &thermostat,
                INPUT_HASH,
                BUNDLE_HASH
            )
            .is_ok());
    }

    #[cfg(unix)]
    #[test]
    fn diagnostic_bundle_file_checks_envelope_and_preserves_old_data_on_invalid_save() {
        let (system, integrator, thermostat, bundle) = diagnostic_bundle();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("bundle.json");
        bundle.write_file_atomic(&path).unwrap();
        let original = fs::read(&path).unwrap();
        let read = UnconstrainedMdBundle::read_file(&path).unwrap();
        read.verify_component_compatibility(
            &system,
            &integrator,
            &thermostat,
            INPUT_HASH,
            BUNDLE_HASH,
        )
        .unwrap();
        assert!(FixedCellPhaseSpace::read_file(&path).is_err());
        let mut invalid = bundle.clone();
        invalid.input_bundle_sha256 = "invalid".into();
        assert!(invalid.write_file_atomic(&path).is_err());
        assert_eq!(fs::read(&path).unwrap(), original);
        let mut envelope: serde_json::Value = serde_json::from_slice(&original).unwrap();
        envelope["payload"] = serde_json::json!("corrupted");
        fs::write(&path, envelope.to_string()).unwrap();
        assert!(UnconstrainedMdBundle::read_file(&path).is_err());
        let mut envelope: serde_json::Value = serde_json::from_slice(&original).unwrap();
        let mut payload: serde_json::Value =
            serde_json::from_str(envelope["payload"].as_str().unwrap()).unwrap();
        payload["csvr_random_state"] =
            CSVRThermostat::with_seed(300.0, 100.0, 18).random_state().unwrap().to_json();
        let payload = payload.to_string();
        envelope["sha256"] = serde_json::json!(format!("{:x}", Sha256::digest(payload.as_bytes())));
        envelope["payload"] = serde_json::json!(payload);
        fs::write(&path, envelope.to_string()).unwrap();
        assert!(UnconstrainedMdBundle::read_file(&path)
            .err()
            .unwrap()
            .contains("binding mismatch"));
        fs::write(&path, &original[..original.len() / 2]).unwrap();
        assert!(UnconstrainedMdBundle::read_file(&path).is_err());
    }

    #[test]
    fn structural_fingerprint_covers_grouping_labels_and_particle_parameters() {
        use gumol_core::AtomLabel;
        let base = system();
        let original = structural_fingerprint(&base).unwrap();
        let mut moved = base.clone();
        moved.particles_mut().position[0][0] += 1.0;
        moved.particles_mut().velocity[0][1] += 1.0;
        assert_eq!(structural_fingerprint(&moved).unwrap(), original);
        moved.particles_mut().kind[0].0 += 1;
        assert_ne!(structural_fingerprint(&moved).unwrap(), original);
        moved.particles_mut().kind[0].0 -= 1;
        moved.particles_mut().charge[0] = 0.5;
        assert_ne!(structural_fingerprint(&moved).unwrap(), original);
        moved.particles_mut().charge[0] = f64::NAN;
        assert!(structural_fingerprint(&moved).is_err());
        moved.particles_mut().charge[0] = 0.0;
        moved.particles_mut().mass[0] = -1.0;
        assert!(structural_fingerprint(&moved).is_err());

        let mut labeled = base.clone();
        let mut labels = vec![AtomLabel::unknown(); base.size()];
        labels[0].residue = "ARG".into();
        labeled.set_atom_labels(labels);
        assert_ne!(structural_fingerprint(&labeled).unwrap(), original);

        // Force-field parameters need separate identity checks.
        let mut changed_potential = base.clone();
        changed_potential.set_pair_potential(
            ("Ar", "Ar"),
            PairInteraction::new(
                Box::new(LennardJones {
                    epsilon: 2.0,
                    sigma: 3.0,
                }),
                10.0,
            ),
        );
        assert_eq!(structural_fingerprint(&changed_potential).unwrap(), original);

        let mut combined = System::with_cell(UnitCell::cubic(30.0));
        let mut molecule = Molecule::new(Particle::new("Ar"));
        molecule.push_unbonded(Particle::new("Ar"));
        combined.add_molecule(molecule);
        assert_ne!(structural_fingerprint(&combined).unwrap(), original);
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
        fn constrained(seed: u64) -> Simulation {
            let integrator =
                VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
            let mut md = MolecularDynamics::from_integrator(Box::new(integrator));
            md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, seed)));
            Simulation::new(Box::new(md))
        }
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

    #[test]
    fn binary_checkpoint_rejects_crafted_huge_block_count_without_oom() {
        let mut crafted = Vec::new();
        crafted.extend_from_slice(BINARY_CHECKPOINT_MAGIC);
        let meta = b"{}";
        crafted.extend_from_slice(&(meta.len() as u64).to_le_bytes());
        crafted.extend_from_slice(meta);
        // Crafted absurd block_count that would OOM Vec::with_capacity if unvalidated.
        crafted.extend_from_slice(&(1u64 << 60).to_le_bytes());
        let sha = Sha256::digest(&crafted);
        crafted.extend_from_slice(sha.as_slice());

        let err = read_binary_checkpoint(&crafted)
            .err()
            .expect("crafted huge block_count must fail cleanly without OOM");
        assert!(err.contains("exceeds remaining payload"), "unexpected error: {err}");

        // Crafted metadata length overflow (`u64::MAX`) with valid SHA-256 trailer.
        let mut crafted_meta = Vec::new();
        crafted_meta.extend_from_slice(BINARY_CHECKPOINT_MAGIC);
        crafted_meta.extend_from_slice(&u64::MAX.to_le_bytes());
        let sha_meta = Sha256::digest(&crafted_meta);
        crafted_meta.extend_from_slice(sha_meta.as_slice());
        assert!(read_binary_checkpoint(&crafted_meta).is_err());
    }
}
