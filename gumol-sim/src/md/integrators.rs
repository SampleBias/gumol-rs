// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use soa_derive::soa_zip;

use gumol_core::{Matrix3, System, UnitCell, Vector3D};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use std::sync::atomic::{AtomicU64, Ordering};

use super::constraints::{
    ConstraintImpulseDiagnostic, ConstraintMonitor, ConstraintPolicy, GpuConstraintSpec,
    StepConstraints,
};
use super::Thermostat;
use crate::recovery::{structural_fingerprint, FixedCellPhaseSpace, OrthorhombicPhaseSpace};
use crate::SimulationError;

static NEXT_VV_OWNER_ID: AtomicU64 = AtomicU64::new(1);

/// Cached acceleration state for an unconstrained velocity-Verlet integrator.
///
/// This is one component, not a checkpoint. The caller must independently
/// verify the full topology, force settings and the phase-space input identity,
/// as well as any thermostat, control, force-provider and output state.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VelocityVerletState {
    version: u8,
    algorithm: String,
    phase_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    structure_sha256: Option<String>,
    timestep_bits: String,
    acceleration_bits: Vec<[String; 3]>,
}

/// Constrained velocity-Verlet cache component, not a complete MD checkpoint.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConstrainedVelocityVerletState {
    version: u8,
    phase_sha256: String,
    structure_sha256: String,
    targets_sha256: String,
    timestep_bits: String,
    acceleration_bits: Vec<[String; 3]>,
}

fn constrained_targets_sha256(system: &System) -> Result<String, String> {
    let monitor = ConstraintMonitor::hydrogen_bonds(system)?;
    let geometry = monitor.inspect(system)?;
    if geometry.distances == 0 || geometry.maximum_relative_error > geometry.tolerance {
        return Err("constrained phase has invalid geometry or no constraints".into());
    }
    let mut hash = Sha256::new();
    hash.update(b"gumol-constrained-targets-v1\0");
    for (i, j, distance) in monitor.targets() {
        hash.update((i as u64).to_le_bytes());
        hash.update((j as u64).to_le_bytes());
        hash.update(distance.to_bits().to_le_bytes());
    }
    Ok(format!("{:x}", hash.finalize()))
}

impl ConstrainedVelocityVerletState {
    fn validate(&self) -> Result<(), String> {
        let valid_hash = |v: &str| {
            v.len() == 64 && v.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        };
        if self.version != 1
            || !valid_hash(&self.phase_sha256)
            || !valid_hash(&self.structure_sha256)
            || !valid_hash(&self.targets_sha256)
            || read_saved_float(&self.timestep_bits)? <= 0.0
            || self.acceleration_bits.is_empty()
        {
            return Err("invalid constrained velocity-Verlet state".into());
        }
        for value in self.acceleration_bits.iter().flatten() {
            let _ = read_saved_float(value)?;
        }
        Ok(())
    }

    /// Encode this component, not a complete checkpoint.
    pub fn to_json(&self) -> Result<String, String> {
        self.validate()?;
        serde_json::to_string(self).map_err(|e| e.to_string())
    }

    /// Parse a state without mutating an integrator or system.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let state: Self = serde_json::from_str(text).map_err(|e| e.to_string())?;
        state.validate()?;
        Ok(state)
    }
}

fn orthorhombic_phase_sha256(
    system: &System,
    input_sha256: &str,
    bundle_sha256: &str,
) -> Result<String, String> {
    let phase = OrthorhombicPhaseSpace::capture(system, input_sha256, bundle_sha256)?.to_json()?;
    Ok(format!("{:x}", Sha256::digest(phase.as_bytes())))
}

fn saved_float(value: f64) -> String {
    format!("{:016x}", value.to_bits())
}

fn read_saved_float(value: &str) -> Result<f64, String> {
    if value.len() != 16 || !value.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("invalid velocity-Verlet floating-point encoding".into());
    }
    let bits = u64::from_str_radix(value, 16).map_err(|e| e.to_string())?;
    let result = f64::from_bits(bits);
    if !result.is_finite() {
        return Err("non-finite velocity-Verlet state".into());
    }
    Ok(result)
}

fn phase_sha256(system: &System, input_sha256: &str) -> Result<String, String> {
    let phase = FixedCellPhaseSpace::capture(system, input_sha256)?.to_json()?;
    Ok(format!("{:x}", Sha256::digest(phase.as_bytes())))
}

impl VelocityVerletState {
    fn validate(&self) -> Result<(), String> {
        let valid_hash = |text: &str| {
            text.len() == 64
                && text.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        };
        let valid_version = match self.version {
            1 => self.structure_sha256.is_none(),
            2 => self.structure_sha256.as_deref().is_some_and(valid_hash),
            _ => false,
        };
        if !valid_version
            || self.algorithm != "velocity-verlet-unconstrained"
            || !valid_hash(&self.phase_sha256)
            || read_saved_float(&self.timestep_bits)? <= 0.0
            || self.acceleration_bits.is_empty()
        {
            return Err("invalid velocity-Verlet state header".into());
        }
        for value in self.acceleration_bits.iter().flatten() {
            let _ = read_saved_float(value)?;
        }
        Ok(())
    }

    /// Encode this component as versioned JSON.
    pub fn to_json(&self) -> Result<String, String> {
        self.validate()?;
        serde_json::to_string(self).map_err(|error| error.to_string())
    }

    /// Decode and validate a component without changing an integrator or system.
    /// Version 1 components remain readable but cannot be restored because they
    /// do not record the molecular structure.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let state: Self = serde_json::from_str(text).map_err(|error| error.to_string())?;
        state.validate()?;
        Ok(state)
    }

    pub(crate) fn verify_phase(&self, phase: &FixedCellPhaseSpace) -> Result<(), String> {
        self.validate()?;
        if self.structure_sha256.is_none() {
            return Err("version 1 velocity-Verlet state lacks a structural fingerprint".into());
        }
        if self.acceleration_bits.len() != phase.particle_count()
            || self.phase_sha256 != phase.binding_sha256()?
        {
            return Err("phase space does not match velocity-Verlet state".into());
        }
        Ok(())
    }
}

/// The `Integrator` trait define integrator interface for molecular dynamics.
/// An integrator is an algorithm responsible for propagating the equations of
/// motion in the system.
pub trait Integrator {
    /// Capture a supported unconstrained velocity-Verlet cache at a completed step.
    fn capture_unconstrained_state(
        &self,
        _: &System,
        _: &str,
    ) -> Result<VelocityVerletState, String> {
        Err("integrator does not expose an unconstrained velocity-Verlet state".into())
    }
    /// Restore an unconstrained velocity-Verlet cache in place without calling setup.
    fn restore_unconstrained_state(
        &mut self,
        _: &VelocityVerletState,
        _: &System,
        _: &str,
    ) -> Result<(), String> {
        Err("integrator does not support restoring an unconstrained velocity-Verlet state".into())
    }
    /// Capture a supported constrained cache component at a completed step.
    fn capture_constrained_state(
        &self,
        _: &System,
        _: &str,
        _: &str,
    ) -> Result<ConstrainedVelocityVerletState, String> {
        Err("integrator does not expose a constrained velocity-Verlet state".into())
    }
    /// Restore a constrained velocity-Verlet cache in place without calling setup.
    fn restore_constrained_state(
        &mut self,
        _: &ConstrainedVelocityVerletState,
        _: &System,
        _: &str,
        _: &str,
    ) -> Result<(), String> {
        Err("integrator does not support restoring a constrained velocity-Verlet state".into())
    }
    /// Whether this integrator is a C-rescale NPT barostat exposing `CRescaleState`.
    fn is_crescale_barostat(&self) -> bool {
        false
    }
    /// Capture a supported C-rescale NPT barostat state at a completed step.
    fn capture_crescale_state(
        &self,
        _: &System,
        _: &str,
        _: &str,
    ) -> Result<super::CRescaleState, String> {
        Err("integrator does not expose a C-rescale NPT state".into())
    }
    /// Restore a C-rescale NPT barostat state in place without calling setup.
    fn restore_crescale_state(
        &mut self,
        _: &super::CRescaleState,
        _: &System,
        _: &str,
        _: &str,
    ) -> Result<(), String> {
        Err("integrator does not support restoring a C-rescale NPT state".into())
    }
    /// Whether accepted molecular volume trials can refresh this integrator's
    /// cached forces without resetting constraints or projecting velocities.
    fn supports_molecular_volume_moves(&self) -> bool {
        false
    }
    /// Refresh cached forces after an accepted molecular volume move.
    fn refresh_after_volume_move(&mut self, _: &mut System) -> Result<(), &'static str> {
        Err("integrator does not support molecular volume moves")
    }
    /// Physical duration of a step in femtoseconds.
    fn timestep_fs(&self) -> Option<f64> {
        None
    }
    /// Setup the integrator. This function is called once by every simulation
    /// run.
    fn setup(&mut self, _: &mut System) {}
    /// Fallible integrator setup used by [`crate::Simulation::try_run`].
    fn try_setup(&mut self, system: &mut System) -> Result<(), SimulationError> {
        self.setup(system);
        Ok(())
    }
    /// Integrate the equations of motion. This is called at every step of the
    /// simulation.
    fn integrate(&mut self, system: &mut System);
    /// Fallible integration step used by [`crate::Simulation::try_run`].
    fn try_integrate(&mut self, system: &mut System) -> Result<(), SimulationError> {
        self.integrate(system);
        Ok(())
    }
    /// Optional GPU-resident fixed-cell NVT step combining integration,
    /// constraints, and uniform scalar velocity-rescaling thermostat on-device.
    fn try_gpu_resident_nvt_step(
        &mut self,
        _system: &mut System,
        _thermostat: Option<&mut (dyn Thermostat + '_)>,
        _sync_host_positions_velocities: bool,
        _sync_host_accelerations: bool,
    ) -> Result<Option<gumol_core::sys::GpuResidentStepOutput>, SimulationError> {
        Ok(None)
    }
    /// Degrees of freedom removed by holonomic constraints in `system`.
    ///
    /// Unconstrained integrators return 0. Velocity Verlet and the Berendsen
    /// barostats report a [`ConstraintPolicy`] when one is selected.
    fn constrained_degrees_of_freedom(&self, _: &System) -> usize {
        0
    }
}

/// Velocity-Verlet integrator.
///
/// This integrator is time-reversible and symplectic (volume preserving).
pub struct VelocityVerlet {
    /// Unique instance ID for GPU-resident state cache coherence.
    owner_id: u64,
    /// Timestep for the integrator
    timestep: f64,
    /// Storing the accelerations
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
    /// Optional holonomic constraints. The default is none.
    constraints: StepConstraints,
    impulse_diagnostic_ready: bool,
}

impl VelocityVerlet {
    /// Create a new integrator with a timestep of `timestep`.
    pub fn new(timestep: f64) -> VelocityVerlet {
        VelocityVerlet {
            owner_id: NEXT_VV_OWNER_ID.fetch_add(1, Ordering::Relaxed),
            timestep: timestep,
            accelerations: Vec::new(),
            forces: Vec::new(),
            constraints: StepConstraints::none(),
            impulse_diagnostic_ready: false,
        }
    }

    /// Execute one fixed-cell NVT velocity-Verlet + constraint + scalar-thermostat
    /// step directly on a GPU-resident [`gumol_core::ForceProvider`], syncing host
    /// arrays only when `sync_host_positions_velocities` or `sync_host_accelerations`
    /// is true. Returns `Ok(None)` to fall back to the host-coordinated step.
    pub fn try_gpu_resident_nvt_step(
        &mut self,
        system: &mut System,
        thermostat: Option<&mut (dyn Thermostat + '_)>,
        sync_host_positions_velocities: bool,
        sync_host_accelerations: bool,
    ) -> Result<Option<gumol_core::sys::GpuResidentStepOutput>, SimulationError> {
        let Some(provider) = system.force_provider().cloned() else {
            return Ok(None);
        };
        if self.accelerations.len() != system.size() || system.size() == 0 {
            return Ok(None);
        }
        let mut thermostat = thermostat;
        if let Some(ref t) = thermostat {
            if !t.supports_velocity_scale_factor() {
                return Ok(None);
            }
        }
        let spec = self.constraints.gpu_resident_spec(system);
        let constraint_tuple = match spec {
            GpuConstraintSpec::Unconstrained => None,
            GpuConstraintSpec::Device(desc, shake_tol, monitor_tol, radial_tol) => {
                Some((desc, shake_tol, monitor_tol, radial_tol))
            }
            GpuConstraintSpec::Unsupported => return Ok(None),
        };
        let dof = system.degrees_of_freedom();
        let mut scale_fn = |ke: f64| -> f64 {
            match thermostat.as_deref_mut() {
                Some(t) => t.compute_velocity_scale_factor(ke, dof).unwrap_or(1.0),
                None => 1.0,
            }
        };
        let out = provider.gpu_resident_nvt_step(
            system,
            self.owner_id,
            &mut self.accelerations,
            self.timestep,
            constraint_tuple,
            &mut scale_fn,
            sync_host_positions_velocities,
            sync_host_accelerations,
        )?;
        if out.is_some() {
            self.impulse_diagnostic_ready = false;
        }
        Ok(out)
    }

    /// Constrain bonds selected by `policy`.
    ///
    /// [`VelocityVerlet::new`] is unconstrained, which leaves existing
    /// simulations unchanged.
    pub fn with_constraint_policy(mut self, policy: ConstraintPolicy) -> VelocityVerlet {
        let diagnostics = self.constraints.impulse_diagnostic_enabled();
        self.constraints = StepConstraints::new(policy);
        self.impulse_diagnostic_ready = false;
        if diagnostics {
            self.constraints.enable_impulse_diagnostic();
        }
        self
    }

    /// Record projection impulses for a fixed-cell, constrained diagnostic.
    /// This does not change pressure or establish a barostat time convention.
    pub fn with_constraint_impulse_diagnostics(mut self) -> VelocityVerlet {
        self.constraints.enable_impulse_diagnostic();
        self.impulse_diagnostic_ready = false;
        self
    }

    /// Return the latest completed step's opt-in diagnostic, if one exists.
    /// Only unchanged orthorhombic cells and consistent constraint images are
    /// supported. A changed particle structure invalidates the diagnostic;
    /// force-field identity and provenance are not verified. Reported tensors
    /// are not production pressure corrections.
    pub fn constraint_impulse_diagnostic(
        &self,
    ) -> Result<Option<ConstraintImpulseDiagnostic>, String> {
        if !self.impulse_diagnostic_ready {
            return Ok(None);
        }
        self.constraints.impulse_diagnostic(self.timestep)
    }

    /// Capture cached accelerations at a completed step for an unconstrained system.
    ///
    /// The caller must ensure no position, interaction, cell or force-provider
    /// changes have invalidated the cache since the last integration step.
    /// The caller-supplied input digest is not independently verified.
    pub fn capture_state(
        &self,
        system: &System,
        input_sha256: &str,
    ) -> Result<VelocityVerletState, String> {
        if self.constraints.requested() {
            return Err("constrained velocity-Verlet state is not supported".into());
        }
        if system.size() == 0 || self.accelerations.len() != system.size() {
            return Err("velocity-Verlet integrator is not initialized for this system".into());
        }
        let state = VelocityVerletState {
            version: 2,
            algorithm: "velocity-verlet-unconstrained".into(),
            phase_sha256: phase_sha256(system, input_sha256)?,
            structure_sha256: Some(structural_fingerprint(system)?),
            timestep_bits: saved_float(self.timestep),
            acceleration_bits: self
                .accelerations
                .iter()
                .map(|vector| std::array::from_fn(|i| saved_float(vector[i])))
                .collect(),
        };
        state.validate()?;
        Ok(state)
    }

    // Inspect a saved phase without changing the target system or integrator.
    pub(crate) fn verify_state_for_phase(
        &self,
        state: &VelocityVerletState,
        phase: &FixedCellPhaseSpace,
        system: &System,
    ) -> Result<(), String> {
        state.verify_phase(phase)?;
        let saved_structure = state
            .structure_sha256
            .as_deref()
            .ok_or("version 1 velocity-Verlet state lacks a structural fingerprint")?;
        if self.constraints.requested() {
            return Err("constrained velocity-Verlet state is not supported".into());
        }
        if self.timestep.to_bits() != read_saved_float(&state.timestep_bits)?.to_bits() {
            return Err("velocity-Verlet timestep differs from saved state".into());
        }
        if structural_fingerprint(system)? != saved_structure {
            return Err("molecular structure does not match velocity-Verlet state".into());
        }
        Ok(())
    }

    /// Restore cached accelerations after verifying timestep, phase space and
    /// the ordered particle, label, molecule and bond structure.
    ///
    /// This changes only this integrator. The caller must verify the complete
    /// topology and all other state before integration. Calling `setup` afterward
    /// overwrites these accelerations. This API does not resume a `Simulation`.
    pub fn restore_state(
        &mut self,
        state: &VelocityVerletState,
        system: &System,
        input_sha256: &str,
    ) -> Result<(), String> {
        let phase = FixedCellPhaseSpace::capture(system, input_sha256)?;
        self.verify_state_for_phase(state, &phase, system)?;
        let accelerations = state
            .acceleration_bits
            .iter()
            .map(|row| {
                Ok(Vector3D::new(
                    read_saved_float(&row[0])?,
                    read_saved_float(&row[1])?,
                    read_saved_float(&row[2])?,
                ))
            })
            .collect::<Result<Vec<_>, String>>()?;
        self.accelerations = accelerations;
        self.forces.clear();
        if let Some(provider) = system.force_provider() {
            provider.invalidate_resident_state();
        }
        Ok(())
    }

    /// Capture the constrained cache on a completed orthorhombic-cell step.
    /// The caller must bind the force-field identity and all other state.
    pub fn capture_constrained_state(
        &self,
        system: &System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<ConstrainedVelocityVerletState, String> {
        if !self.constraints.requested()
            || self.constraints.impulse_diagnostic_enabled()
            || system.size() == 0
            || self.accelerations.len() != system.size()
        {
            return Err(
                "constrained velocity-Verlet is not initialized or diagnostics are enabled".into(),
            );
        }
        let state = ConstrainedVelocityVerletState {
            version: 1,
            phase_sha256: orthorhombic_phase_sha256(system, input_sha256, bundle_sha256)?,
            structure_sha256: structural_fingerprint(system)?,
            targets_sha256: constrained_targets_sha256(system)?,
            timestep_bits: saved_float(self.timestep),
            acceleration_bits: self
                .accelerations
                .iter()
                .map(|v| std::array::from_fn(|i| saved_float(v[i])))
                .collect(),
        };
        state.validate()?;
        Ok(state)
    }

    /// Restore a checked cache without projecting coordinates or calling setup.
    /// All other MD components, settings, output and input provenance remain the caller's responsibility.
    pub fn restore_constrained_state(
        &mut self,
        state: &ConstrainedVelocityVerletState,
        system: &System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<(), String> {
        state.validate()?;
        if !self.constraints.requested()
            || self.constraints.impulse_diagnostic_enabled()
            || self.timestep.to_bits() != read_saved_float(&state.timestep_bits)?.to_bits()
            || state.acceleration_bits.len() != system.size()
            || state.phase_sha256 != orthorhombic_phase_sha256(system, input_sha256, bundle_sha256)?
            || state.structure_sha256 != structural_fingerprint(system)?
            || state.targets_sha256 != constrained_targets_sha256(system)?
        {
            return Err("constrained velocity-Verlet state does not match settings or phase".into());
        }
        let accelerations = state
            .acceleration_bits
            .iter()
            .map(|row| {
                Ok(Vector3D::new(
                    read_saved_float(&row[0])?,
                    read_saved_float(&row[1])?,
                    read_saved_float(&row[2])?,
                ))
            })
            .collect::<Result<Vec<_>, String>>()?;
        let error = self.constraints.monitor_saved_positions(system)?;
        if error > 1e-4 {
            return Err("invalid restored constraint geometry".into());
        }
        self.accelerations = accelerations;
        self.forces.clear();
        self.impulse_diagnostic_ready = false;
        if let Some(provider) = system.force_provider() {
            provider.invalidate_resident_state();
        }
        Ok(())
    }
}

impl Integrator for VelocityVerlet {
    fn capture_unconstrained_state(
        &self,
        system: &System,
        input: &str,
    ) -> Result<VelocityVerletState, String> {
        VelocityVerlet::capture_state(self, system, input)
    }
    fn restore_unconstrained_state(
        &mut self,
        state: &VelocityVerletState,
        system: &System,
        input: &str,
    ) -> Result<(), String> {
        VelocityVerlet::restore_state(self, state, system, input)
    }
    fn capture_constrained_state(
        &self,
        system: &System,
        input: &str,
        bundle: &str,
    ) -> Result<ConstrainedVelocityVerletState, String> {
        VelocityVerlet::capture_constrained_state(self, system, input, bundle)
    }
    fn restore_constrained_state(
        &mut self,
        state: &ConstrainedVelocityVerletState,
        system: &System,
        input: &str,
        bundle: &str,
    ) -> Result<(), String> {
        VelocityVerlet::restore_constrained_state(self, state, system, input, bundle)
    }
    fn supports_molecular_volume_moves(&self) -> bool {
        true
    }

    fn refresh_after_volume_move(&mut self, system: &mut System) -> Result<(), &'static str> {
        if self.accelerations.len() != system.size() {
            return Err("velocity Verlet must be initialized before refreshing forces");
        }
        if let Some(provider) = system.force_provider() {
            provider.invalidate_resident_state();
        }
        self.impulse_diagnostic_ready = false;
        system.update_neighbor_list();
        system.forces_into(&mut self.forces);
        for (i, (&mass, acceleration, force)) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces).enumerate()
        {
            if !mass.is_finite() || mass <= 0.0 || (0..3).any(|axis| !force[axis].is_finite()) {
                log::error!("invalid volume-move force or mass at atom {i}");
                return Err("volume-move force or mass is invalid");
            }
            *acceleration = force / mass;
        }
        Ok(())
    }
    fn timestep_fs(&self) -> Option<f64> {
        Some(self.timestep)
    }
    fn constrained_degrees_of_freedom(&self, system: &System) -> usize {
        self.constraints.frozen_degrees(system)
    }
    fn setup(&mut self, system: &mut System) {
        self.try_setup(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_setup(&mut self, system: &mut System) -> Result<(), SimulationError> {
        if let Some(provider) = system.force_provider() {
            provider.invalidate_resident_state();
        }
        self.impulse_diagnostic_ready = false;
        self.constraints.reset_impulse_diagnostic();
        // Project constraints before the initial forces so the first half-kick
        // starts from a satisfied geometry.
        self.constraints.prepare(system);
        system.try_forces_into(&mut self.forces)?;
        self.accelerations = vec![Vector3D::zero(); system.size()];
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            }
        }
        Ok(())
    }

    fn integrate(&mut self, system: &mut System) {
        self.try_integrate(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_gpu_resident_nvt_step(
        &mut self,
        system: &mut System,
        thermostat: Option<&mut (dyn Thermostat + '_)>,
        sync_host_positions_velocities: bool,
        sync_host_accelerations: bool,
    ) -> Result<Option<gumol_core::sys::GpuResidentStepOutput>, SimulationError> {
        VelocityVerlet::try_gpu_resident_nvt_step(
            self,
            system,
            thermostat,
            sync_host_positions_velocities,
            sync_host_accelerations,
        )
    }

    fn try_integrate(&mut self, system: &mut System) -> Result<(), SimulationError> {
        self.impulse_diagnostic_ready = false;
        let dt = self.timestep;
        self.constraints.save_positions(system);

        // Update velocities at t + ∆t/2 and positions at t + ∆t
        let (positions, velocities) = system.positions_and_velocities_mut();
        for ((position, velocity), acceleration) in
            positions.iter_mut().zip(velocities.iter_mut()).zip(&self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
            *position += *velocity * dt;
        }

        self.constraints.try_constrain_positions(system)?;
        self.constraints.correct_half_step_velocity(system, dt);
        system.update_neighbor_list();
        system.try_forces_into(&mut self.forces)?;
        // Update accelerations at t + ∆t
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            // Avoid SIGFPE (division by zero) for zero mass particles
            if mass > 0.0 {
                *acceleration = force / mass;
            } else {
                *acceleration = Vector3D::zero();
            }
        }

        // Update velocities at t + ∆t
        for (velocity, acceleration) in system.velocities_mut().iter_mut().zip(&self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
        }
        self.constraints.try_constrain_velocities(system)?;
        self.impulse_diagnostic_ready = true;
        Ok(())
    }
}

#[cfg(test)]
mod recovery_component_tests {
    use super::*;
    use crate::md::{CSVRRandomState, CSVRThermostat, Thermostat};
    use gumol_core::{LennardJones, Molecule, PairInteraction, Particle, UnitCell};

    const INPUT: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";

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
        system.set_simulation_time_fs(Some(0.0));
        system
    }

    fn step(integrator: &mut VelocityVerlet, thermostat: &mut CSVRThermostat, system: &mut System) {
        integrator.integrate(system);
        thermostat.apply(system);
        system.step += 1;
        system.set_simulation_time_fs(Some(system.simulation_time_fs().unwrap() + 1.0));
    }

    #[test]
    fn stored_accelerations_and_rng_reproduce_unconstrained_split_run() {
        let initial = system();
        let mut original = initial.clone();
        let mut integrator = VelocityVerlet::new(1.0);
        let mut thermostat = CSVRThermostat::with_seed(300.0, 100.0, 17);
        integrator.setup(&mut original);
        for _ in 0..10 {
            step(&mut integrator, &mut thermostat, &mut original);
        }
        let phase = FixedCellPhaseSpace::capture(&original, INPUT).unwrap();
        let saved = integrator.capture_state(&original, INPUT).unwrap().to_json().unwrap();
        let random = thermostat.random_state().unwrap().to_json();

        let mut restored = initial;
        phase.restore(&mut restored, INPUT).unwrap();
        let mut resumed = VelocityVerlet::new(1.0);
        resumed
            .restore_state(&VelocityVerletState::from_json(&saved).unwrap(), &restored, INPUT)
            .unwrap();
        let mut restored_thermostat = CSVRThermostat::with_seed(300.0, 100.0, 99);
        restored_thermostat
            .restore_random_state(&CSVRRandomState::from_json(&random).unwrap())
            .unwrap();
        for _ in 0..20 {
            step(&mut integrator, &mut thermostat, &mut original);
            step(&mut resumed, &mut restored_thermostat, &mut restored);
            assert_eq!(original.particles().position, restored.particles().position);
            assert_eq!(original.particles().velocity, restored.particles().velocity);
            assert_eq!(original.step, restored.step);
            assert_eq!(original.simulation_time_fs(), restored.simulation_time_fs());
        }
    }

    #[test]
    fn rejects_unsupported_mismatched_or_corrupt_components_before_mutation() {
        let mut system = system();
        let mut integrator = VelocityVerlet::new(1.0);
        assert!(integrator.capture_state(&system, INPUT).is_err());
        integrator.setup(&mut system);
        let state = integrator.capture_state(&system, INPUT).unwrap();
        let before = state.to_json().unwrap();
        let mut changed = system.clone();
        changed.particles_mut().position[0][0] += 0.1;
        assert!(integrator.restore_state(&state, &changed, INPUT).is_err());
        assert!(integrator.restore_state(&state, &system, &"b".repeat(64)).is_err());
        assert_eq!(integrator.capture_state(&system, INPUT).unwrap().to_json().unwrap(), before);
        let mut different_timestep = VelocityVerlet::new(2.0);
        assert!(different_timestep.restore_state(&state, &system, INPUT).is_err());
        let mut constrained =
            VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        constrained.setup(&mut changed);
        assert!(constrained.capture_state(&changed, INPUT).is_err());
        assert!(constrained.restore_state(&state, &system, INPUT).is_err());
        for (key, value) in [
            ("version", serde_json::json!(3)),
            ("algorithm", serde_json::json!("verlet")),
            ("phase_sha256", serde_json::json!("bad")),
            ("structure_sha256", serde_json::json!("bad")),
            ("extra", serde_json::json!(1)),
        ] {
            let mut data: serde_json::Value = serde_json::from_str(&before).unwrap();
            data[key] = value;
            assert!(VelocityVerletState::from_json(&data.to_string()).is_err());
        }
        let mut data: serde_json::Value = serde_json::from_str(&before).unwrap();
        data["acceleration_bits"][0][0] = serde_json::json!("7ff8000000000000");
        assert!(VelocityVerletState::from_json(&data.to_string()).is_err());
        let mut data: serde_json::Value = serde_json::from_str(&before).unwrap();
        data["timestep_bits"] = serde_json::json!("0000000000000000");
        assert!(VelocityVerletState::from_json(&data.to_string()).is_err());
        data = serde_json::from_str(&before).unwrap();
        data["acceleration_bits"] = serde_json::json!([]);
        assert!(VelocityVerletState::from_json(&data.to_string()).is_err());

        let mut legacy: serde_json::Value = serde_json::from_str(&before).unwrap();
        legacy["version"] = serde_json::json!(1);
        let _ = legacy.as_object_mut().unwrap().remove("structure_sha256");
        let legacy = VelocityVerletState::from_json(&legacy.to_string()).unwrap();
        assert!(integrator.restore_state(&legacy, &system, INPUT).is_err());
        assert_eq!(integrator.capture_state(&system, INPUT).unwrap().to_json().unwrap(), before);
    }

    #[test]
    fn refuses_changed_bonds_even_when_phase_space_matches() {
        fn bonded(edges: &[(usize, usize)]) -> System {
            let mut molecule = Molecule::new(Particle::with_position("Ar", [0.0, 0.0, 0.0].into()));
            molecule.push_unbonded(Particle::with_position("Ar", [4.0, 0.0, 0.0].into()));
            molecule.push_unbonded(Particle::with_position("Ar", [8.0, 0.0, 0.0].into()));
            for &(a, b) in edges {
                molecule.add_bond(a, b);
            }
            let mut system = System::with_cell(UnitCell::cubic(30.0));
            system.add_molecule(molecule);
            system.set_simulation_time_fs(Some(0.0));
            system
        }
        let mut source = bonded(&[(0, 1), (1, 2)]);
        let equivalent = bonded(&[(1, 2), (0, 1)]);
        let different = bonded(&[(0, 2), (1, 2)]);
        assert_eq!(phase_sha256(&source, INPUT).unwrap(), phase_sha256(&different, INPUT).unwrap());
        assert_eq!(
            structural_fingerprint(&source).unwrap(),
            structural_fingerprint(&equivalent).unwrap()
        );
        assert_ne!(
            structural_fingerprint(&source).unwrap(),
            structural_fingerprint(&different).unwrap()
        );
        let mut integrator = VelocityVerlet::new(1.0);
        integrator.setup(&mut source);
        let state = integrator.capture_state(&source, INPUT).unwrap();
        let before = state.to_json().unwrap();
        let error = integrator.restore_state(&state, &different, INPUT).unwrap_err();
        assert!(error.contains("molecular structure"));
        assert_eq!(integrator.capture_state(&source, INPUT).unwrap().to_json().unwrap(), before);
        integrator.restore_state(&state, &equivalent, INPUT).unwrap();
    }
}

/// Verlet integrator.
///
/// This integrator is time-reversible and symplectic (volume preserving).
pub struct Verlet {
    /// Timestep for the integrator
    timestep: f64,
    /// Previous positions
    prevpos: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
}

impl Verlet {
    /// Create a new integrator with a timestep of `timestep`.
    pub fn new(timestep: f64) -> Verlet {
        Verlet {
            timestep: timestep,
            prevpos: Vec::new(),
            forces: Vec::new(),
        }
    }
}

impl Integrator for Verlet {
    fn timestep_fs(&self) -> Option<f64> {
        Some(self.timestep)
    }
    fn setup(&mut self, system: &mut System) {
        self.prevpos = vec![Vector3D::zero(); system.size()];

        let dt = self.timestep;
        // Approximate the positions at t - ∆t
        for (position, velocity, prevpos) in
            soa_zip!(system.particles(), [position, velocity], &mut self.prevpos)
        {
            *prevpos = position - velocity * dt;
        }
    }

    fn integrate(&mut self, system: &mut System) {
        self.try_integrate(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_integrate(&mut self, system: &mut System) -> Result<(), SimulationError> {
        system.update_neighbor_list();
        system.try_forces_into(&mut self.forces)?;
        let dt = self.timestep;
        let dt2 = dt * dt;

        let (masses, positions, velocities) = system.phase_space_with_masses_mut();
        for ((((position, velocity), &mass), prevpos), force) in positions
            .iter_mut()
            .zip(velocities.iter_mut())
            .zip(masses.iter())
            .zip(&mut self.prevpos)
            .zip(&self.forces)
        {
            // Save positions at t
            let tmp = *position;
            // Update positions at t + ∆t
            // Avoid SIGFPE (division by zero) for zero mass particles
            if mass > 0.0 {
                *position = 2.0 * (*position) - (*prevpos) + dt2 / mass * force;
            } else {
                *position = 2.0 * (*position) - (*prevpos);
            }
            // Update velocities at t
            *velocity = ((*position) - (*prevpos)) / (2.0 * dt);
            // Update saved position
            *prevpos = tmp;
        }
        Ok(())
    }
}

/// Leap-frog integrator.
///
/// This integrator is time-reversible and symplectic (volume preserving).
pub struct LeapFrog {
    /// Timestep for the integrator
    timestep: f64,
    /// Storing the accelerations
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
}

impl LeapFrog {
    /// Create a new integrator with a timestep of `timestep`.
    pub fn new(timestep: f64) -> LeapFrog {
        LeapFrog {
            timestep: timestep,
            accelerations: Vec::new(),
            forces: Vec::new(),
        }
    }
}

impl Integrator for LeapFrog {
    fn timestep_fs(&self) -> Option<f64> {
        Some(self.timestep)
    }
    fn setup(&mut self, system: &mut System) {
        self.try_setup(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_setup(&mut self, system: &mut System) -> Result<(), SimulationError> {
        // Compute the initial accelerations so the first position update does
        // not use zero forces
        system.try_forces_into(&mut self.forces)?;
        self.accelerations = vec![Vector3D::zero(); system.size()];
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            }
        }
        Ok(())
    }

    fn integrate(&mut self, system: &mut System) {
        self.try_integrate(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_integrate(&mut self, system: &mut System) -> Result<(), SimulationError> {
        let dt = self.timestep;
        let dt2 = dt * dt;

        let (positions, velocities) = system.positions_and_velocities_mut();
        for ((position, velocity), acceleration) in
            positions.iter_mut().zip(velocities.iter()).zip(&self.accelerations)
        {
            *position += *velocity * dt + 0.5 * acceleration * dt2;
        }

        system.update_neighbor_list();
        system.try_forces_into(&mut self.forces)?;
        let (masses, _, velocities) = system.phase_space_with_masses_mut();
        for (((velocity, &mass), acceleration), force) in velocities
            .iter_mut()
            .zip(masses.iter())
            .zip(&mut self.accelerations)
            .zip(&self.forces)
        {
            // Avoid SIGFPE (division by zero) for zero mass particles
            if mass > 0.0 {
                let new_acceleration = force / mass;
                *velocity += 0.5 * ((*acceleration) + new_acceleration) * dt;
                *acceleration = new_acceleration;
            } else {
                *velocity += 0.5 * (*acceleration) * dt;
            }
        }
        Ok(())
    }
}

/// Default isothermal compressibility used by the Berendsen barostats. The
/// value (in gumol internal units) corresponds to water and comes from the
/// DL_POLY source code. It is only correct for water-like systems; use
/// [`BerendsenBarostat::with_compressibility`] /
/// [`AnisoBerendsenBarostat::with_compressibility`] for other materials.
const WATER_COMPRESSIBILITY: f64 = 7372.0;

/// Opt-in record of one barostat step's actual scaling and pressure time level.
///
/// Constraint impulse terms are diagnostics only and are not applied to the
/// pressure feedback. The isotropic scalar pressure is represented on the
/// diagonal of `feedback_tensor`; the anisotropic trace contains the stress
/// tensor used by its barostat. Physical validity and durable provenance must
/// be established separately.
#[derive(Clone, Debug)]
pub struct BarostatStepDiagnostic {
    /// Integration timestep in femtoseconds.
    pub timestep_fs: f64,
    /// Cell before this step's scale.
    pub previous_cell: UnitCell,
    /// Cell at the pressure evaluation and end of this step.
    pub current_cell: UnitCell,
    /// Scale applied to positions and cell in this step.
    pub applied_scale: Matrix3,
    /// Scale computed from this step's pressure for the following step.
    pub next_scale: Matrix3,
    /// Uncorrected scalar pressure on the diagonal, or uncorrected stress.
    pub feedback_tensor: Matrix3,
    /// Positions at the feedback evaluation, in Å.
    pub feedback_positions: Vec<Vector3D>,
    /// Half-step velocities at the feedback evaluation, in Å/fs.
    pub feedback_velocities: Vec<Vector3D>,
    /// Candidate constraint-impulse virials, if constraints are active.
    pub constraint_impulse: Option<ConstraintImpulseDiagnostic>,
}

impl BarostatStepDiagnostic {
    fn validate(self) -> Result<Self, String> {
        if !self.timestep_fs.is_finite()
            || self.timestep_fs <= 0.0
            || self.previous_cell.shape() != gumol_core::CellShape::Orthorhombic
            || self.current_cell.shape() != gumol_core::CellShape::Orthorhombic
            || self.feedback_positions.len() != self.feedback_velocities.len()
        {
            return Err("invalid barostat diagnostic timestep, cell or particle count".into());
        }
        for cell in [self.previous_cell, self.current_cell] {
            let lengths = cell.lengths();
            if (0..3).any(|i| !lengths[i].is_finite() || lengths[i] <= 0.0) {
                return Err("barostat diagnostic requires finite positive cell lengths".into());
            }
        }
        for tensor in [self.applied_scale, self.next_scale, self.feedback_tensor] {
            if (0..3).any(|i| (0..3).any(|j| !tensor[i][j].is_finite())) {
                return Err("barostat diagnostic contains a non-finite tensor".into());
            }
        }
        if self
            .feedback_positions
            .iter()
            .chain(&self.feedback_velocities)
            .any(|v| (0..3).any(|i| !v[i].is_finite()))
        {
            return Err("barostat diagnostic contains a non-finite particle state".into());
        }
        Ok(self)
    }
}

/// Berendsen barostat integrator based on velocity-Verlet.
///
/// This integrator is **neither** time-reversible nor symplectic.
pub struct BerendsenBarostat {
    /// Timestep for the integrator
    timestep: f64,
    /// Target pressure for the barostat
    pressure: f64,
    /// Barostat time scale, expressed in units of the timestep.
    tau: f64,
    /// Isothermal compressibility of the system (internal units).
    compressibility: f64,
    /// Storing the accelerations
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
    /// Storing the scaling factor
    eta: f64,
    /// Optional holonomic constraints. The default is none.
    constraints: StepConstraints,
    diagnostic_enabled: bool,
    last_diagnostic: Option<Result<BarostatStepDiagnostic, String>>,
}

impl BerendsenBarostat {
    /// Create a new Berendsen barostat with an integration timestep of
    /// `timestep`, and a target pressure of `pressure` and the barostat time
    /// scale `tau`. The isothermal compressibility defaults to the water value;
    /// use [`BerendsenBarostat::with_compressibility`] for other materials.
    pub fn new(timestep: f64, pressure: f64, tau: f64) -> BerendsenBarostat {
        BerendsenBarostat::with_compressibility(timestep, pressure, tau, WATER_COMPRESSIBILITY)
    }

    /// Create a new Berendsen barostat with an explicit isothermal
    /// `compressibility` (in gumol internal units) instead of the water default.
    pub fn with_compressibility(
        timestep: f64,
        pressure: f64,
        tau: f64,
        compressibility: f64,
    ) -> BerendsenBarostat {
        BerendsenBarostat {
            timestep: timestep,
            pressure: pressure,
            tau: tau,
            compressibility: compressibility,
            accelerations: Vec::new(),
            forces: Vec::new(),
            eta: 1.0,
            constraints: StepConstraints::none(),
            diagnostic_enabled: false,
            last_diagnostic: None,
        }
    }

    /// Constrain bonds selected by `policy` after the position scaling.
    ///
    /// [`BerendsenBarostat::new`] is unconstrained.
    /// The pressure currently omits constraint virial, so constrained
    /// pressure coupling is suitable only for diagnostics.
    pub fn with_constraint_policy(mut self, policy: ConstraintPolicy) -> BerendsenBarostat {
        self.constraints = StepConstraints::new(policy);
        if self.diagnostic_enabled {
            self.constraints.enable_scaled_impulse_diagnostic();
        }
        self.last_diagnostic = None;
        self
    }

    /// Record actual scaling, pressure time level and constraint impulses.
    /// This experimental diagnostic does not change pressure coupling.
    pub fn with_step_diagnostics(mut self) -> BerendsenBarostat {
        self.diagnostic_enabled = true;
        self.constraints.enable_scaled_impulse_diagnostic();
        self.last_diagnostic = None;
        self
    }

    /// Obtain the last completed step's diagnostic, or an error if its image,
    /// structure or impulse data were invalid. Force-field identity is not pinned.
    pub fn step_diagnostic(&self) -> Result<Option<BarostatStepDiagnostic>, String> {
        self.last_diagnostic
            .as_ref()
            .map_or(Ok(None), |result| result.clone().map(Some))
    }
}

impl Integrator for BerendsenBarostat {
    fn timestep_fs(&self) -> Option<f64> {
        Some(self.timestep)
    }
    fn constrained_degrees_of_freedom(&self, system: &System) -> usize {
        self.constraints.frozen_degrees(system)
    }
    fn setup(&mut self, system: &mut System) {
        self.try_setup(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_setup(&mut self, system: &mut System) -> Result<(), SimulationError> {
        self.last_diagnostic = None;
        self.constraints.reset_impulse_diagnostic();
        if self.constraints.requested() {
            log::warn!("Berendsen barostat pressure omits the constraint virial; constrained pressure coupling is diagnostic only");
        }
        self.constraints.prepare(system);
        system.try_forces_into(&mut self.forces)?;
        self.accelerations = vec![Vector3D::zero(); system.size()];
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            }
        }
        Ok(())
    }

    fn integrate(&mut self, system: &mut System) {
        self.try_integrate(system).unwrap_or_else(|error| panic!("{error}"));
    }

    #[allow(clippy::manual_assert)]
    fn try_integrate(&mut self, system: &mut System) -> Result<(), SimulationError> {
        let dt = self.timestep;
        self.last_diagnostic = None;
        let previous_cell = system.cell;
        let applied_scale = self.eta * Matrix3::one();
        self.constraints.save_positions(system);

        // Update velocities at t + ∆t/2 and positions at t + ∆t
        let (positions, velocities) = system.positions_and_velocities_mut();
        for ((position, velocity), acceleration) in
            positions.iter_mut().zip(velocities.iter_mut()).zip(&self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
            // Scale all positions
            *position *= self.eta;
            *position += *velocity * dt;
        }

        system.cell.scale_mut(self.eta * Matrix3::one());

        if let Some(maximum_cutoff) = system.maximum_cutoff() {
            if system.cell.lengths().iter().any(|&d| 0.5 * d <= maximum_cutoff) {
                return Err(SimulationError::Integration(
                    "Tried to decrease the cell size in Berendesen barostat \
                     but the new size is smaller than the interactions cut off \
                     radius. You can try to increase the cell size or the number \
                     of particles."
                        .into(),
                ));
            }
        }

        self.constraints.try_constrain_positions(system)?;
        self.constraints.correct_half_step_velocity(system, dt);
        system.update_neighbor_list();
        let feedback = system.pressure();
        let eta3 = 1.0 - self.compressibility / self.tau * (self.pressure - feedback);
        self.eta = f64::cbrt(eta3);
        let stage = self.diagnostic_enabled.then(|| {
            (
                system.particles().position.to_vec(),
                system.particles().velocity.to_vec(),
                system.cell,
            )
        });

        system.try_forces_into(&mut self.forces)?;
        // Update accelerations at t + ∆t and velocities at t + ∆t
        let (masses, _, velocities) = system.phase_space_with_masses_mut();
        for (((velocity, &mass), acceleration), force) in velocities
            .iter_mut()
            .zip(masses.iter())
            .zip(&mut self.accelerations)
            .zip(&self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            } else {
                *acceleration = Vector3D::zero();
            }
            *velocity += 0.5 * dt * *acceleration;
        }
        self.constraints.try_constrain_velocities(system)?;
        if let Some((feedback_positions, feedback_velocities, current_cell)) = stage {
            self.last_diagnostic =
                Some(self.constraints.impulse_diagnostic(dt).and_then(|constraint_impulse| {
                    BarostatStepDiagnostic {
                        timestep_fs: dt,
                        previous_cell,
                        current_cell,
                        applied_scale,
                        next_scale: self.eta * Matrix3::one(),
                        feedback_tensor: feedback * Matrix3::one(),
                        feedback_positions,
                        feedback_velocities,
                        constraint_impulse,
                    }
                    .validate()
                }));
        }
        Ok(())
    }
}

/// Anisotropic Berendsen barostat integrator based on velocity-Verlet.
///
/// This integrator is **neither** time-reversible nor symplectic.
pub struct AnisoBerendsenBarostat {
    /// Timestep for the integrator
    timestep: f64,
    /// Target stress matrix for the barostat
    stress: Matrix3,
    /// Barostat time scale, expressed in units of the timestep
    tau: f64,
    /// Isothermal compressibility of the system (internal units).
    compressibility: f64,
    /// Storing the accelerations
    accelerations: Vec<Vector3D>,
    /// Reusable buffer for force computations
    forces: Vec<Vector3D>,
    /// Storing the scaling factor
    eta: Matrix3,
    /// Optional holonomic constraints. The default is none.
    constraints: StepConstraints,
    diagnostic_enabled: bool,
    last_diagnostic: Option<Result<BarostatStepDiagnostic, String>>,
    /// How the target stress is applied to the cell. The default is fully
    /// anisotropic, including shear.
    coupling: BarostatCoupling,
    /// Opt-in diagnostic linear scaling with tau expressed in MD steps.
    reference_linear_scaling: bool,
}

/// How a Berendsen barostat turns the stress into a cell scaling.
///
/// [`BarostatCoupling::Anisotropic`] is the historical behavior. Lipid bilayers
/// use [`BarostatCoupling::SemiIsotropic`]: the lateral edges share one scale
/// factor and the normal edge has its own, with no shear. That is the coupling
/// in Dickson, Walker, and Gould, *J. Chem. Theory Comput.* **2022**, *18*,
/// 1726, DOI 10.1021/acs.jctc.1c01217.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BarostatCoupling {
    /// Scale each cell component from the full stress tensor, including shear.
    Anisotropic,
    /// Couple x and y to the mean lateral pressure and z to the normal pressure.
    SemiIsotropic,
}

impl AnisoBerendsenBarostat {
    /// Create a new anisotropic Berendsen barostat with an integration timestep
    /// of `timestep`, and a target stress matrix of `stress` and the barostat
    /// time scale `tau`. The isothermal compressibility defaults to the water
    /// value; use [`AnisoBerendsenBarostat::with_compressibility`] for other
    /// materials.
    pub fn new(timestep: f64, stress: Matrix3, tau: f64) -> AnisoBerendsenBarostat {
        AnisoBerendsenBarostat::with_compressibility(timestep, stress, tau, WATER_COMPRESSIBILITY)
    }

    /// Create a new anisotropic Berendsen barostat with an explicit isothermal
    /// `compressibility` (in gumol internal units) instead of the water default.
    pub fn with_compressibility(
        timestep: f64,
        stress: Matrix3,
        tau: f64,
        compressibility: f64,
    ) -> AnisoBerendsenBarostat {
        AnisoBerendsenBarostat {
            timestep: timestep,
            stress: stress,
            tau: tau,
            compressibility: compressibility,
            accelerations: Vec::new(),
            forces: Vec::new(),
            eta: Matrix3::one(),
            constraints: StepConstraints::none(),
            diagnostic_enabled: false,
            last_diagnostic: None,
            coupling: BarostatCoupling::Anisotropic,
            reference_linear_scaling: false,
        }
    }

    /// Constrain bonds selected by `policy` after the position scaling.
    ///
    /// [`AnisoBerendsenBarostat::new`] is unconstrained.
    /// The stress currently omits constraint virial, so constrained pressure
    /// coupling is suitable only for diagnostics.
    pub fn with_constraint_policy(mut self, policy: ConstraintPolicy) -> AnisoBerendsenBarostat {
        self.constraints = StepConstraints::new(policy);
        if self.diagnostic_enabled {
            self.constraints.enable_scaled_impulse_diagnostic();
        }
        self.last_diagnostic = None;
        self
    }

    /// Record actual scaling, stress time level and constraint impulses.
    /// This experimental diagnostic does not change pressure coupling.
    pub fn with_step_diagnostics(mut self) -> AnisoBerendsenBarostat {
        self.diagnostic_enabled = true;
        self.constraints.enable_scaled_impulse_diagnostic();
        self.last_diagnostic = None;
        self
    }

    /// Obtain the last completed step's diagnostic, or an error if its image,
    /// structure or impulse data were invalid. Force-field identity is not pinned.
    pub fn step_diagnostic(&self) -> Result<Option<BarostatStepDiagnostic>, String> {
        self.last_diagnostic
            .as_ref()
            .map_or(Ok(None), |result| result.clone().map(Some))
    }

    /// Create a new anisotropic Berendsen barostat with an integration timestep
    /// of `timestep`, using an hydrostatic stress matrix corresponding to the
    /// pressure `pressure` and the barostat time scale `tau`.
    pub fn hydrostatic(timestep: f64, pressure: f64, tau: f64) -> AnisoBerendsenBarostat {
        AnisoBerendsenBarostat::new(timestep, pressure * Matrix3::one(), tau)
    }

    /// Create a new anisotropic Berendsen barostat with an explicit isothermal
    /// `compressibility` (in gumol internal units) and a hydrostatic stress
    /// matrix corresponding to `pressure`.
    pub fn hydrostatic_with_compressibility(
        timestep: f64,
        pressure: f64,
        tau: f64,
        compressibility: f64,
    ) -> AnisoBerendsenBarostat {
        AnisoBerendsenBarostat::with_compressibility(
            timestep,
            pressure * Matrix3::one(),
            tau,
            compressibility,
        )
    }

    /// Semi-isotropic coupling at hydrostatic `pressure`.
    ///
    /// x and y share one scale factor. z is independent. Off-diagonal scales
    /// stay zero, so an orthorhombic cell does not shear. This is the lipid
    /// coupling. [`AnisoBerendsenBarostat::new`] stays fully anisotropic.
    pub fn semi_isotropic(timestep: f64, pressure: f64, tau: f64) -> AnisoBerendsenBarostat {
        AnisoBerendsenBarostat::semi_isotropic_with_compressibility(
            timestep,
            pressure,
            tau,
            WATER_COMPRESSIBILITY,
        )
    }

    /// Select experimental linear semi-isotropic scaling with `tau` in MD
    /// steps. This does not correct constraint virials or validate the
    /// barostat's pressure time level; it is intended for reference checks.
    ///
    /// Panics unless semi-isotropic coupling was selected first and `tau` is
    /// finite and positive.
    pub fn with_reference_linear_scaling(mut self) -> AnisoBerendsenBarostat {
        assert_eq!(
            self.coupling,
            BarostatCoupling::SemiIsotropic,
            "reference-linear scaling requires semi-isotropic coupling"
        );
        assert!(
            self.tau.is_finite() && self.tau > 0.0,
            "reference-linear scaling requires a positive finite tau"
        );
        self.reference_linear_scaling = true;
        self
    }

    /// Semi-isotropic coupling with an explicit isothermal `compressibility`.
    pub fn semi_isotropic_with_compressibility(
        timestep: f64,
        pressure: f64,
        tau: f64,
        compressibility: f64,
    ) -> AnisoBerendsenBarostat {
        let mut barostat = AnisoBerendsenBarostat::hydrostatic_with_compressibility(
            timestep,
            pressure,
            tau,
            compressibility,
        );
        barostat.coupling = BarostatCoupling::SemiIsotropic;
        barostat
    }

    /// The cell coupling selected for this barostat.
    pub fn coupling(&self) -> BarostatCoupling {
        self.coupling
    }
}

impl Integrator for AnisoBerendsenBarostat {
    fn timestep_fs(&self) -> Option<f64> {
        Some(self.timestep)
    }
    fn constrained_degrees_of_freedom(&self, system: &System) -> usize {
        self.constraints.frozen_degrees(system)
    }
    fn setup(&mut self, system: &mut System) {
        self.try_setup(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_setup(&mut self, system: &mut System) -> Result<(), SimulationError> {
        self.last_diagnostic = None;
        self.constraints.reset_impulse_diagnostic();
        if self.reference_linear_scaling {
            log::warn!("reference-linear semi-isotropic scaling is experimental; pressure time levels and constrained pressure are not validated");
        }
        if self.constraints.requested() {
            log::warn!("anisotropic Berendsen barostat stress omits the constraint virial; constrained pressure coupling is diagnostic only");
        }
        if self.coupling == BarostatCoupling::SemiIsotropic
            && system.cell.shape() != gumol_core::CellShape::Orthorhombic
        {
            return Err(SimulationError::Validation(
                "semi-isotropic Berendsen coupling requires an orthorhombic cell".into(),
            ));
        }
        self.constraints.prepare(system);
        system.try_forces_into(&mut self.forces)?;
        self.accelerations = vec![Vector3D::zero(); system.size()];
        for (&mass, acceleration, force) in
            soa_zip!(system.particles(), [mass], &mut self.accelerations, &self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            }
        }
        Ok(())
    }

    fn integrate(&mut self, system: &mut System) {
        self.try_integrate(system).unwrap_or_else(|error| panic!("{error}"));
    }

    #[allow(clippy::manual_assert)]
    fn try_integrate(&mut self, system: &mut System) -> Result<(), SimulationError> {
        let dt = self.timestep;
        self.last_diagnostic = None;
        let previous_cell = system.cell;
        let applied_scale = self.eta;
        self.constraints.save_positions(system);

        // Update velocities at t + ∆t/2 and positions at t + ∆t
        let (positions, velocities) = system.positions_and_velocities_mut();
        for ((position, velocity), acceleration) in
            positions.iter_mut().zip(velocities.iter_mut()).zip(&self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
            // Scale all positions
            *position = self.eta * (*position);
            *position += *velocity * dt;
        }

        system.cell.scale_mut(self.eta);

        if let Some(maximum_cutoff) = system.maximum_cutoff() {
            if system.cell.lengths().iter().any(|&d| 0.5 * d <= maximum_cutoff) {
                return Err(SimulationError::Integration(
                    "Tried to decrease the cell size in anisotropic Berendesen \
                     barostat but the new size is smaller than the interactions \
                     cut off radius. You can try to increase the cell size or \
                     the number of particles."
                        .into(),
                ));
            }
        }

        self.constraints.try_constrain_positions(system)?;
        self.constraints.correct_half_step_velocity(system, dt);
        system.update_neighbor_list();
        let factor = if self.reference_linear_scaling {
            self.compressibility / (3.0 * self.tau)
        } else {
            self.timestep * self.compressibility / self.tau
        };
        let feedback = system.stress();
        self.eta = berendsen_scaling(self.stress, feedback, factor, self.coupling);
        let stage = self.diagnostic_enabled.then(|| {
            (
                system.particles().position.to_vec(),
                system.particles().velocity.to_vec(),
                system.cell,
            )
        });

        system.try_forces_into(&mut self.forces)?;
        // Update accelerations at t + ∆t and velocities at t + ∆t
        let (masses, _, velocities) = system.phase_space_with_masses_mut();
        for (((velocity, &mass), acceleration), force) in velocities
            .iter_mut()
            .zip(masses.iter())
            .zip(&mut self.accelerations)
            .zip(&self.forces)
        {
            if mass > 0.0 {
                *acceleration = force / mass;
            } else {
                *acceleration = Vector3D::zero();
            }
            *velocity += 0.5 * dt * *acceleration;
        }
        self.constraints.try_constrain_velocities(system)?;
        if let Some((feedback_positions, feedback_velocities, current_cell)) = stage {
            self.last_diagnostic =
                Some(self.constraints.impulse_diagnostic(dt).and_then(|constraint_impulse| {
                    BarostatStepDiagnostic {
                        timestep_fs: dt,
                        previous_cell,
                        current_cell,
                        applied_scale,
                        next_scale: self.eta,
                        feedback_tensor: feedback,
                        feedback_positions,
                        feedback_velocities,
                        constraint_impulse,
                    }
                    .validate()
                }));
        }
        Ok(())
    }
}

fn berendsen_scaling(
    target: Matrix3,
    stress: Matrix3,
    factor: f64,
    coupling: BarostatCoupling,
) -> Matrix3 {
    match coupling {
        BarostatCoupling::Anisotropic => Matrix3::one() - factor * (target - stress),
        BarostatCoupling::SemiIsotropic => {
            let lateral_target = 0.5 * (target[0][0] + target[1][1]);
            let lateral = 0.5 * (stress[0][0] + stress[1][1]);
            let lateral_scale = 1.0 - factor * (lateral_target - lateral);
            let normal_scale = 1.0 - factor * (target[2][2] - stress[2][2]);
            Matrix3::new([
                [lateral_scale, 0.0, 0.0],
                [0.0, lateral_scale, 0.0],
                [0.0, 0.0, normal_scale],
            ])
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use gumol_core::energy::{LennardJones, PairInteraction};
    use gumol_core::{Molecule, Particle, UnitCell};

    fn two_atom_system() -> System {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let mut p1 = Particle::new("Ar");
        p1.mass = 39.948;
        p1.position = Vector3D::new(5.0, 5.0, 5.0);
        let mut p2 = Particle::new("Ar");
        p2.mass = 39.948;
        p2.position = Vector3D::new(8.5, 5.0, 5.0);
        system.add_molecule(Molecule::new(p1));
        system.add_molecule(Molecule::new(p2));
        system.set_pair_potential(
            ("Ar", "Ar"),
            PairInteraction::new(
                Box::new(LennardJones {
                    sigma: 3.4,
                    epsilon: 1.0,
                }),
                8.0,
            ),
        );
        system
    }

    #[test]
    fn berendsen_barostat_setup_computes_initial_accelerations() {
        let mut system = two_atom_system();
        let mut barostat = BerendsenBarostat::new(1.0, 0.0, 1000.0);
        barostat.setup(&mut system);
        assert_eq!(barostat.accelerations.len(), 2);
        assert!(barostat.accelerations[0].norm() > 0.0);
        assert_relative_eq!(
            barostat.accelerations[0].norm(),
            barostat.accelerations[1].norm(),
            epsilon = 1e-12
        );
    }

    #[test]
    fn aniso_berendsen_barostat_setup_computes_initial_accelerations() {
        let mut system = two_atom_system();
        let mut barostat = AnisoBerendsenBarostat::hydrostatic(1.0, 0.0, 1000.0);
        barostat.setup(&mut system);
        assert_eq!(barostat.accelerations.len(), 2);
        assert!(barostat.accelerations[0].norm() > 0.0);
    }

    #[test]
    fn berendsen_barostat_scales_positions_and_cell_consistently() {
        // Zero-interaction system with zero velocities so only barostat scaling acts
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let mut p = Particle::new("Ar");
        p.mass = 39.948;
        p.position = Vector3D::new(4.0, 10.0, 16.0);
        system.add_molecule(Molecule::new(p));

        let frac_before = system.particles().position[0] / system.cell.a();
        let mut barostat = BerendsenBarostat::with_compressibility(1.0, 1e-4, 100.0, 500.0);
        barostat.setup(&mut system);
        // Step 1 computes eta from target pressure; step 2 applies eta to positions & cell
        barostat.integrate(&mut system);
        barostat.integrate(&mut system);

        let frac_after = system.particles().position[0] / system.cell.a();
        assert_relative_eq!(frac_before[0], frac_after[0], epsilon = 1e-12);
        assert_relative_eq!(frac_before[1], frac_after[1], epsilon = 1e-12);
        assert_relative_eq!(frac_before[2], frac_after[2], epsilon = 1e-12);
    }

    fn repulsive_pair() -> System {
        let mut system = System::with_cell(UnitCell::ortho(40.0, 40.0, 50.0));
        let mut first = Particle::new("Ar");
        first.mass = 39.948;
        first.position = Vector3D::new(15.0, 20.0, 25.0);
        let mut second = Particle::new("Ar");
        second.mass = 39.948;
        second.position = Vector3D::new(17.0, 20.0, 25.0);
        system.add_molecule(Molecule::new(first));
        system.add_molecule(Molecule::new(second));
        system.set_pair_potential(
            ("Ar", "Ar"),
            PairInteraction::new(
                Box::new(LennardJones {
                    sigma: 3.4,
                    epsilon: 1.0,
                }),
                8.0,
            ),
        );
        system
    }

    #[test]
    fn semi_isotropic_coupling_scales_x_and_y_together() {
        let mut system = repulsive_pair();
        let mut barostat =
            AnisoBerendsenBarostat::semi_isotropic_with_compressibility(1.0, 0.0, 100.0, 1.0);
        assert_eq!(barostat.coupling(), BarostatCoupling::SemiIsotropic);
        barostat.setup(&mut system);
        barostat.integrate(&mut system);
        let before = system.cell.lengths();
        let stress = system.stress();
        let factor = 1.0 / 100.0;
        let lateral = 0.5 * (stress[0][0] + stress[1][1]);
        let lateral_scale = 1.0 - factor * (0.0 - lateral);
        let normal_scale = 1.0 - factor * (0.0 - stress[2][2]);
        assert!((lateral_scale - normal_scale).abs() > 1e-8);
        barostat.integrate(&mut system);
        let after = system.cell.lengths();
        assert_relative_eq!(after[0] / before[0], lateral_scale, epsilon = 1e-12);
        assert_relative_eq!(after[1] / before[1], lateral_scale, epsilon = 1e-12);
        assert_relative_eq!(after[2] / before[2], normal_scale, epsilon = 1e-12);
        let matrix = system.cell.matrix();
        assert_eq!(matrix[0][1], 0.0);
        assert_eq!(matrix[0][2], 0.0);
        assert_eq!(matrix[1][2], 0.0);
    }

    #[test]
    fn reference_linear_first_scale_matches_force_free_gromacs_reference() {
        for (dt, tau, reference) in [
            (1.0, 1000.0, 0.999_666_666_666_75),
            (2.0, 500.0, 0.999_333_333_333_25),
        ] {
            let mut system = System::with_cell(UnitCell::cubic(40.0));
            let mut atom = Particle::new("Ar");
            atom.mass = 39.948;
            atom.position = Vector3D::new(10.0, 10.0, 10.0);
            system.add_molecule(Molecule::new(atom));
            let pressure = gumol_core::units::from_str("100 bar").unwrap();
            let compressibility = gumol_core::units::from_str("0.01 bar^-1").unwrap();
            let mut barostat = AnisoBerendsenBarostat::semi_isotropic_with_compressibility(
                dt,
                pressure,
                tau,
                compressibility,
            )
            .with_reference_linear_scaling();
            barostat.setup(&mut system);
            barostat.integrate(&mut system);
            assert_relative_eq!(system.cell.a(), 40.0, epsilon = 1e-12);
            barostat.integrate(&mut system);
            for length in system.cell.lengths().iter() {
                assert!((length / 40.0 - reference).abs() <= 2e-5);
            }
        }
    }

    #[test]
    fn legacy_semi_isotropic_scale_is_preserved_at_two_fs() {
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        let mut atom = Particle::new("Ar");
        atom.mass = 39.948;
        atom.position = Vector3D::new(10.0, 10.0, 10.0);
        system.add_molecule(Molecule::new(atom));
        let pressure = gumol_core::units::from_str("100 bar").unwrap();
        let compressibility = gumol_core::units::from_str("0.01 bar^-1").unwrap();
        let mut barostat = AnisoBerendsenBarostat::semi_isotropic_with_compressibility(
            2.0,
            pressure,
            500.0,
            compressibility,
        );
        barostat.setup(&mut system);
        barostat.integrate(&mut system);
        barostat.integrate(&mut system);
        for length in system.cell.lengths().iter() {
            assert_relative_eq!(length / 40.0, 0.996, epsilon = 1e-12);
        }
    }

    #[test]
    #[should_panic(expected = "orthorhombic")]
    fn semi_isotropic_coupling_rejects_a_triclinic_cell() {
        let mut system = System::with_cell(UnitCell::triclinic(30.0, 30.0, 30.0, 80.0, 90.0, 90.0));
        system.add_molecule(Molecule::new(Particle::new("Ar")));
        let mut barostat = AnisoBerendsenBarostat::semi_isotropic(1.0, 0.0, 100.0);
        barostat.setup(&mut system);
    }
}
