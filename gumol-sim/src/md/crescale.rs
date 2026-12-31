// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Stochastic Cell Rescaling (C-rescale) barostat (Bernetti & Bussi,
//! *J. Chem. Phys.* **2020**, *153*, 114107).
//!
//! Unlike the Berendsen barostat, C-rescale adds the exact Wiener noise term
//! needed to sample the canonical isothermal-isobaric (NPT) volume distribution
//! and includes the full step-averaged constraint impulse virial when hydrogen-
//! bond / three-site water constraints are active.

use rand::{Rng, SeedableRng};
use rand_xorshift::XorShiftRng;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use gumol_core::consts::K_BOLTZMANN;
use gumol_core::{CellShape, Matrix3, System, Vector3D};

use super::constraints::{ConstraintMonitor, ConstraintPolicy, StepConstraints};
use super::integrators::Integrator;
use crate::recovery::OrthorhombicPhaseSpace;
use crate::SimulationError;

/// Default isothermal compressibility for liquid water (~4.5e-5 bar^-1 in Gumol internal units).
const WATER_COMPRESSIBILITY: f64 = 7372.0;

/// Maximum per-step logarithmic box-length strain (`exp(±0.05) ≈ ±5.1%`) to prevent
/// runaway box collapse during stiff initial equilibration.
const MAX_LOG_STRAIN_PER_STEP: f64 = 0.05;

/// Coupling geometry for [`CRescaleBarostat`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum CRescaleCoupling {
    /// Isotropic volume rescaling (`a`, `b`, `c` share one scale factor).
    Isotropic,
    /// Semi-isotropic coupling (`a` and `b` share lateral scale, `c` scales independently).
    SemiIsotropic,
}

/// Completed-step state for [`CRescaleBarostat`], supporting exact checkpoint resume.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CRescaleState {
    version: u8,
    phase_sha256: String,
    structure_sha256: String,
    targets_sha256: Option<String>,
    timestep_bits: String,
    pressure_bits: String,
    temperature_bits: String,
    tau_bits: String,
    compressibility_bits: String,
    coupling: CRescaleCoupling,
    next_scale_bits: [String; 3],
    rng: XorShiftRng,
    acceleration_bits: Vec<[String; 3]>,
}

fn bits(value: f64) -> String {
    format!("{:016x}", value.to_bits())
}

fn parse_bits(hex: &str) -> Result<f64, String> {
    if hex.len() != 16 {
        return Err("invalid saved float hex length".into());
    }
    let raw = u64::from_str_radix(hex, 16).map_err(|_| "invalid saved float hex")?;
    let val = f64::from_bits(raw);
    if !val.is_finite() {
        return Err("saved float is non-finite".into());
    }
    Ok(val)
}

fn valid_sha256(digest: &str) -> bool {
    digest.len() == 64 && digest.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

fn targets_digest(system: &System) -> Result<String, String> {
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

fn orthorhombic_phase_sha256(
    system: &System,
    input_sha256: &str,
    bundle_sha256: &str,
) -> Result<String, String> {
    let phase = OrthorhombicPhaseSpace::capture(system, input_sha256, bundle_sha256)?.to_json()?;
    Ok(format!("{:x}", Sha256::digest(phase.as_bytes())))
}

impl CRescaleState {
    /// Validate internal state consistency without mutating any simulation object.
    pub fn validate(&self) -> Result<(), String> {
        if self.version != 1
            || !valid_sha256(&self.phase_sha256)
            || !valid_sha256(&self.structure_sha256)
            || self.targets_sha256.as_deref().is_some_and(|d| !valid_sha256(d))
            || parse_bits(&self.timestep_bits)? <= 0.0
            || parse_bits(&self.temperature_bits)? <= 0.0
            || parse_bits(&self.tau_bits)? <= 0.0
            || parse_bits(&self.compressibility_bits)? <= 0.0
            || self.acceleration_bits.is_empty()
        {
            return Err("invalid C-rescale barostat state".into());
        }
        let _ = parse_bits(&self.pressure_bits)?;
        for s in &self.next_scale_bits {
            if parse_bits(s)? <= 0.0 {
                return Err("non-positive C-rescale scaling factor".into());
            }
        }
        for row in &self.acceleration_bits {
            for elem in row {
                let _ = parse_bits(elem)?;
            }
        }
        Ok(())
    }
}

/// Canonical Stochastic Cell Rescaling (C-rescale) barostat coupled to
/// velocity-Verlet with optional hydrogen-bond/water SETTLE+SHAKE+RATTLE
/// constraints and exact step-averaged constraint virial feedback.
pub struct CRescaleBarostat {
    timestep: f64,
    pressure: f64,
    temperature: f64,
    tau: f64,
    compressibility: f64,
    coupling: CRescaleCoupling,
    accelerations: Vec<Vector3D>,
    forces: Vec<Vector3D>,
    /// Next step's diagonal cell scaling `[alpha_x, alpha_y, alpha_z]`.
    next_scale: [f64; 3],
    rng: XorShiftRng,
    constraints: StepConstraints,
    /// Last full-step constrained stress tensor (`sigma_atomic + W_constraint / V`).
    last_stress: Option<Matrix3>,
    /// Last step-averaged constraint virial tensor (zero if unconstrained).
    last_constraint_virial: Matrix3,
}

impl CRescaleBarostat {
    /// Create an isotropic C-rescale barostat with default water compressibility.
    ///
    /// - `timestep`: MD integration timestep in femtoseconds.
    /// - `pressure`: target pressure in internal units.
    /// - `temperature`: target temperature in Kelvin (sets Wiener noise amplitude).
    /// - `tau`: barostat coupling time in units of `timestep` (number of steps).
    pub fn isotropic(timestep: f64, pressure: f64, temperature: f64, tau: f64) -> Self {
        Self::new(
            timestep,
            pressure,
            temperature,
            tau,
            WATER_COMPRESSIBILITY,
            CRescaleCoupling::Isotropic,
        )
    }

    /// Create a semi-isotropic (membrane XY / Z) C-rescale barostat with default water compressibility.
    pub fn semi_isotropic(timestep: f64, pressure: f64, temperature: f64, tau: f64) -> Self {
        Self::new(
            timestep,
            pressure,
            temperature,
            tau,
            WATER_COMPRESSIBILITY,
            CRescaleCoupling::SemiIsotropic,
        )
    }

    /// Create a C-rescale barostat with explicit compressibility and coupling mode.
    pub fn new(
        timestep: f64,
        pressure: f64,
        temperature: f64,
        tau: f64,
        compressibility: f64,
        coupling: CRescaleCoupling,
    ) -> Self {
        assert!(timestep.is_finite() && timestep > 0.0, "C-rescale timestep must be positive");
        assert!(pressure.is_finite(), "C-rescale target pressure must be finite");
        assert!(
            temperature.is_finite() && temperature > 0.0,
            "C-rescale target temperature must be positive"
        );
        assert!(tau.is_finite() && tau > 0.0, "C-rescale tau must be positive");
        assert!(
            compressibility.is_finite() && compressibility > 0.0,
            "C-rescale compressibility must be positive"
        );
        Self {
            timestep,
            pressure,
            temperature,
            tau,
            compressibility,
            coupling,
            accelerations: Vec::new(),
            forces: Vec::new(),
            next_scale: [1.0, 1.0, 1.0],
            rng: XorShiftRng::seed_from_u64(0x5eed_c4e5_cafe_1234),
            constraints: StepConstraints::none(),
            last_stress: None,
            last_constraint_virial: Matrix3::zero(),
        }
    }

    /// Set a deterministic PRNG seed for the stochastic cell-rescaling noise.
    pub fn with_seed(mut self, seed: u64) -> Self {
        self.rng = XorShiftRng::seed_from_u64(seed);
        self
    }

    /// Configure holonomic constraints (default: `ConstraintPolicy::None`).
    pub fn with_constraint_policy(mut self, policy: ConstraintPolicy) -> Self {
        self.constraints = StepConstraints::new(policy);
        if policy == ConstraintPolicy::HydrogenBonds {
            self.constraints.enable_scaled_impulse_diagnostic();
        }
        self
    }

    /// Return the configured coupling mode.
    pub fn coupling(&self) -> CRescaleCoupling {
        self.coupling
    }

    /// Return the last step's full constrained stress tensor (atomic + constraint virial / V).
    pub fn last_constrained_stress(&self) -> Option<Matrix3> {
        self.last_stress
    }

    /// Return the last step's scalar constrained pressure (`Tr(sigma_total) / 3`).
    pub fn last_constrained_pressure(&self) -> Option<f64> {
        self.last_stress.map(|s| s.trace() / 3.0)
    }

    /// Return the last step-averaged constraint virial tensor (zero when unconstrained).
    pub fn last_constraint_virial(&self) -> Matrix3 {
        self.last_constraint_virial
    }

    /// Draw one standard normal variate via Box-Muller using `self.rng`.
    fn sample_standard_normal(&mut self) -> f64 {
        let u1: f64 = loop {
            let v: f64 = self.rng.gen();
            if v > 1e-15 {
                break v;
            }
        };
        let u2: f64 = self.rng.gen();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }

    /// Scale the orthorhombic cell and shift bond-graph unwrapped whole-molecule
    /// COM positions and velocities rigidly so intramolecular bond lengths and
    /// radial velocities stay invariant even for molecules straddling PBC.
    fn apply_molecular_cell_scale(
        system: &mut System,
        scale: [f64; 3],
    ) -> Result<(), SimulationError> {
        if scale == [1.0, 1.0, 1.0] {
            return Ok(());
        }
        let cell = system.cell;
        let lengths = cell.lengths();
        let new_lengths = [
            lengths[0] * scale[0],
            lengths[1] * scale[1],
            lengths[2] * scale[2],
        ];
        if new_lengths.iter().any(|&d| !d.is_finite() || d <= 0.0) {
            return Err(SimulationError::Integration(
                "C-rescale barostat produced non-positive or non-finite cell lengths".into(),
            ));
        }
        if let Some(maximum_cutoff) = system.maximum_cutoff() {
            if new_lengths.iter().any(|&d| 0.5 * d <= maximum_cutoff) {
                return Err(SimulationError::Integration(
                    "C-rescale barostat shrank the cell below twice the maximum interaction cutoff"
                        .into(),
                ));
            }
        }

        // Snapshot molecule ranges and covalent bond adjacency before mutating coordinates.
        let mol_topology: Vec<(usize, usize, Vec<Vec<usize>>)> = system
            .molecules()
            .map(|m| {
                let start = m.indexes().start;
                let end = m.indexes().end;
                let len = end.saturating_sub(start);
                let mut adj = vec![Vec::new(); len];
                for bond in m.bonds() {
                    let i = bond.i();
                    let j = bond.j();
                    if i >= start && i < end && j >= start && j < end {
                        adj[i - start].push(j - start);
                        adj[j - start].push(i - start);
                    }
                }
                (start, end, adj)
            })
            .collect();

        let (masses, positions, velocities) = system.phase_space_with_masses_mut();
        let mut whole = Vec::new();
        let mut visited = Vec::new();
        let mut queue = std::collections::VecDeque::new();

        for (start, end, adj) in mol_topology {
            let len = end.saturating_sub(start);
            if len == 0 {
                continue;
            }
            // BFS bond-graph unwrapping keeps both PBC-straddling small molecules
            // and macromolecules wider than L/2 intact across periodic boundaries.
            whole.clear();
            whole.resize(len, Vector3D::zero());
            visited.clear();
            visited.resize(len, false);
            queue.clear();

            whole[0] = positions[start];
            visited[0] = true;
            queue.push_back(0);
            while let Some(u) = queue.pop_front() {
                let raw_u = positions[start + u];
                for &v in &adj[u] {
                    if !visited[v] {
                        let mut delta = positions[start + v] - raw_u;
                        cell.vector_image(&mut delta);
                        whole[v] = whole[u] + delta;
                        visited[v] = true;
                        queue.push_back(v);
                    }
                }
            }
            // Fallback for any disconnected non-bonded atoms inside a molecule group.
            for local in 0..len {
                if !visited[local] {
                    let mut delta = positions[start + local] - positions[start];
                    cell.vector_image(&mut delta);
                    whole[local] = whole[0] + delta;
                }
            }

            let mut total_mass = 0.0;
            let mut com_sum = Vector3D::zero();
            let mut v_com = Vector3D::zero();
            for local in 0..len {
                let idx = start + local;
                let m = masses[idx];
                total_mass += m;
                com_sum += m * whole[local];
                v_com += m * velocities[idx];
            }
            let (com, com_vel) = if total_mass > 0.0 {
                (com_sum / total_mass, v_com / total_mass)
            } else {
                let n = len as f64;
                let avg_pos = whole.iter().copied().fold(Vector3D::zero(), |a, b| a + b) / n;
                let avg_v =
                    (start..end).map(|idx| velocities[idx]).fold(Vector3D::zero(), |a, b| a + b)
                        / n;
                (avg_pos, avg_v)
            };
            let pos_shift = Vector3D::new(
                (scale[0] - 1.0) * com[0],
                (scale[1] - 1.0) * com[1],
                (scale[2] - 1.0) * com[2],
            );
            let vel_shift = Vector3D::new(
                (1.0 / scale[0] - 1.0) * com_vel[0],
                (1.0 / scale[1] - 1.0) * com_vel[1],
                (1.0 / scale[2] - 1.0) * com_vel[2],
            );
            // Write unwrapped shifted positions so PBC-straddling bonds stay exact after box resize.
            for local in 0..len {
                let idx = start + local;
                positions[idx] = whole[local] + pos_shift;
                velocities[idx] += vel_shift;
            }
        }

        let scale_matrix = Matrix3::new([
            [scale[0], 0.0, 0.0],
            [0.0, scale[1], 0.0],
            [0.0, 0.0, scale[2]],
        ]);
        system.cell.scale_mut(scale_matrix);
        Ok(())
    }

    /// Compute the next step's Bernetti-Bussi (2020) stochastic scaling factors from the
    /// completed full-step stress tensor and current volume.
    fn compute_next_scale(
        &mut self,
        stress: Matrix3,
        volume: f64,
    ) -> Result<[f64; 3], SimulationError> {
        if !volume.is_finite() || volume <= 0.0 {
            return Err(SimulationError::Integration(
                "C-rescale requires a finite positive cell volume".into(),
            ));
        }
        // In Gumol, tau is expressed in units of timestep, so dt / tau_phys = 1.0 / self.tau.
        let dt_over_tau = 1.0 / self.tau;
        let kbt = K_BOLTZMANN * self.temperature;
        let scale = match self.coupling {
            CRescaleCoupling::Isotropic => {
                let p_inst = stress.trace() / 3.0;
                let xi = self.sample_standard_normal();
                let drift = -self.compressibility * dt_over_tau * (self.pressure - p_inst);
                let noise = (2.0 * kbt * self.compressibility * dt_over_tau / volume).sqrt() * xi;
                let eps = ((drift + noise) / 3.0)
                    .clamp(-MAX_LOG_STRAIN_PER_STEP, MAX_LOG_STRAIN_PER_STEP);
                let alpha = eps.exp();
                [alpha, alpha, alpha]
            }
            CRescaleCoupling::SemiIsotropic => {
                let p_xy = 0.5 * (stress[0][0] + stress[1][1]);
                let p_z = stress[2][2];
                let xi_xy = self.sample_standard_normal();
                let xi_z = self.sample_standard_normal();
                let drift_a =
                    -(2.0 / 3.0) * self.compressibility * dt_over_tau * (self.pressure - p_xy);
                let noise_a = ((4.0 / 3.0) * kbt * self.compressibility * dt_over_tau / volume)
                    .sqrt()
                    * xi_xy;
                let eps_xy = (0.5 * (drift_a + noise_a))
                    .clamp(-MAX_LOG_STRAIN_PER_STEP, MAX_LOG_STRAIN_PER_STEP);
                let drift_z =
                    -(1.0 / 3.0) * self.compressibility * dt_over_tau * (self.pressure - p_z);
                let noise_z =
                    ((2.0 / 3.0) * kbt * self.compressibility * dt_over_tau / volume).sqrt() * xi_z;
                let eps_z =
                    (drift_z + noise_z).clamp(-MAX_LOG_STRAIN_PER_STEP, MAX_LOG_STRAIN_PER_STEP);
                let alpha_xy = eps_xy.exp();
                let alpha_z = eps_z.exp();
                [alpha_xy, alpha_xy, alpha_z]
            }
        };
        if scale.iter().any(|&a| !a.is_finite() || a <= 0.0) {
            return Err(SimulationError::Integration(
                "C-rescale produced a non-finite or non-positive cell scaling factor".into(),
            ));
        }
        Ok(scale)
    }

    /// Capture completed-step state for byte-exact CLI checkpointing.
    pub fn capture_state(
        &self,
        system: &System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<CRescaleState, String> {
        if self.accelerations.len() != system.size() || system.size() == 0 {
            return Err("C-rescale state requires completed setup accelerations".into());
        }
        if system.cell.shape() != CellShape::Orthorhombic {
            return Err("C-rescale checkpointing requires an orthorhombic cell".into());
        }
        let targets_sha256 = if self.constraints.requested() {
            Some(targets_digest(system)?)
        } else {
            None
        };
        let state = CRescaleState {
            version: 1,
            phase_sha256: orthorhombic_phase_sha256(system, input_sha256, bundle_sha256)?,
            structure_sha256: crate::recovery::structural_fingerprint(system)?,
            targets_sha256,
            timestep_bits: bits(self.timestep),
            pressure_bits: bits(self.pressure),
            temperature_bits: bits(self.temperature),
            tau_bits: bits(self.tau),
            compressibility_bits: bits(self.compressibility),
            coupling: self.coupling,
            next_scale_bits: [
                bits(self.next_scale[0]),
                bits(self.next_scale[1]),
                bits(self.next_scale[2]),
            ],
            rng: self.rng.clone(),
            acceleration_bits: self
                .accelerations
                .iter()
                .map(|a| [bits(a[0]), bits(a[1]), bits(a[2])])
                .collect(),
        };
        state.validate()?;
        Ok(state)
    }

    /// Restore completed-step state in place without rerunning setup.
    pub fn restore_state(
        &mut self,
        state: &CRescaleState,
        system: &System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<(), String> {
        state.validate()?;
        if system.cell.shape() != CellShape::Orthorhombic {
            return Err("C-rescale checkpoint restore requires an orthorhombic cell".into());
        }
        if state.acceleration_bits.len() != system.size()
            || state.coupling != self.coupling
            || parse_bits(&state.timestep_bits)?.to_bits() != self.timestep.to_bits()
            || parse_bits(&state.pressure_bits)?.to_bits() != self.pressure.to_bits()
            || parse_bits(&state.temperature_bits)?.to_bits() != self.temperature.to_bits()
            || parse_bits(&state.tau_bits)?.to_bits() != self.tau.to_bits()
            || parse_bits(&state.compressibility_bits)?.to_bits() != self.compressibility.to_bits()
            || state.phase_sha256 != orthorhombic_phase_sha256(system, input_sha256, bundle_sha256)?
            || state.structure_sha256 != crate::recovery::structural_fingerprint(system)?
        {
            return Err("C-rescale state does not match system or barostat settings".into());
        }
        match (self.constraints.requested(), &state.targets_sha256) {
            (true, Some(saved)) => {
                if saved != &targets_digest(system)? {
                    return Err("C-rescale constraint targets do not match saved state".into());
                }
            }
            (false, None) => {}
            _ => {
                return Err("C-rescale constraint policy does not match saved state".into());
            }
        }
        let mut accelerations = Vec::with_capacity(system.size());
        for row in &state.acceleration_bits {
            accelerations.push(Vector3D::new(
                parse_bits(&row[0])?,
                parse_bits(&row[1])?,
                parse_bits(&row[2])?,
            ));
        }
        self.next_scale = [
            parse_bits(&state.next_scale_bits[0])?,
            parse_bits(&state.next_scale_bits[1])?,
            parse_bits(&state.next_scale_bits[2])?,
        ];
        self.rng = state.rng.clone();
        self.accelerations = accelerations;
        self.forces.clear();
        self.last_stress = None;
        self.last_constraint_virial = Matrix3::zero();
        if self.constraints.requested() {
            self.constraints.enable_scaled_impulse_diagnostic();
            self.constraints.reset_impulse_diagnostic();
        }
        Ok(())
    }
}

impl Integrator for CRescaleBarostat {
    fn timestep_fs(&self) -> Option<f64> {
        Some(self.timestep)
    }

    fn constrained_degrees_of_freedom(&self, system: &System) -> usize {
        self.constraints.frozen_degrees(system)
    }

    fn is_crescale_barostat(&self) -> bool {
        true
    }

    fn capture_crescale_state(
        &self,
        system: &System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<CRescaleState, String> {
        self.capture_state(system, input_sha256, bundle_sha256)
    }

    fn restore_crescale_state(
        &mut self,
        state: &CRescaleState,
        system: &System,
        input_sha256: &str,
        bundle_sha256: &str,
    ) -> Result<(), String> {
        self.restore_state(state, system, input_sha256, bundle_sha256)
    }

    fn setup(&mut self, system: &mut System) {
        self.try_setup(system).unwrap_or_else(|error| panic!("{error}"));
    }

    fn try_setup(&mut self, system: &mut System) -> Result<(), SimulationError> {
        if system.cell.shape() != CellShape::Orthorhombic {
            return Err(SimulationError::Validation(
                "C-rescale barostat requires an orthorhombic unit cell".into(),
            ));
        }
        self.next_scale = [1.0, 1.0, 1.0];
        self.last_stress = None;
        self.last_constraint_virial = Matrix3::zero();
        if self.constraints.requested() {
            self.constraints.enable_scaled_impulse_diagnostic();
            self.constraints.reset_impulse_diagnostic();
        }
        self.constraints.prepare(system);
        system.try_forces_into(&mut self.forces)?;
        self.accelerations = vec![Vector3D::zero(); system.size()];
        for ((&mass, acceleration), force) in
            system.particles().mass.iter().zip(&mut self.accelerations).zip(&self.forces)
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
        // Apply the stochastic cell rescaling computed at the end of the previous step
        // rigidly by molecular COM so bond lengths and radial velocities stay intact.
        Self::apply_molecular_cell_scale(system, self.next_scale)?;

        self.constraints.save_positions(system);

        // Velocity-Verlet half-kick and drift
        let (positions, velocities) = system.positions_and_velocities_mut();
        for ((position, velocity), acceleration) in
            positions.iter_mut().zip(velocities.iter_mut()).zip(&self.accelerations)
        {
            *velocity += 0.5 * dt * acceleration;
            *position += *velocity * dt;
        }

        // Position constraints (SETTLE / SHAKE) + half-step velocity correction
        self.constraints.try_constrain_positions(system)?;
        self.constraints.correct_half_step_velocity(system, dt);
        system.update_neighbor_list();

        // Force evaluation at t + dt (single-pass GPU forces + full atomic virial when supported)
        let gpu_virial = system.try_forces_and_virial_into(&mut self.forces)?;
        if gpu_virial.is_none() {
            system.try_forces_into(&mut self.forces)?;
        }

        // Second half-kick to full-step velocity at t + dt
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

        // Velocity constraints (RATTLE)
        self.constraints.try_constrain_velocities(system)?;

        // Compute completed full-step stress tensor including exact constraint virial.
        // Positions and cell did not change after the force step, so the single-pass
        // GPU atomic virial combines directly with the post-RATTLE kinetic tensor.
        let volume = system.volume();
        let atomic_stress = match gpu_virial.and_then(|v| system.stress_from_atomic_virial(v)) {
            Some(stress) => stress,
            None => {
                system.ensure_host_neighbor_list();
                system.stress()
            }
        };
        let constraint_virial = if self.constraints.requested() {
            match self.constraints.impulse_diagnostic(dt) {
                Ok(Some(diag)) => diag.step_average_virial,
                Ok(None) => Matrix3::zero(),
                Err(error) => return Err(SimulationError::Integration(error)),
            }
        } else {
            Matrix3::zero()
        };
        let total_stress = atomic_stress + constraint_virial / volume;
        self.last_constraint_virial = constraint_virial;
        self.last_stress = Some(total_stress);

        // Compute next step's Bernetti-Bussi (2020) stochastic scaling factors.
        self.next_scale = self.compute_next_scale(total_stress, volume)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::{CSVRThermostat, MolecularDynamics};
    use crate::Simulation;
    use gumol_core::energy::{Harmonic, LennardJones, PairInteraction};
    use gumol_core::{units, Molecule, Particle, UnitCell};

    fn ideal_gas_system(n_side: usize, box_len: f64, temp_k: f64) -> System {
        let mut system = System::with_cell(UnitCell::cubic(box_len));
        let spacing = box_len / n_side as f64;
        let mut idx = 0usize;
        for ix in 0..n_side {
            for iy in 0..n_side {
                for iz in 0..n_side {
                    let mut p = Particle::new("Ar");
                    p.mass = 39.948;
                    p.position = Vector3D::new(
                        (ix as f64 + 0.5) * spacing,
                        (iy as f64 + 0.5) * spacing,
                        (iz as f64 + 0.5) * spacing,
                    );
                    let sign = if idx % 2 == 0 { 1.0 } else { -1.0 };
                    let speed = (K_BOLTZMANN * temp_k / p.mass).sqrt();
                    p.velocity = Vector3D::new(sign * speed, -sign * speed, sign * speed);
                    system.add_molecule(Molecule::new(p));
                    idx += 1;
                }
            }
        }
        system.set_pair_potential(
            ("Ar", "Ar"),
            PairInteraction::new(
                Box::new(LennardJones {
                    sigma: 3.4,
                    epsilon: units::from(0.01, "kJ/mol").unwrap(),
                }),
                8.0,
            ),
        );
        system
    }

    fn constrained_water_box(n_side: usize, box_len: f64) -> System {
        let mut system = System::with_cell(UnitCell::cubic(box_len));
        let spacing = box_len / n_side as f64;
        let oh = 0.9572;
        let half_angle = (104.52_f64.to_radians()) / 2.0;
        let mut idx = 0usize;
        for ix in 0..n_side {
            for iy in 0..n_side {
                for iz in 0..n_side {
                    let ox = Vector3D::new(
                        (ix as f64 + 0.5) * spacing,
                        (iy as f64 + 0.5) * spacing,
                        (iz as f64 + 0.5) * spacing,
                    );
                    let mut o = Particle::new("O");
                    o.mass = 15.9994;
                    o.position = ox;
                    let mut h1 = Particle::new("H");
                    h1.mass = 1.008;
                    h1.position =
                        ox + Vector3D::new(oh * half_angle.sin(), oh * half_angle.cos(), 0.0);
                    let mut h2 = Particle::new("H");
                    h2.mass = 1.008;
                    h2.position =
                        ox + Vector3D::new(-oh * half_angle.sin(), oh * half_angle.cos(), 0.0);
                    let sign = if idx % 2 == 0 { 1.0 } else { -1.0 };
                    let v = Vector3D::new(0.002 * sign, -0.0015 * sign, 0.001 * sign);
                    o.velocity = v;
                    h1.velocity = v;
                    h2.velocity = v;
                    let mut mol = Molecule::new(o);
                    mol.add_particle_bonded_to(0, h1);
                    mol.add_particle_bonded_to(0, h2);
                    system.add_molecule(mol);
                    idx += 1;
                }
            }
        }
        system.set_bond_potential(
            ("O", "H"),
            Box::new(Harmonic {
                k: units::from(4500.0, "kJ/mol/A^2").unwrap(),
                x0: oh,
            }),
        );
        system.set_angle_potential(
            ("H", "O", "H"),
            Box::new(Harmonic {
                k: units::from(460.0, "kJ/mol/rad^2").unwrap(),
                x0: 104.52_f64.to_radians(),
            }),
        );
        system.set_pair_potential(
            ("O", "O"),
            PairInteraction::new(
                Box::new(LennardJones {
                    sigma: 3.15061,
                    epsilon: units::from(0.6364, "kJ/mol").unwrap(),
                }),
                7.0,
            ),
        );
        system
    }

    #[test]
    fn crescale_isotropic_expands_high_pressure_gas_toward_ideal_gas_volume() {
        let mut system = ideal_gas_system(4, 24.0, 300.0);
        let target_p = units::from(50.0, "bar").unwrap();
        // Use ideal-gas isothermal compressibility beta_T = 1 / P_0 so relaxation completes within ~5 tau.
        let barostat = CRescaleBarostat::new(
            1.0,
            target_p,
            300.0,
            20.0,
            1.0 / target_p,
            CRescaleCoupling::Isotropic,
        )
        .with_seed(12345);
        let mut md = MolecularDynamics::from_integrator(Box::new(barostat));
        md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 20.0, 54321)));
        let initial_vol = system.volume();
        let mut sim = Simulation::new(Box::new(md));
        sim.try_run(&mut system, 200).expect("C-rescale NPT run should succeed");
        let final_vol = system.volume();
        let expected_ideal_vol = 64.0 * K_BOLTZMANN * 300.0 / target_p;
        assert!(final_vol.is_finite() && final_vol > initial_vol * 2.5);
        assert!(
            (final_vol - expected_ideal_vol).abs() / expected_ideal_vol < 0.35,
            "expected final volume near ideal gas {expected_ideal_vol:.1} A^3, got {final_vol:.1} A^3"
        );
    }

    #[test]
    fn crescale_constrained_water_includes_constraint_virial_and_preserves_geometry() {
        let mut system = constrained_water_box(3, 18.0);
        let monitor = ConstraintMonitor::hydrogen_bonds(&system).expect("water constraints");
        let target_p = units::from(1.0, "bar").unwrap();
        let mut barostat = CRescaleBarostat::isotropic(2.0, target_p, 300.0, 50.0)
            .with_seed(98765)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        barostat.try_setup(&mut system).expect("setup");
        let mut nonzero_virial_steps = 0usize;
        for _ in 0..30 {
            barostat.try_integrate(&mut system).expect("constrained C-rescale step");
            let geom = monitor.inspect(&system).expect("geometry check");
            assert!(
                geom.maximum_relative_error < 1e-6,
                "constraint error too large: {}",
                geom.maximum_relative_error
            );
            if barostat.last_constraint_virial().trace().abs() > 1e-12 {
                nonzero_virial_steps += 1;
            }
        }
        assert!(
            nonzero_virial_steps > 0,
            "constraint virial should actively contribute to constrained NPT pressure"
        );
        assert!(barostat.last_constrained_pressure().unwrap().is_finite());
    }

    #[test]
    fn crescale_semi_isotropic_preserves_lateral_aspect_ratio() {
        let mut system = constrained_water_box(3, 18.0);
        system.cell = UnitCell::ortho(18.0, 20.0, 22.0);
        let target_p = units::from(1.0, "bar").unwrap();
        let mut barostat = CRescaleBarostat::semi_isotropic(2.0, target_p, 300.0, 40.0)
            .with_seed(777)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        barostat.try_setup(&mut system).expect("setup");
        let ratio0 = system.cell.a() / system.cell.b();
        for _ in 0..20 {
            barostat.try_integrate(&mut system).expect("semi-isotropic step");
        }
        let ratio1 = system.cell.a() / system.cell.b();
        assert!(
            (ratio1 - ratio0).abs() < 1e-12,
            "semi-isotropic coupling must preserve a/b ratio: {ratio0} vs {ratio1}"
        );
        assert_eq!(system.cell.shape(), CellShape::Orthorhombic);
    }

    #[test]
    fn crescale_state_restore_reproduces_uninterrupted_trajectory_bit_for_bit() {
        let mut direct_sys = constrained_water_box(3, 18.0);
        let mut split_sys = direct_sys.clone();
        let target_p = units::from(1.0, "bar").unwrap();
        let input_sha = "a".repeat(64);
        let bundle_sha = "b".repeat(64);

        let mut direct = CRescaleBarostat::isotropic(2.0, target_p, 300.0, 50.0)
            .with_seed(4242)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        direct_sys.set_simulation_time_fs(Some(0.0));
        direct.try_setup(&mut direct_sys).unwrap();
        for s in 1..=10u64 {
            direct_sys.step = s;
            direct_sys.set_simulation_time_fs(Some(s as f64 * 2.0));
            direct.try_integrate(&mut direct_sys).unwrap();
        }

        let mut seg1 = CRescaleBarostat::isotropic(2.0, target_p, 300.0, 50.0)
            .with_seed(4242)
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        split_sys.set_simulation_time_fs(Some(0.0));
        seg1.try_setup(&mut split_sys).unwrap();
        for s in 1..=5u64 {
            split_sys.step = s;
            split_sys.set_simulation_time_fs(Some(s as f64 * 2.0));
            seg1.try_integrate(&mut split_sys).unwrap();
        }
        let saved_phase =
            OrthorhombicPhaseSpace::capture(&split_sys, &input_sha, &bundle_sha).unwrap();
        let saved_state = seg1.capture_state(&split_sys, &input_sha, &bundle_sha).unwrap();

        let mut resumed_sys = constrained_water_box(3, 18.0);
        saved_phase.restore(&mut resumed_sys, &input_sha, &bundle_sha).unwrap();
        let mut seg2 = CRescaleBarostat::isotropic(2.0, target_p, 300.0, 50.0)
            .with_seed(9999) // deliberately different seed; must be overwritten by restored RNG
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        seg2.restore_state(&saved_state, &resumed_sys, &input_sha, &bundle_sha).unwrap();
        for s in 6..=10u64 {
            resumed_sys.step = s;
            resumed_sys.set_simulation_time_fs(Some(s as f64 * 2.0));
            seg2.try_integrate(&mut resumed_sys).unwrap();
        }

        assert_eq!(direct_sys.cell.lengths(), resumed_sys.cell.lengths());
        for (a, b) in direct_sys.particles().position.iter().zip(resumed_sys.particles().position) {
            assert_eq!(a[0].to_bits(), b[0].to_bits());
            assert_eq!(a[1].to_bits(), b[1].to_bits());
            assert_eq!(a[2].to_bits(), b[2].to_bits());
        }
        for (a, b) in direct_sys.particles().velocity.iter().zip(resumed_sys.particles().velocity) {
            assert_eq!(a[0].to_bits(), b[0].to_bits());
            assert_eq!(a[1].to_bits(), b[1].to_bits());
            assert_eq!(a[2].to_bits(), b[2].to_bits());
        }
    }

    #[test]
    fn crescale_preserves_pbc_straddling_water_bond_lengths() {
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        // Place a water molecule straddling the x = 0 / x = 20 periodic boundary in raw coordinates:
        // O at x = 19.80, H1 wrapped to x = 0.7572 (minimum-image dx = +0.9572),
        // H2 at x = 19.5600, y = 0.9267 (angle ~ 104.52 deg).
        let angle = 104.52_f64.to_radians();
        let o_pos = Vector3D::new(19.80, 10.0, 10.0);
        let h1_pos = Vector3D::new(0.7572, 10.0, 10.0);
        let h2_pos = Vector3D::new(19.80 + 0.9572 * angle.cos(), 10.0 + 0.9572 * angle.sin(), 10.0);

        let mut o = Particle::with_position("O", o_pos);
        o.mass = 15.9994;
        let mut h1 = Particle::with_position("H", h1_pos);
        h1.mass = 1.008;
        let mut h2 = Particle::with_position("H", h2_pos);
        h2.mass = 1.008;
        let mut water = Molecule::new(o);
        water.add_particle_bonded_to(0, h1);
        water.add_particle_bonded_to(0, h2);
        system.add_molecule(water);

        let d_oh1_before = system.distance(0, 1);
        let d_oh2_before = system.distance(0, 2);
        let d_hh_before = system.distance(1, 2);

        CRescaleBarostat::apply_molecular_cell_scale(&mut system, [1.04, 0.97, 1.02])
            .expect("PBC-straddling molecular scale should succeed");

        let d_oh1_after = system.distance(0, 1);
        let d_oh2_after = system.distance(0, 2);
        let d_hh_after = system.distance(1, 2);

        assert!(
            (d_oh1_after - d_oh1_before).abs() < 1e-12,
            "PBC-straddling O-H1 bond stretched: before={d_oh1_before}, after={d_oh1_after}"
        );
        assert!(
            (d_oh2_after - d_oh2_before).abs() < 1e-12,
            "PBC-straddling O-H2 bond stretched: before={d_oh2_before}, after={d_oh2_after}"
        );
        assert!(
            (d_hh_after - d_hh_before).abs() < 1e-12,
            "PBC-straddling H-H distance changed: before={d_hh_before}, after={d_hh_after}"
        );
    }
}
