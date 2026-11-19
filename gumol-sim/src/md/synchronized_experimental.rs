// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Research-only velocity-Verlet pressure-coupling prototype.

use gumol_core::{CellShape, DegreesOfFreedom, Matrix3, System, UnitCell, Vector3D};
use soa_derive::soa_zip;

use super::constraints::{ConstraintPolicy, StepConstraints};
use super::molecular_scaling;
use super::thermostats::{BerendsenThermostat, CSVRThermostat, Thermostat};
use crate::recovery::structural_fingerprint;

/// Candidate pressure and scaling evaluated for one saved full-step state.
///
/// This is an experimental diagnostic and is not a validated production
/// pressure convention, durable provenance record, thermostat, or restart.
#[derive(Clone, Debug)]
pub struct ExperimentalSynchronizedStep {
    /// Pressure candidate associated with the state before this step.
    pub pressure: Matrix3,
    /// Position projection virial before applying the cell scale.
    pub position_virial: Matrix3,
    /// Diagonal cell and coordinate scale applied after position projection.
    pub applied_scale: Matrix3,
}

struct ExpectedState {
    positions: Vec<Vector3D>,
    velocities: Vec<Vector3D>,
    cell: UnitCell,
    degrees_of_freedom: DegreesOfFreedom,
    structure: String,
}

impl ExpectedState {
    fn capture(system: &System) -> Result<Self, String> {
        if system
            .particles()
            .position
            .iter()
            .chain(system.particles().velocity.iter())
            .any(|v| (0..3).any(|i| !v[i].is_finite()))
        {
            return Err("experimental particle state contains non-finite values".into());
        }
        Ok(Self {
            positions: system.particles().position.to_vec(),
            velocities: system.particles().velocity.to_vec(),
            cell: system.cell,
            degrees_of_freedom: system.simulated_degrees_of_freedom.clone(),
            structure: structural_fingerprint(system)?,
        })
    }

    fn matches(&self, system: &System) -> Result<bool, String> {
        Ok(self.positions.iter().eq(system.particles().position.iter())
            && self.velocities.iter().eq(system.particles().velocity.iter())
            && self.cell == system.cell
            && self.degrees_of_freedom == system.simulated_degrees_of_freedom
            && self.structure == structural_fingerprint(system)?)
    }
}

/// Explicitly experimental constrained semi-isotropic pressure sequence.
///
/// It uses an unvalidated position-impulse candidate and must not be used for
/// production. The caller must not change interactions or other force-field
/// settings between steps: the state check is not force-field provenance.
/// An optional deterministic thermostat method is diagnostic only. There is
/// no production output, recovery or durable capture integration.
pub struct ExperimentalSynchronizedBarostat {
    timestep: f64,
    tau_steps: f64,
    compressibility: f64,
    lateral_pressure: f64,
    normal_pressure: f64,
    constraints: StepConstraints,
    monitor_saved_geometry: bool,
    molecular_scaling: bool,
    forces: Vec<Vector3D>,
    expected: Option<ExpectedState>,
}

enum ExperimentalThermostat<'a> {
    Berendsen(&'a mut BerendsenThermostat, bool),
    Csvr(&'a mut CSVRThermostat),
}

impl ExperimentalSynchronizedBarostat {
    /// Create a prototype using Gumol internal pressure and compressibility
    /// units, a timestep in fs and a coupling time in integration steps.
    pub fn new(
        timestep: f64,
        tau_steps: f64,
        compressibility: f64,
        lateral_pressure: f64,
        normal_pressure: f64,
    ) -> Result<Self, String> {
        if !timestep.is_finite()
            || timestep <= 0.0
            || !tau_steps.is_finite()
            || tau_steps <= 0.0
            || !compressibility.is_finite()
            || compressibility <= 0.0
            || !lateral_pressure.is_finite()
            || !normal_pressure.is_finite()
        {
            return Err("invalid experimental pressure-coupling settings".into());
        }
        let mut constraints = StepConstraints::new(ConstraintPolicy::HydrogenBonds);
        constraints.enable_scaled_impulse_diagnostic();
        Ok(Self {
            timestep,
            tau_steps,
            compressibility,
            lateral_pressure,
            normal_pressure,
            constraints,
            monitor_saved_geometry: false,
            molecular_scaling: false,
            forces: Vec::new(),
            expected: None,
        })
    }

    /// Check constrained bond lengths after each cell scale.
    ///
    /// This opt-in diagnostic uses the existing relative position-monitor
    /// tolerance. A failed step is invalidated and may have already modified
    /// the system; this does not project positions or validate pressure.
    pub fn with_saved_constraint_monitor(mut self) -> Self {
        self.monitor_saved_geometry = true;
        self
    }

    /// Select the experimental molecular-pressure and centroid-scaling path.
    ///
    /// This preserves internal molecular geometry during cell scaling. It
    /// requires connected molecule topologies and uniquely reconstructible
    /// orthorhombic periodic images. It does not establish an NPT ensemble
    /// or validate any force field or production pressure calculation.
    pub fn with_molecular_scaling(mut self) -> Self {
        self.molecular_scaling = true;
        self
    }

    /// Prepare constraints and advance the initial velocity half-kick.
    /// Call once before observing the first saved state.
    pub fn setup(&mut self, system: &mut System) -> Result<(), String> {
        self.setup_internal(system, None)
    }

    /// Prepare constraints, rescale the projected velocities to an explicit
    /// temperature, then advance the initial velocity half-kick.
    ///
    /// This opt-in initialization avoids measuring an unprojected velocity
    /// distribution with constrained degrees of freedom. A uniform velocity
    /// scale preserves the projected constraints, but does not validate an
    /// equilibrium ensemble. The caller must configure degrees of freedom.
    /// An error can leave the system partially changed.
    pub fn setup_with_projected_temperature(
        &mut self,
        system: &mut System,
        temperature: f64,
    ) -> Result<(), String> {
        if !temperature.is_finite() || temperature <= 0.0 {
            self.expected = None;
            return Err("experimental initial temperature must be finite and positive".into());
        }
        self.setup_internal(system, Some(temperature))
    }

    fn setup_internal(
        &mut self,
        system: &mut System,
        temperature: Option<f64>,
    ) -> Result<(), String> {
        self.expected = None;
        if system.simulated_temperature_override().is_some() {
            return Err("prototype does not support external temperature overrides".into());
        }
        if system.cell.shape() != CellShape::Orthorhombic
            || (0..3)
                .any(|i| !system.cell.lengths()[i].is_finite() || system.cell.lengths()[i] <= 0.0)
            || system.size() == 0
            || system.particles().mass.iter().any(|mass| !mass.is_finite() || *mass <= 0.0)
            || system
                .particles()
                .position
                .iter()
                .chain(system.particles().velocity.iter())
                .any(|v| (0..3).any(|i| !v[i].is_finite()))
        {
            return Err("prototype requires a finite orthorhombic cell and positive masses".into());
        }
        self.constraints.reset_impulse_diagnostic();
        self.constraints.prepare(system);
        if self.constraints.frozen_degrees(system) == 0 {
            return Err("prototype requires active constraints".into());
        }
        if let Some(target) = temperature {
            self.check_thermostat_degrees(system)?;
            let current = system.temperature();
            if !current.is_finite() || current < 1e-10 {
                return Err(
                    "experimental initial velocities require a finite positive temperature".into(),
                );
            }
            let scale = (target / current).sqrt();
            if !scale.is_finite() || scale <= 0.0 {
                return Err("invalid experimental initial velocity scale".into());
            }
            for velocity in system.particles_mut().velocity {
                *velocity *= scale;
                if (0..3).any(|i| !velocity[i].is_finite()) {
                    return Err(
                        "experimental initial velocity scale produced non-finite values".into()
                    );
                }
            }
        }
        self.forces = vec![Vector3D::zero(); system.size()];
        system.forces_into(&mut self.forces);
        self.half_kick(system)?;
        self.constraints.constrain_velocities(system);
        self.expected = Some(ExpectedState::capture(system)?);
        Ok(())
    }

    /// Number of constraint degrees removed in the prepared system.
    pub fn constrained_degrees_of_freedom(&self, system: &System) -> usize {
        self.constraints.frozen_degrees(system)
    }

    fn check_thermostat_degrees(&self, system: &System) -> Result<(), String> {
        let particle_degrees = system.size().checked_mul(3).ok_or("invalid particle count")?;
        let max_constrained_degrees = particle_degrees
            .checked_sub(self.constraints.frozen_degrees(system))
            .ok_or("more constraints than particle degrees of freedom")?;
        let actual = match system.simulated_degrees_of_freedom {
            DegreesOfFreedom::Particles => Some(particle_degrees),
            DegreesOfFreedom::Frozen(frozen) => particle_degrees.checked_sub(frozen),
            DegreesOfFreedom::Molecules => system.molecules().count().checked_mul(3),
        };
        if actual.is_none_or(|n| n == 0 || n > max_constrained_degrees) {
            return Err(
                "experimental thermostat degrees of freedom must account for active constraints"
                    .into(),
            );
        }
        Ok(())
    }

    fn half_kick(&self, system: &mut System) -> Result<(), String> {
        if self.forces.len() != system.size()
            || self.forces.iter().any(|force| (0..3).any(|i| !force[i].is_finite()))
        {
            return Err("invalid experimental force state".into());
        }
        for (velocity, &mass, force) in
            soa_zip!(system.particles_mut(), [mut velocity, mass], &self.forces)
        {
            *velocity += (0.5 * self.timestep / mass) * (*force);
        }
        Ok(())
    }

    /// Advance one step and return the pressure associated with the state
    /// supplied to this call. Errors invalidate the prototype until setup and
    /// can leave the system partially advanced; no rollback is performed.
    pub fn step(&mut self, system: &mut System) -> Result<ExperimentalSynchronizedStep, String> {
        self.advance(system, None)
    }

    /// Advance with one experimental Berendsen thermostat application after
    /// evaluating saved-state stress and before the second velocity half-kick.
    /// The existing uncapped thermostat can differ from a bounded reference;
    /// this ordering and thermostat are diagnostic, not production validated.
    /// Temperature degrees of freedom must account for active constraints;
    /// callers must configure them explicitly.
    pub fn step_with_berendsen_thermostat(
        &mut self,
        system: &mut System,
        thermostat: &mut BerendsenThermostat,
    ) -> Result<ExperimentalSynchronizedStep, String> {
        self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, false)))
    }

    /// Advance with the explicit reference-bounded Berendsen variant. Only
    /// this research path limits the thermostat scale to `[0.8, 1.25]`.
    pub fn step_with_reference_bounded_berendsen_thermostat(
        &mut self,
        system: &mut System,
        thermostat: &mut BerendsenThermostat,
    ) -> Result<ExperimentalSynchronizedStep, String> {
        self.advance(system, Some(ExperimentalThermostat::Berendsen(thermostat, true)))
    }

    /// Advance with experimental CSVR coupling. This order is not validated
    /// for a pressure-coupled ensemble or production sampling.
    pub fn step_with_csvr_thermostat(
        &mut self,
        system: &mut System,
        thermostat: &mut CSVRThermostat,
    ) -> Result<ExperimentalSynchronizedStep, String> {
        self.advance(system, Some(ExperimentalThermostat::Csvr(thermostat)))
    }

    fn apply_thermostat(
        system: &mut System,
        thermostat: Option<ExperimentalThermostat<'_>>,
    ) -> Result<(), String> {
        if let Some(thermostat) = thermostat {
            let temperature = system.temperature();
            if !temperature.is_finite() || temperature < 1e-10 {
                return Err("experimental thermostat requires a finite positive temperature".into());
            }
            match thermostat {
                ExperimentalThermostat::Berendsen(thermostat, true) => {
                    thermostat.apply_reference_bounded(system)?;
                }
                ExperimentalThermostat::Berendsen(thermostat, false) => thermostat.apply(system),
                ExperimentalThermostat::Csvr(thermostat) => thermostat.apply(system),
            }
            if system.particles().velocity.iter().any(|v| (0..3).any(|i| !v[i].is_finite())) {
                return Err("experimental thermostat produced non-finite velocities".into());
            }
        }
        Ok(())
    }

    fn advance(
        &mut self,
        system: &mut System,
        thermostat: Option<ExperimentalThermostat<'_>>,
    ) -> Result<ExperimentalSynchronizedStep, String> {
        let expected = self.expected.take().ok_or("prototype is not set up or was invalidated")?;
        if system.simulated_temperature_override().is_some() {
            return Err("prototype does not support external temperature overrides".into());
        }
        if !expected.matches(system)? {
            return Err("prototype state changed between steps".into());
        }
        if thermostat.is_some() {
            self.check_thermostat_degrees(system)?;
        }
        let volume = system.volume();
        if !volume.is_finite() || volume <= 0.0 {
            return Err("invalid experimental cell volume".into());
        }
        let (kinetic, physical_virial, molecular_stress) = if self.molecular_scaling {
            (
                Matrix3::zero(),
                Matrix3::zero(),
                Some(molecular_scaling::molecular_stress(system, &self.forces)?),
            )
        } else {
            let mut kinetic = Matrix3::zero();
            for (&mass, velocity) in soa_zip!(system.particles(), [mass, velocity]) {
                kinetic += mass * velocity.tensorial(velocity);
            }
            (kinetic, system.virial(), None)
        };
        self.constraints.save_positions(system);
        Self::apply_thermostat(system, thermostat)?;
        self.half_kick(system)?;
        for (position, velocity) in soa_zip!(system.particles_mut(), [mut position, velocity]) {
            *position += self.timestep * (*velocity);
        }
        self.constraints.constrain_positions(system);
        self.constraints.correct_half_step_velocity(system, self.timestep);
        let position_virial = self.constraints.position_impulse_virial(self.timestep)?;
        let pressure = molecular_stress
            .unwrap_or_else(|| kinetic + physical_virial + 2.0 * position_virial)
            / volume;
        if (0..3).any(|i| (0..3).any(|j| !pressure[i][j].is_finite())) {
            return Err("non-finite experimental pressure".into());
        }
        let factor = self.compressibility / (3.0 * self.tau_steps);
        let lateral =
            1.0 - factor * (self.lateral_pressure - 0.5 * (pressure[0][0] + pressure[1][1]));
        let normal = 1.0 - factor * (self.normal_pressure - pressure[2][2]);
        if !lateral.is_finite() || !normal.is_finite() || lateral <= 0.0 || normal <= 0.0 {
            return Err("invalid experimental cell scale".into());
        }
        let mut scale = Matrix3::zero();
        scale[0][0] = lateral;
        scale[1][1] = lateral;
        scale[2][2] = normal;
        let old_lengths = system.cell.lengths();
        let scaled_lengths = [
            old_lengths[0] * lateral,
            old_lengths[1] * lateral,
            old_lengths[2] * normal,
        ];
        let scaled_volume: f64 = scaled_lengths.iter().product();
        if scaled_lengths.iter().any(|length| !length.is_finite() || *length <= 0.0)
            || !scaled_volume.is_finite()
            || scaled_volume <= 0.0
        {
            return Err("experimental scaled cell is non-finite or degenerate".into());
        }
        if let Some(cutoff) = system.maximum_cutoff() {
            if scaled_lengths.iter().any(|length| *length * 0.5 <= cutoff) {
                return Err("experimental cell scale violates the force cutoff".into());
            }
        }
        if self.molecular_scaling {
            let positions = molecular_scaling::scaled_positions(system, scale)?;
            for (position, value) in system.particles_mut().position.iter_mut().zip(positions) {
                *position = value;
            }
        } else {
            for position in system.particles_mut().position.iter_mut() {
                *position = scale * (*position);
            }
        }
        system.cell.scale_mut(scale);
        if self.monitor_saved_geometry {
            let _ = self
                .constraints
                .monitor_saved_positions(system)
                .map_err(|error| format!("experimental saved constraint geometry: {error}"))?;
        }
        system.update_neighbor_list();
        system.forces_into(&mut self.forces);
        self.half_kick(system)?;
        self.constraints.constrain_velocities(system);
        self.expected = Some(ExpectedState::capture(system)?);
        Ok(ExperimentalSynchronizedStep {
            pressure,
            position_virial,
            applied_scale: scale,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::ExperimentalSynchronizedBarostat;
    use crate::md::{BerendsenThermostat, CSVRThermostat, Thermostat};
    use gumol_core::units;
    use gumol_core::{DegreesOfFreedom, Harmonic, Molecule, Particle, System, UnitCell, Vector3D};

    fn dimer() -> System {
        let mut a = Particle::new("C");
        a.mass = 12.0;
        a.position = Vector3D::new(4.0, 4.0, 4.0);
        let mut b = Particle::new("H");
        b.mass = 1.0;
        b.position = Vector3D::new(5.0, 4.0, 4.0);
        let mut molecule = Molecule::new(a);
        molecule.add_particle_bonded_to(0, b);
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        system.add_molecule(molecule);
        system.set_bond_potential(("C", "H"), Box::new(Harmonic { x0: 1.0, k: 0.0 }));
        system
    }

    #[test]
    fn experimental_synchronized_rejects_invalid_settings_and_unconstrained_systems() {
        assert!(ExperimentalSynchronizedBarostat::new(0.0, 10.0, 0.1, 1.0, 1.0).is_err());
        assert!(ExperimentalSynchronizedBarostat::new(1.0, f64::NAN, 0.1, 1.0, 1.0).is_err());
        assert!(ExperimentalSynchronizedBarostat::new(1.0, 10.0, -0.1, 1.0, 1.0).is_err());
        let mut prototype =
            ExperimentalSynchronizedBarostat::new(1.0, 10.0, 0.01, 1.0, 2.0).unwrap();
        let mut system = System::with_cell(UnitCell::cubic(30.0));
        system.add_molecule(Molecule::new(Particle::new("C")));
        assert!(prototype.setup(&mut system).is_err());
        assert!(prototype.step(&mut system).is_err());
    }

    #[test]
    fn experimental_synchronized_invalidation_and_reinitialization() {
        let mut system = dimer();
        let mut prototype =
            ExperimentalSynchronizedBarostat::new(1.0, 100.0, 0.01, 1.0, 2.0).unwrap();
        prototype.setup(&mut system).unwrap();
        let trace = prototype.step(&mut system).unwrap();
        assert!((trace.applied_scale[0][0] - (1.0 - 0.01 / 300.0)).abs() < 1e-14);
        assert!((trace.applied_scale[2][2] - (1.0 - 0.02 / 300.0)).abs() < 1e-14);
        system.particles_mut().velocity[0][0] += 0.1;
        assert!(prototype.step(&mut system).unwrap_err().contains("changed between steps"));
        assert!(prototype.step(&mut system).unwrap_err().contains("invalidated"));
        prototype.setup(&mut system).unwrap();
        assert!(prototype.step(&mut system).is_ok());
        system.particles_mut().mass[0] += 1.0;
        assert!(prototype.step(&mut system).unwrap_err().contains("changed between steps"));
        assert!(prototype.step(&mut system).unwrap_err().contains("invalidated"));
    }

    #[test]
    fn opt_in_saved_constraint_monitor_checks_geometry_after_scaling() {
        let make = |dt: f64| {
            ExperimentalSynchronizedBarostat::new(
                dt,
                1300.0 / dt,
                units::from(0.003, "bar^-1").unwrap(),
                units::from(110.0, "bar").unwrap(),
                units::from(90.0, "bar").unwrap(),
            )
            .unwrap()
        };
        let mut ordinary_system = dimer();
        let mut ordinary = make(2.0);
        ordinary.setup(&mut ordinary_system).unwrap();
        assert!(ordinary.step(&mut ordinary_system).is_ok());

        let mut gentle_system = dimer();
        let mut gentle = make(1.0).with_saved_constraint_monitor();
        gentle.setup(&mut gentle_system).unwrap();
        assert!(gentle.step(&mut gentle_system).is_ok());

        let mut strict_system = dimer();
        let mut strict = make(2.0).with_saved_constraint_monitor();
        strict.setup(&mut strict_system).unwrap();
        assert!(strict
            .step(&mut strict_system)
            .unwrap_err()
            .contains("saved constraint geometry"));
        assert!(strict.step(&mut strict_system).unwrap_err().contains("invalidated"));
    }

    #[test]
    fn experimental_synchronized_rejects_nonfinite_initial_state() {
        let mut system = dimer();
        system.particles_mut().velocity[0][0] = f64::NAN;
        let mut prototype =
            ExperimentalSynchronizedBarostat::new(1.0, 100.0, 0.01, 1.0, 2.0).unwrap();
        assert!(prototype.setup(&mut system).is_err());
        assert!(prototype.step(&mut system).is_err());
    }

    #[test]
    fn experimental_synchronized_rejects_temperature_overrides() {
        let mut system = dimer();
        let mut prototype =
            ExperimentalSynchronizedBarostat::new(1.0, 100.0, 0.01, 1.0, 2.0).unwrap();
        system.simulated_temperature(Some(300.0));
        assert!(prototype.setup(&mut system).unwrap_err().contains("temperature overrides"));
        system.simulated_temperature(None);
        prototype.setup(&mut system).unwrap();
        system.simulated_temperature(Some(300.0));
        assert!(prototype.step(&mut system).unwrap_err().contains("temperature overrides"));
        system.simulated_temperature(None);
        assert!(prototype.step(&mut system).unwrap_err().contains("invalidated"));
    }

    #[test]
    fn experimental_synchronized_rejects_overflowing_scaled_volume() {
        let mut system = dimer();
        let mut prototype =
            ExperimentalSynchronizedBarostat::new(1.0, 100.0, 0.01, -1e308, -1e308).unwrap();
        prototype.setup(&mut system).unwrap();
        assert!(prototype.step(&mut system).unwrap_err().contains("scaled cell"));
        assert!(prototype.step(&mut system).unwrap_err().contains("invalidated"));
    }

    #[test]
    fn experimental_synchronized_thermostat_runs_with_guarded_state() {
        let mut system = dimer();
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(1);
        system.particles_mut().velocity[1][1] = 0.01;
        let mut prototype =
            ExperimentalSynchronizedBarostat::new(1.0, 100.0, 0.01, 1.0, 2.0).unwrap();
        let mut thermostat = BerendsenThermostat::new(300.0, 100.0);
        prototype.setup(&mut system).unwrap();
        let initial = system.temperature();
        let _ = prototype.step_with_berendsen_thermostat(&mut system, &mut thermostat).unwrap();
        assert!(system.temperature() > initial);
        system.particles_mut().velocity[0][0] += 0.1;
        assert!(prototype
            .step_with_berendsen_thermostat(&mut system, &mut thermostat)
            .unwrap_err()
            .contains("changed between steps"));
    }

    #[test]
    fn experimental_synchronized_thermostat_rejects_zero_temperature() {
        let mut system = dimer();
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(1);
        let mut prototype =
            ExperimentalSynchronizedBarostat::new(1.0, 100.0, 0.01, 1.0, 2.0).unwrap();
        let mut thermostat = BerendsenThermostat::new(300.0, 100.0);
        prototype.setup(&mut system).unwrap();
        assert!(prototype
            .step_with_berendsen_thermostat(&mut system, &mut thermostat)
            .unwrap_err()
            .contains("positive temperature"));
        assert!(prototype.step(&mut system).is_err());
    }

    #[test]
    fn thermostat_rejects_degrees_that_ignore_constraints_and_tracks_changes() {
        let make = || ExperimentalSynchronizedBarostat::new(1.0, 100.0, 0.01, 1.0, 2.0).unwrap();
        for degrees in [
            DegreesOfFreedom::Particles,
            DegreesOfFreedom::Frozen(0),
            DegreesOfFreedom::Frozen(7),
        ] {
            for mode in 0..3 {
                let mut system = dimer();
                system.simulated_degrees_of_freedom = degrees.clone();
                system.particles_mut().velocity[1][1] = 0.01;
                let mut prototype = make();
                let mut thermostat = BerendsenThermostat::new(300.0, 100.0);
                let mut csvr = CSVRThermostat::new(300.0, 100.0);
                prototype.setup(&mut system).unwrap();
                let positions = system.particles().position.to_vec();
                let velocities = system.particles().velocity.to_vec();
                let result = match mode {
                    0 => prototype.step_with_berendsen_thermostat(&mut system, &mut thermostat),
                    1 => prototype.step_with_reference_bounded_berendsen_thermostat(
                        &mut system,
                        &mut thermostat,
                    ),
                    _ => prototype.step_with_csvr_thermostat(&mut system, &mut csvr),
                };
                assert!(result.unwrap_err().contains("degrees of freedom"));
                assert_eq!(system.particles().position, positions);
                assert_eq!(system.particles().velocity, velocities);
            }
        }
        let mut system = dimer();
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(1);
        system.particles_mut().velocity[1][1] = 0.01;
        let mut prototype = make();
        prototype.setup(&mut system).unwrap();
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(2);
        let mut thermostat = BerendsenThermostat::new(300.0, 100.0);
        assert!(prototype
            .step_with_berendsen_thermostat(&mut system, &mut thermostat)
            .unwrap_err()
            .contains("changed between steps"));
    }

    #[test]
    fn projected_temperature_initialization_preserves_velocity_constraint() {
        let mut system = dimer();
        system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(1);
        system.particles_mut().velocity[0] = Vector3D::new(0.01, 0.02, 0.0);
        system.particles_mut().velocity[1] = Vector3D::new(-0.02, -0.01, 0.01);
        let mut prototype =
            ExperimentalSynchronizedBarostat::new(1.0, 100.0, 0.01, 1.0, 2.0).unwrap();
        prototype.setup_with_projected_temperature(&mut system, 300.0).unwrap();
        assert!((system.temperature() - 300.0).abs() < 1e-10);
        let d = system.nearest_image(0, 1);
        let v = system.particles().velocity[0] - system.particles().velocity[1];
        let radial_velocity = (0..3).map(|axis| d[axis] * v[axis]).sum::<f64>();
        assert!(radial_velocity.abs() < 1e-12);
        let mut thermostat = BerendsenThermostat::new(300.0, 100.0);
        assert!(prototype.step_with_berendsen_thermostat(&mut system, &mut thermostat).is_ok());

        let mut invalid = dimer();
        invalid.particles_mut().velocity[1][1] = 0.01;
        assert!(prototype
            .setup_with_projected_temperature(&mut invalid, 300.0)
            .unwrap_err()
            .contains("degrees of freedom"));
        invalid.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(1);
        assert!(prototype.setup_with_projected_temperature(&mut invalid, f64::NAN).is_err());
        invalid.particles_mut().velocity.iter_mut().for_each(|v| *v = Vector3D::zero());
        assert!(prototype
            .setup_with_projected_temperature(&mut invalid, 300.0)
            .unwrap_err()
            .contains("positive temperature"));
    }

    #[test]
    fn experimental_reference_thermostat_bounds_are_opt_in() {
        let mut bounded = dimer();
        bounded.particles_mut().velocity[1][1] = 0.00001;
        let mut ordinary = dimer();
        ordinary.particles_mut().velocity[1][1] = 0.00001;
        let thermostat = BerendsenThermostat::new(300.0, 1.0);
        thermostat.apply_reference_bounded(&mut bounded).unwrap();
        assert!((bounded.particles().velocity[1][1] / 0.00001 - 1.25).abs() < 1e-12);
        let mut uncapped = BerendsenThermostat::new(300.0, 1.0);
        uncapped.apply(&mut ordinary);
        assert!(ordinary.particles().velocity[1][1] / 0.00001 > 1.25);
        let cooling = BerendsenThermostat::new(0.0, 1.0);
        let before = bounded.particles().velocity[1][1];
        cooling.apply_reference_bounded(&mut bounded).unwrap();
        assert!((bounded.particles().velocity[1][1] / before - 0.8).abs() < 1e-12);
    }
}
