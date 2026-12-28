// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Opt-in molecular Metropolis volume trials for development validation.
//!
//! Proposals are symmetric in volume, with weight
//! beta * (delta U + P delta V) - N_molecules * ln(V_new / V_old).
//! See OpenMM's MonteCarloBarostat and MonteCarloMembraneBarostat theory:
//! https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html
//! Semi-isotropic trials choose lateral-area or normal-length changes with
//! equal probability, each using a uniform volume increment while the other
//! dimension is fixed. Surface tension is zero. Amplitudes are never adapted.

use gumol_core::{consts::K_BOLTZMANN, CellShape, Matrix3, System};
use rand::{Rng, SeedableRng};
use rand_xorshift::XorShiftRng;

use super::molecular_scaling;

/// Supported orthorhombic molecular volume proposals.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MolecularVolumeCoupling {
    /// Scale all three lengths together, preserving the cell aspect ratios.
    Isotropic,
    /// Independently sample lateral area (fixed x/y ratio) and normal length.
    SemiIsotropic,
}

/// Molecular barostat random stream and trial schedule only, not an MD checkpoint.
#[derive(Clone)]
pub struct MolecularBarostatState {
    temperature: f64,
    pressure: f64,
    maximum_volume_change: f64,
    interval: u64,
    coupling: MolecularVolumeCoupling,
    rng: XorShiftRng,
    steps: u64,
    structure: String,
}

impl MolecularBarostatState {
    /// Versioned exact encoding of the component's generator, schedule and settings.
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "version": 1, "algorithm": "rand_xorshift-0.3.0",
            "rng": self.rng, "steps": self.steps.to_string(), "interval": self.interval.to_string(),
            "temperature_bits": format!("{:016x}", self.temperature.to_bits()),
            "pressure_bits": format!("{:016x}", self.pressure.to_bits()),
            "maximum_volume_change_bits": format!("{:016x}", self.maximum_volume_change.to_bits()),
            "coupling": match self.coupling { MolecularVolumeCoupling::Isotropic => "isotropic",
                MolecularVolumeCoupling::SemiIsotropic => "semi-isotropic" },
            "structure_sha256": self.structure,
        })
    }

    /// Decode and validate the component without mutating a barostat or system.
    pub fn from_json(value: &serde_json::Value) -> Result<Self, String> {
        let root = value.as_object().ok_or("barostat state must be an object")?;
        if root.len() != 10
            || root.get("version").and_then(|v| v.as_u64()) != Some(1)
            || root.get("algorithm").and_then(|v| v.as_str()) != Some("rand_xorshift-0.3.0")
        {
            return Err("unsupported molecular barostat state".into());
        }
        let read_float = |key: &str| -> Result<f64, String> {
            let text = root.get(key).and_then(|v| v.as_str()).ok_or("missing barostat setting")?;
            if text.len() != 16 || !text.bytes().all(|b| b.is_ascii_hexdigit()) {
                return Err("invalid barostat float bits".into());
            }
            let x = f64::from_bits(
                u64::from_str_radix(text, 16).map_err(|_| "invalid barostat float bits")?,
            );
            if !x.is_finite() || x <= 0.0 {
                return Err("invalid barostat setting".into());
            }
            Ok(x)
        };
        let read_u64 = |key: &str| -> Result<u64, String> {
            let text = root.get(key).and_then(|v| v.as_str()).ok_or("missing barostat counter")?;
            let value = text.parse::<u64>().map_err(|_| "invalid barostat counter")?;
            if value.to_string() != text {
                return Err("noncanonical barostat counter".into());
            }
            Ok(value)
        };
        let rng_obj = root.get("rng").and_then(|v| v.as_object()).ok_or("invalid barostat rng")?;
        if rng_obj.len() != 4 {
            return Err("invalid barostat rng".into());
        }
        let words: Option<Vec<u64>> = ["x", "y", "z", "w"]
            .iter()
            .map(|key| rng_obj.get(*key).and_then(|v| v.as_u64()))
            .collect();
        let words = words.ok_or("invalid barostat rng words")?;
        if words.iter().all(|&x| x == 0) || words.iter().any(|&x| x > u64::from(u32::MAX)) {
            return Err("invalid barostat rng words".into());
        }
        let structure = root
            .get("structure_sha256")
            .and_then(|v| v.as_str())
            .ok_or("missing structure")?;
        if structure.len() != 64
            || !structure.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Err("invalid structure fingerprint".into());
        }
        let coupling = match root.get("coupling").and_then(|v| v.as_str()) {
            Some("isotropic") => MolecularVolumeCoupling::Isotropic,
            Some("semi-isotropic") => MolecularVolumeCoupling::SemiIsotropic,
            _ => return Err("invalid barostat coupling".into()),
        };
        let interval = read_u64("interval")?;
        if interval == 0 {
            return Err("invalid barostat interval".into());
        }
        Ok(Self {
            temperature: read_float("temperature_bits")?,
            pressure: read_float("pressure_bits")?,
            maximum_volume_change: read_float("maximum_volume_change_bits")?,
            interval,
            coupling,
            rng: serde_json::from_value(root["rng"].clone()).map_err(|e| e.to_string())?,
            steps: read_u64("steps")?,
            structure: structure.into(),
        })
    }
}

/// Recorded proposal and Metropolis decision for a single molecular volume trial.
#[derive(Clone, Debug)]
pub struct MolecularVolumeTrial {
    /// Volume before the trial, in Å³.
    pub old_volume: f64,
    /// Proposed volume, in Å³; an invalid proposal can be nonpositive.
    pub proposed_volume: f64,
    /// Uniform acceptance variate in [0, 1).
    pub acceptance_uniform: f64,
    /// Proposed scale of the x, y and z cell lengths.
    pub length_scale: [f64; 3],
    /// Potential-energy change in internal units, absent for invalid geometry.
    pub energy_change: Option<f64>,
    /// Dimensionless negative log acceptance weight, absent for invalid geometry.
    pub cost: Option<f64>,
    /// Whether the new configuration was accepted.
    pub accepted: bool,
}

/// Experimental molecular Monte Carlo pressure coupling for CSVR dynamics.
///
/// Molecules translate as units and velocities are unchanged. Trials use full
/// potential energies, including reciprocal and volume-dependent terms; they
/// do not use an incomplete constrained atomic virial. This implementation is
/// not yet qualified for production or membrane ensembles. It requires fixed
/// topology/potentials, positive masses, orthorhombic cells, no force capping,
/// and a canonical thermostat at the same temperature. Its random-state component
/// alone is not a complete restart or a production checkpoint.
pub struct ExperimentalMolecularMonteCarloBarostat {
    temperature: f64,
    pressure: f64,
    maximum_volume_change: f64,
    interval: u64,
    coupling: MolecularVolumeCoupling,
    rng: XorShiftRng,
    steps: u64,
    structure: Option<String>,
    ready: bool,
    last_trial: Option<MolecularVolumeTrial>,
}

impl ExperimentalMolecularMonteCarloBarostat {
    /// Set a temperature in K, pressure in internal units, maximum uniform
    /// volume increment in Å³, trial interval in MD steps, and explicit seed.
    pub fn new(
        temperature: f64,
        pressure: f64,
        maximum_volume_change: f64,
        interval: u64,
        coupling: MolecularVolumeCoupling,
        seed: u64,
    ) -> Result<Self, String> {
        if !temperature.is_finite()
            || temperature <= 0.0
            || !pressure.is_finite()
            || pressure <= 0.0
            || !maximum_volume_change.is_finite()
            || maximum_volume_change <= 0.0
            || interval == 0
        {
            return Err("molecular Monte Carlo requires positive finite temperature, pressure, volume amplitude and interval".into());
        }
        Ok(Self {
            temperature,
            pressure,
            maximum_volume_change,
            interval,
            coupling,
            rng: XorShiftRng::seed_from_u64(seed),
            steps: 0,
            structure: None,
            ready: false,
            last_trial: None,
        })
    }

    /// Target temperature; the MD thermostat must agree with it.
    pub fn temperature(&self) -> f64 {
        self.temperature
    }

    /// Most recent volume proposal; the current MD step may have no proposal.
    pub fn last_trial(&self) -> Option<&MolecularVolumeTrial> {
        self.last_trial.as_ref()
    }

    /// Capture the current random stream and trial counter on an initialized barostat.
    /// The caller must bind this component to the same completed system and MD step.
    pub fn capture_random_state(&self, system: &System) -> Result<MolecularBarostatState, String> {
        if !self.ready
            || self.structure.as_deref()
                != Some(crate::recovery::structural_fingerprint(system)?.as_str())
        {
            return Err("barostat not initialized for this structure".into());
        }
        Ok(MolecularBarostatState {
            temperature: self.temperature,
            pressure: self.pressure,
            maximum_volume_change: self.maximum_volume_change,
            interval: self.interval,
            coupling: self.coupling,
            rng: self.rng.clone(),
            steps: self.steps,
            structure: self.structure.clone().ok_or("missing structure")?,
        })
    }

    /// Restore only this component after `setup`, requiring identical settings and structure.
    /// Positions, velocities, cell, integrator, thermostat, output and input identity
    /// must be restored and verified separately; this is not a full MD resume API.
    pub fn restore_random_state(
        &mut self,
        state: &MolecularBarostatState,
        system: &System,
    ) -> Result<(), String> {
        let structure = crate::recovery::structural_fingerprint(system)?;
        if !self.ready
            || self.structure.as_deref() != Some(structure.as_str())
            || state.structure != structure
            || self.temperature.to_bits() != state.temperature.to_bits()
            || self.pressure.to_bits() != state.pressure.to_bits()
            || self.maximum_volume_change.to_bits() != state.maximum_volume_change.to_bits()
            || self.interval != state.interval
            || self.coupling != state.coupling
        {
            return Err("barostat state settings or system structure differ".into());
        }
        self.rng = state.rng.clone();
        self.steps = state.steps;
        self.last_trial = None;
        Ok(())
    }

    pub(super) fn validate_system(system: &System) -> Result<(), String> {
        if system.cell.shape() != CellShape::Orthorhombic
            || system.molecules().count() == 0
            || !system.volume().is_finite()
            || system.volume() <= 0.0
            || system.get_force_capping().is_some()
            || system.simulated_temperature_override().is_some()
        {
            return Err("molecular Monte Carlo requires a finite orthorhombic molecular system without force capping or external temperature overrides".into());
        }
        if system
            .maximum_cutoff()
            .is_some_and(|cutoff| system.cell.lengths().iter().any(|length| 0.5 * length <= cutoff))
        {
            return Err("molecular Monte Carlo initial cell violates the force cutoff".into());
        }
        // Validate image reconstruction and positive masses without changing state.
        let _ = molecular_scaling::scaled_positions(system, Matrix3::one())?;
        Ok(())
    }

    pub(crate) fn setup(&mut self, system: &System) -> Result<(), String> {
        self.ready = false;
        Self::validate_system(system)?;
        self.structure = Some(crate::recovery::structural_fingerprint(system)?);
        self.steps = 0;
        self.last_trial = None;
        self.ready = true;
        Ok(())
    }

    /// Advance the trial schedule, returning true only for an accepted change.
    pub(super) fn advance(&mut self, system: &mut System) -> Result<bool, String> {
        if !self.ready {
            return Err("molecular Monte Carlo is not initialized or was invalidated".into());
        }
        self.last_trial = None;
        self.steps = self.steps.checked_add(1).ok_or("molecular Monte Carlo step overflow")?;
        if !self.steps.is_multiple_of(self.interval) {
            return Ok(false);
        }
        self.ready = false;
        if system.get_force_capping().is_some() || system.simulated_temperature_override().is_some()
        {
            return Err(
                "molecular Monte Carlo does not support force capping or temperature overrides"
                    .into(),
            );
        }
        if self.structure.as_deref()
            != Some(crate::recovery::structural_fingerprint(system)?.as_str())
        {
            return Err("molecular Monte Carlo particle identities or topology changed".into());
        }
        let delta = self.maximum_volume_change * self.rng.gen_range(-1.0..1.0);
        let lateral = self.rng.gen::<bool>();
        let uniform = self.rng.gen::<f64>();
        let trial = self.trial(system, delta, lateral, uniform)?;
        let accepted = trial.accepted;
        self.last_trial = Some(trial);
        self.ready = true;
        Ok(accepted)
    }

    fn trial(
        &self,
        system: &mut System,
        delta: f64,
        lateral: bool,
        uniform: f64,
    ) -> Result<MolecularVolumeTrial, String> {
        let old_cell = system.cell;
        let old_volume = system.volume();
        if !old_volume.is_finite() || old_volume <= 0.0 {
            return Err("molecular Monte Carlo old volume is invalid".into());
        }
        let proposed_volume = old_volume + delta;
        let mut result = MolecularVolumeTrial {
            old_volume,
            proposed_volume,
            acceptance_uniform: uniform,
            length_scale: [1.0; 3],
            energy_change: None,
            cost: None,
            accepted: false,
        };
        if !proposed_volume.is_finite() || proposed_volume <= 0.0 {
            return Ok(result);
        }
        let ratio = proposed_volume / old_volume;
        let mut scale = Matrix3::one();
        match self.coupling {
            MolecularVolumeCoupling::Isotropic => scale *= ratio.cbrt(),
            MolecularVolumeCoupling::SemiIsotropic if lateral => {
                scale[0][0] = ratio.sqrt();
                scale[1][1] = ratio.sqrt();
            }
            MolecularVolumeCoupling::SemiIsotropic => scale[2][2] = ratio,
        }
        let mut new_cell = old_cell;
        result.length_scale = [scale[0][0], scale[1][1], scale[2][2]];
        new_cell.scale_mut(scale);
        if !new_cell.volume().is_finite()
            || new_cell.volume() <= 0.0
            || new_cell.lengths().iter().any(|length| !length.is_finite() || *length <= 0.0)
            || system.maximum_cutoff().is_some_and(|cutoff| {
                new_cell.lengths().iter().any(|length| 0.5 * length <= cutoff)
            })
        {
            return Ok(result);
        }
        // Construct the complete candidate before touching the current state.
        let candidate = molecular_scaling::scaled_positions(system, scale)?;
        system.ensure_host_neighbor_list();
        let old_energy = system.potential_energy();
        if !old_energy.is_finite() {
            return Err("molecular Monte Carlo initial potential energy is non-finite".into());
        }
        let positions = system.particles().position.to_vec();
        for (position, value) in system.particles_mut().position.iter_mut().zip(candidate) {
            *position = value;
        }
        system.cell = new_cell;
        system.update_neighbor_list();
        system.ensure_host_neighbor_list();
        let new_energy = system.potential_energy();
        let delta_energy = new_energy - old_energy;
        // Use the actual rounded cell volume in energy, pressure-work and Jacobian.
        let volume = system.volume();
        result.proposed_volume = volume;
        let cost = (delta_energy + self.pressure * (volume - old_volume))
            / (K_BOLTZMANN * self.temperature)
            - system.molecules().count() as f64 * (volume / old_volume).ln();
        result.energy_change = Some(delta_energy);
        result.cost = Some(cost);
        let finite = new_energy.is_finite() && cost.is_finite();
        result.accepted = finite && (cost <= 0.0 || uniform < (-cost).exp());
        if !result.accepted {
            system.cell = old_cell;
            for (position, value) in system.particles_mut().position.iter_mut().zip(positions) {
                *position = value;
            }
            system.update_neighbor_list();
        }
        if !finite {
            return Err(
                "molecular Monte Carlo trial energy or cost is non-finite; old state restored"
                    .into(),
            );
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::{ConstraintPolicy, Integrator, VelocityVerlet};
    use gumol_core::{Harmonic, Molecule, PairInteraction, Particle, UnitCell, Vector3D};

    fn dimer_system() -> System {
        let mut system = System::with_cell(UnitCell::cubic(10.0));
        for x in [1.0, 5.0] {
            let mut a = Particle::with_position("C", Vector3D::new(x, 1.0, 1.0));
            a.mass = 12.0;
            let mut b = Particle::with_position("H", Vector3D::new(x + 1.0, 1.0, 1.0));
            b.mass = 1.0;
            b.velocity = Vector3D::new(0.0, 0.01, 0.0);
            let mut molecule = Molecule::new(a);
            molecule.add_particle_bonded_to(0, b);
            system.add_molecule(molecule);
        }
        system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
        system
    }

    fn barostat(
        coupling: MolecularVolumeCoupling,
        pressure: f64,
    ) -> ExperimentalMolecularMonteCarloBarostat {
        ExperimentalMolecularMonteCarloBarostat::new(300.0, pressure, 100.0, 1, coupling, 17)
            .unwrap()
    }

    #[test]
    fn barostat_random_component_resumes_schedule_and_both_decisions() {
        for split in [2, 3] {
            let initial = dimer_system();
            let pressure = K_BOLTZMANN * 300.0 / 50.0;
            let create = |seed| {
                ExperimentalMolecularMonteCarloBarostat::new(
                    300.0,
                    pressure,
                    100.0,
                    2,
                    MolecularVolumeCoupling::SemiIsotropic,
                    seed,
                )
                .unwrap()
            };
            let mut original = initial;
            let mut sampler = create(17);
            sampler.setup(&original).unwrap();
            for _ in 0..split {
                let _ = sampler.advance(&mut original).unwrap();
            }
            let encoded = sampler.capture_random_state(&original).unwrap().to_json();
            let decoded = MolecularBarostatState::from_json(&encoded).unwrap();
            let mut recovered = original.clone();
            let mut resumed = create(99);
            resumed.setup(&recovered).unwrap();
            resumed.restore_random_state(&decoded, &recovered).unwrap();
            let mut accepted = 0;
            let mut rejected = 0;
            for _ in 0..200 {
                let a = sampler.advance(&mut original).unwrap();
                let b = resumed.advance(&mut recovered).unwrap();
                assert_eq!(a, b);
                match (sampler.last_trial(), resumed.last_trial()) {
                    (None, None) => {}
                    (Some(a), Some(b)) => {
                        assert_eq!(a.accepted, b.accepted);
                        assert_eq!(a.old_volume, b.old_volume);
                        assert_eq!(a.proposed_volume, b.proposed_volume);
                        assert_eq!(a.acceptance_uniform, b.acceptance_uniform);
                        assert_eq!(a.length_scale, b.length_scale);
                        assert_eq!(a.energy_change, b.energy_change);
                        assert_eq!(a.cost, b.cost);
                        accepted += usize::from(a.accepted);
                        rejected += usize::from(!a.accepted);
                    }
                    _ => panic!("proposal schedule changed"),
                }
                assert_eq!(original.cell, recovered.cell);
                assert_eq!(original.particles().position, recovered.particles().position);
                assert_eq!(original.particles().velocity, recovered.particles().velocity);
            }
            assert!(accepted > 0 && rejected > 0);
            let mut wrong = ExperimentalMolecularMonteCarloBarostat::new(
                300.0,
                pressure,
                100.0,
                3,
                MolecularVolumeCoupling::SemiIsotropic,
                99,
            )
            .unwrap();
            wrong.setup(&recovered).unwrap();
            let before = wrong.capture_random_state(&recovered).unwrap().to_json();
            assert!(wrong.restore_random_state(&decoded, &recovered).is_err());
            assert_eq!(before, wrong.capture_random_state(&recovered).unwrap().to_json());
            let mut corrupt = encoded.clone();
            corrupt["rng"] = serde_json::json!({"x":0,"y":0,"z":0,"w":0});
            assert!(MolecularBarostatState::from_json(&corrupt).is_err());
            let mut corrupt = encoded.clone();
            corrupt["interval"] = serde_json::json!("0");
            assert!(MolecularBarostatState::from_json(&corrupt).is_err());
        }
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "keep the complete restart lifecycle test together"
    )]
    fn constrained_npt_components_reproduce_split_trajectory() {
        use crate::md::{
            CSVRThermostat, ConstrainedVelocityVerletState, ConstraintMonitor, Thermostat,
        };
        use crate::recovery::{ExperimentalNptCheckpoint, OrthorhombicPhaseSpace};
        use gumol_core::DegreesOfFreedom;
        const INPUT: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
        const BUNDLE: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";

        fn step(
            system: &mut System,
            integrator: &mut VelocityVerlet,
            thermostat: &mut CSVRThermostat,
            barostat: &mut ExperimentalMolecularMonteCarloBarostat,
        ) {
            integrator.integrate(system);
            thermostat.apply(system);
            if barostat.advance(system).unwrap() {
                integrator.refresh_after_volume_move(system).unwrap();
            }
            system.step += 1;
            system.set_simulation_time_fs(Some(system.simulation_time_fs().unwrap() + 1.0));
        }
        let (mut split_after_accept, mut split_after_reject, mut split_between_trials) =
            (false, false, false);
        for split in [2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20] {
            let mut initial = dimer_system();
            initial.set_simulation_time_fs(Some(0.0));
            initial.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(
                ConstraintMonitor::hydrogen_bonds(&initial).unwrap().targets().len(),
            );
            let pressure = K_BOLTZMANN * 300.0 / 50.0;
            let create_barostat = |seed| {
                ExperimentalMolecularMonteCarloBarostat::new(
                    300.0,
                    pressure,
                    100.0,
                    2,
                    MolecularVolumeCoupling::SemiIsotropic,
                    seed,
                )
                .unwrap()
            };
            let create_integrator =
                || VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
            let mut original = initial.clone();
            let mut integrator = create_integrator();
            let mut thermostat = CSVRThermostat::with_seed(300.0, 100.0, 17);
            let mut barostat = create_barostat(19);
            integrator.setup(&mut original);
            barostat.setup(&original).unwrap();
            for _ in 0..split {
                step(&mut original, &mut integrator, &mut thermostat, &mut barostat);
            }
            match barostat.last_trial() {
                Some(trial) if trial.accepted => split_after_accept = true,
                Some(_) => split_after_reject = true,
                None => split_between_trials = true,
            }
            let phase = OrthorhombicPhaseSpace::from_json(
                &OrthorhombicPhaseSpace::capture(&original, INPUT, BUNDLE)
                    .unwrap()
                    .to_json()
                    .unwrap(),
            )
            .unwrap();
            let vv = ConstrainedVelocityVerletState::from_json(
                &integrator
                    .capture_constrained_state(&original, INPUT, BUNDLE)
                    .unwrap()
                    .to_json()
                    .unwrap(),
            )
            .unwrap();
            let csvr = crate::md::CSVRRandomState::from_json(
                &thermostat.random_state().unwrap().to_json(),
            )
            .unwrap();
            let pressure_state = MolecularBarostatState::from_json(
                &barostat.capture_random_state(&original).unwrap().to_json(),
            )
            .unwrap();
            let checkpoint = ExperimentalNptCheckpoint::capture(
                &original,
                &integrator,
                &thermostat,
                &barostat,
                INPUT,
                BUNDLE,
            )
            .unwrap();
            let directory = tempfile::tempdir().unwrap();
            let file = directory.path().join("npt.json");
            checkpoint.write_file_atomic(&file).unwrap();
            let checkpoint = ExperimentalNptCheckpoint::read_file(&file).unwrap();
            let mut corrupted: serde_json::Value =
                serde_json::from_str(&checkpoint.to_json().unwrap()).unwrap();
            corrupted["barostat"]["steps"] = serde_json::json!("999");
            assert!(ExperimentalNptCheckpoint::from_json(&corrupted.to_string()).is_err());
            assert!(checkpoint
                .restore_components(
                    initial.clone(),
                    create_integrator(),
                    CSVRThermostat::with_seed(301.0, 100.0, 999),
                    create_barostat(999),
                    INPUT,
                    BUNDLE
                )
                .is_err());
            let (
                mut bundled_system,
                mut bundled_integrator,
                mut bundled_thermostat,
                mut bundled_barostat,
            ) = checkpoint
                .restore_components(
                    initial.clone(),
                    create_integrator(),
                    CSVRThermostat::with_seed(300.0, 100.0, 999),
                    create_barostat(999),
                    INPUT,
                    BUNDLE,
                )
                .unwrap();
            let mut resumed_system = initial;
            phase.restore(&mut resumed_system, INPUT, BUNDLE).unwrap();
            let mut resumed_integrator = create_integrator();
            let mut wrong_timestep =
                VelocityVerlet::new(2.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
            assert!(wrong_timestep
                .restore_constrained_state(&vv, &resumed_system, INPUT, BUNDLE)
                .is_err());
            let mut changed_targets = resumed_system.clone();
            changed_targets.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 0.8 }));
            assert!(resumed_integrator
                .restore_constrained_state(&vv, &changed_targets, INPUT, BUNDLE)
                .is_err());
            resumed_integrator
                .restore_constrained_state(&vv, &resumed_system, INPUT, BUNDLE)
                .unwrap();
            let mut resumed_thermostat = CSVRThermostat::with_seed(300.0, 100.0, 999);
            resumed_thermostat.restore_random_state(&csvr).unwrap();
            let mut resumed_barostat = create_barostat(999);
            resumed_barostat.setup(&resumed_system).unwrap();
            resumed_barostat.restore_random_state(&pressure_state, &resumed_system).unwrap();
            let monitor = ConstraintMonitor::hydrogen_bonds(&original).unwrap();
            let (mut accepted, mut rejected) = (0, 0);
            for _ in 0..100 {
                step(&mut original, &mut integrator, &mut thermostat, &mut barostat);
                step(
                    &mut bundled_system,
                    &mut bundled_integrator,
                    &mut bundled_thermostat,
                    &mut bundled_barostat,
                );
                step(
                    &mut resumed_system,
                    &mut resumed_integrator,
                    &mut resumed_thermostat,
                    &mut resumed_barostat,
                );
                assert_eq!(original.cell, resumed_system.cell);
                assert_eq!(original.particles().position, resumed_system.particles().position);
                assert_eq!(original.particles().velocity, resumed_system.particles().velocity);
                assert_eq!(original.step, resumed_system.step);
                assert_eq!(original.simulation_time_fs(), resumed_system.simulation_time_fs());
                assert_eq!(original.cell, bundled_system.cell);
                assert_eq!(original.particles().position, bundled_system.particles().position);
                assert_eq!(original.particles().velocity, bundled_system.particles().velocity);
                assert_eq!(original.step, bundled_system.step);
                assert_eq!(original.simulation_time_fs(), bundled_system.simulation_time_fs());
                assert_eq!(
                    barostat.last_trial().map(|t| t.accepted),
                    bundled_barostat.last_trial().map(|t| t.accepted)
                );
                assert!(monitor.inspect(&resumed_system).unwrap().maximum_relative_error <= 1e-4);
                match (barostat.last_trial(), resumed_barostat.last_trial()) {
                    (None, None) => {}
                    (Some(a), Some(b)) => {
                        assert_eq!(a.accepted, b.accepted);
                        assert_eq!(a.acceptance_uniform, b.acceptance_uniform);
                        assert_eq!(a.length_scale, b.length_scale);
                        assert_eq!(a.cost, b.cost);
                        accepted += usize::from(a.accepted);
                        rejected += usize::from(!a.accepted);
                    }
                    _ => panic!("proposal schedule changed"),
                }
            }
            assert!(accepted > 0 && rejected > 0);
        }
        assert!(split_after_accept && split_after_reject && split_between_trials);
    }

    #[test]
    fn simulation_npt_checkpoint_resumes_without_setup_projection() {
        use crate::md::{CSVRThermostat, MolecularDynamics};
        use crate::{Propagator, Simulation};
        const INPUT: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
        const BUNDLE: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
        let pressure = K_BOLTZMANN * 300.0 / 50.0;
        let make_integrator =
            || VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        let make_barostat = |seed| {
            ExperimentalMolecularMonteCarloBarostat::new(
                300.0,
                pressure,
                100.0,
                2,
                MolecularVolumeCoupling::SemiIsotropic,
                seed,
            )
            .unwrap()
        };
        let make_md = || {
            let mut md = MolecularDynamics::from_integrator(Box::new(make_integrator()));
            md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 17)));
            md.set_experimental_molecular_barostat(make_barostat(19)).unwrap();
            md
        };
        for split in [2, 3, 4, 5, 8, 10] {
            let initial = dimer_system();
            let mut expected_system = initial.clone();
            let mut expected = Simulation::new(Box::new(make_md()));
            expected.run(&mut expected_system, 40);
            let expected_checkpoint = expected
                .capture_experimental_npt_checkpoint(&expected_system, INPUT, BUNDLE)
                .unwrap();

            let mut partial_system = initial.clone();
            let mut partial = Simulation::new(Box::new(make_md()));
            partial.run(&mut partial_system, split);
            let checkpoint = partial
                .capture_experimental_npt_checkpoint(&partial_system, INPUT, BUNDLE)
                .unwrap();
            let directory = tempfile::tempdir().unwrap();
            let path = directory.path().join("resume.json");
            checkpoint.write_file_atomic(&path).unwrap();
            let checkpoint = crate::recovery::ExperimentalNptCheckpoint::read_file(&path).unwrap();
            let (md, mut resumed_system) = MolecularDynamics::from_experimental_npt_checkpoint(
                &checkpoint,
                initial,
                make_integrator(),
                CSVRThermostat::with_seed(300.0, 100.0, 999),
                make_barostat(999),
                INPUT,
                BUNDLE,
            )
            .unwrap();
            let mut changed = resumed_system.clone();
            changed.particles_mut().position[0][0] += 0.001;
            assert!(md.validate_system(&changed).is_err());
            let mut resumed = Simulation::new(Box::new(md));
            resumed.run(&mut resumed_system, 40 - split);
            assert_eq!(resumed_system.cell, expected_system.cell);
            assert_eq!(resumed_system.step, expected_system.step);
            assert_eq!(resumed_system.simulation_time_fs(), expected_system.simulation_time_fs());
            assert_eq!(resumed_system.particles().position, expected_system.particles().position);
            assert_eq!(resumed_system.particles().velocity, expected_system.particles().velocity);
            let resumed_checkpoint = resumed
                .capture_experimental_npt_checkpoint(&resumed_system, INPUT, BUNDLE)
                .unwrap();
            assert_eq!(
                resumed_checkpoint.to_json().unwrap(),
                expected_checkpoint.to_json().unwrap()
            );
        }
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "keep the complete restart lifecycle test together"
    )]
    fn resumed_npt_segments_use_fresh_contiguous_constraint_histories() {
        use crate::md::{CSVRThermostat, MolecularDynamics};
        use crate::output::{ConstraintHistoryOutput, Output};
        use crate::Simulation;
        use std::{
            cell::Cell,
            panic::{catch_unwind, AssertUnwindSafe},
            rc::Rc,
        };
        const INPUT: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
        const BUNDLE: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
        struct UnsafeOutput(Rc<Cell<bool>>);
        impl Output for UnsafeOutput {
            fn setup(&mut self, _: &System) {
                self.0.set(true);
            }
            fn write(&mut self, _: &System) {}
        }
        let pressure = K_BOLTZMANN * 300.0 / 50.0;
        let make_integrator =
            || VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        let make_barostat = |seed| {
            ExperimentalMolecularMonteCarloBarostat::new(
                300.0,
                pressure,
                100.0,
                2,
                MolecularVolumeCoupling::SemiIsotropic,
                seed,
            )
            .unwrap()
        };
        let mut md = MolecularDynamics::from_integrator(Box::new(make_integrator()));
        md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 17)));
        md.set_experimental_molecular_barostat(make_barostat(19)).unwrap();
        let directory = tempfile::tempdir().unwrap();
        let first_path = directory.path().join("first-history.jsonl");
        let second_path = directory.path().join("second-history.jsonl");
        let checkpoint_path = directory.path().join("checkpoint.json");
        let initial = dimer_system();
        let mut first_system = initial.clone();
        let mut first = Simulation::new(Box::new(md));
        first.add_output(Box::new(ConstraintHistoryOutput::new(&first_path).unwrap()));
        first.run(&mut first_system, 5);
        let checkpoint =
            first.capture_experimental_npt_checkpoint(&first_system, INPUT, BUNDLE).unwrap();
        checkpoint.write_file_new(&checkpoint_path).unwrap();
        let checkpoint_bytes = std::fs::read(&checkpoint_path).unwrap();
        assert!(checkpoint.write_file_new(&checkpoint_path).is_err());
        assert_eq!(std::fs::read(&checkpoint_path).unwrap(), checkpoint_bytes);
        let first_bytes = std::fs::read(&first_path).unwrap();
        assert!(ConstraintHistoryOutput::new(&first_path).is_err());
        assert_eq!(std::fs::read(&first_path).unwrap(), first_bytes);
        let build = || {
            MolecularDynamics::from_experimental_npt_checkpoint(
                &checkpoint,
                initial.clone(),
                make_integrator(),
                CSVRThermostat::with_seed(300.0, 100.0, 99),
                make_barostat(99),
                INPUT,
                BUNDLE,
            )
            .unwrap()
        };
        let (md, mut rejected_system) = build();
        let unchanged = rejected_system.clone();
        let called = Rc::new(Cell::new(false));
        let mut rejected = Simulation::new(Box::new(md));
        rejected.add_output(Box::new(UnsafeOutput(called.clone())));
        assert!(catch_unwind(AssertUnwindSafe(|| rejected.run(&mut rejected_system, 3))).is_err());
        assert!(!called.get());
        assert_eq!(rejected_system.particles().position, unchanged.particles().position);
        assert_eq!(rejected_system.step, unchanged.step);
        let (md, mut zero_system) = build();
        let mut zero = Simulation::new(Box::new(md));
        assert!(catch_unwind(AssertUnwindSafe(|| zero.run(&mut zero_system, 0))).is_err());
        let (md, mut resumed_system) = build();
        let mut resumed = Simulation::new(Box::new(md));
        resumed.add_output(Box::new(ConstraintHistoryOutput::new(&second_path).unwrap()));
        resumed.run(&mut resumed_system, 3);
        let second_bytes = std::fs::read(&second_path).unwrap();
        assert!(catch_unwind(AssertUnwindSafe(|| resumed.run(&mut resumed_system, 1))).is_err());
        assert_eq!(std::fs::read(&second_path).unwrap(), second_bytes);
        let parse = |bytes: &[u8]| -> Vec<serde_json::Value> {
            std::str::from_utf8(bytes)
                .unwrap()
                .lines()
                .map(|line| serde_json::from_str(line).unwrap())
                .collect()
        };
        let a = parse(&first_bytes);
        let b = parse(&second_bytes);
        assert_eq!(a.first().unwrap()["initial_step"], 0);
        assert_eq!(a.last().unwrap()["final_step"], 5);
        assert_eq!(b.first().unwrap()["initial_step"], 5);
        assert_eq!(b.last().unwrap()["final_step"], 8);
        assert_eq!(a.first().unwrap()["targets"], b.first().unwrap()["targets"]);
        assert_eq!(resumed_system.step, 8);
        // No repeated segment setup was allowed after the resumed run.
        assert!(resumed
            .capture_experimental_npt_checkpoint(&resumed_system, INPUT, BUNDLE)
            .is_ok());
    }

    #[test]
    fn molecular_jacobian_detailed_balance_and_geometry_for_every_coupling() {
        for (coupling, lateral) in [
            (MolecularVolumeCoupling::Isotropic, true),
            (MolecularVolumeCoupling::SemiIsotropic, true),
            (MolecularVolumeCoupling::SemiIsotropic, false),
        ] {
            let mut system = dimer_system();
            // A periodic image split must not stretch the molecule.
            system.particles_mut().position[1][0] += 10.0;
            let velocities = system.particles().velocity.to_vec();
            let mut barostat = barostat(coupling, K_BOLTZMANN * 300.0 / 1000.0);
            barostat.setup(&system).unwrap();
            let forward = barostat.trial(&mut system, 100.0, lateral, 0.0).unwrap();
            assert!(forward.accepted);
            let expected = 0.1 - 2.0 * 1.1_f64.ln();
            assert!((forward.cost.unwrap() - expected).abs() < 1e-13);
            for (i, j) in [(0, 1), (2, 3)] {
                assert!((system.nearest_image(i, j).norm() - 1.0).abs() < 1e-13);
            }
            assert_eq!(system.particles().velocity, velocities);
            let lengths = system.cell.lengths();
            if coupling == MolecularVolumeCoupling::SemiIsotropic {
                if lateral {
                    assert_eq!(lengths[2], 10.0);
                } else {
                    assert_eq!(lengths[0], 10.0);
                    assert_eq!(lengths[1], 10.0);
                }
            }
            let reverse = barostat.trial(&mut system, -100.0, lateral, 0.0).unwrap();
            assert!(reverse.accepted);
            assert!((forward.cost.unwrap() + reverse.cost.unwrap()).abs() < 1e-13);
            assert!((system.volume() - 1000.0).abs() < 1e-10);
        }
    }

    #[test]
    fn rejected_and_cutoff_invalid_trials_restore_exact_state() {
        let mut system = dimer_system();
        system.enable_neighbor_list();
        let positions = system.particles().position.to_vec();
        let velocities = system.particles().velocity.to_vec();
        let cell = system.cell;
        let mut sampler = barostat(MolecularVolumeCoupling::Isotropic, 1000.0);
        sampler.setup(&system).unwrap();
        let trial = sampler.trial(&mut system, 100.0, true, 0.5).unwrap();
        assert!(!trial.accepted);
        assert_eq!(system.cell, cell);
        assert_eq!(system.particles().position, positions);
        assert_eq!(system.particles().velocity, velocities);
        system.set_pair_potential(
            ("C", "C"),
            PairInteraction::new(Box::new(Harmonic { k: 0.0, x0: 1.0 }), 4.9),
        );
        system.enable_neighbor_list();
        let trial = sampler.trial(&mut system, -100.0, true, 0.0).unwrap();
        assert!(!trial.accepted);
        assert!(trial.cost.is_none());
        assert_eq!(system.cell, cell);
        assert_eq!(system.particles().position, positions);
    }

    #[test]
    fn accepted_volume_move_refreshes_velocity_verlet_force_cache() {
        let mut system = dimer_system();
        system.set_pair_potential(
            ("C", "C"),
            PairInteraction::new(Box::new(Harmonic { k: 0.1, x0: 3.0 }), 4.9),
        );
        let mut integrator =
            VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        integrator.setup(&mut system);
        let mut sampler = barostat(MolecularVolumeCoupling::Isotropic, 0.001);
        sampler.setup(&system).unwrap();
        assert!(sampler.trial(&mut system, 100.0, true, 0.0).unwrap().accepted);
        let mut reference = system.clone();
        let mut fresh =
            VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        fresh.setup(&mut reference);
        integrator.refresh_after_volume_move(&mut system).unwrap();
        integrator.integrate(&mut system);
        fresh.integrate(&mut reference);
        for i in 0..system.size() {
            assert!(
                (system.particles().position[i] - reference.particles().position[i]).norm() < 1e-10
            );
            assert!(
                (system.particles().velocity[i] - reference.particles().velocity[i]).norm() < 1e-10
            );
        }
    }

    #[test]
    fn ideal_gas_volume_distribution_uses_molecule_count_and_pressure_work() {
        // Prospective regression: p(V) proportional to V^4 exp(-V/10),
        // Gamma(shape=5, scale=10). Broad fixed limits account for correlation.
        for seed in [1729, 104_729] {
            let mut system = System::with_cell(UnitCell::cubic(50.0_f64.cbrt()));
            for i in 0..4 {
                let mut atom =
                    Particle::with_position("Ar", Vector3D::new(f64::from(i) * 0.5, 0.1, 0.1));
                atom.mass = 40.0;
                system.add_molecule(Molecule::new(atom));
            }
            let mut sampler = ExperimentalMolecularMonteCarloBarostat::new(
                300.0,
                K_BOLTZMANN * 300.0 / 10.0,
                15.0,
                1,
                MolecularVolumeCoupling::Isotropic,
                seed,
            )
            .unwrap();
            sampler.setup(&system).unwrap();
            let (mut sum, mut squares) = (0.0, 0.0);
            for i in 0..105_000 {
                let _ = sampler.advance(&mut system).unwrap();
                if i >= 5000 {
                    let volume = system.volume();
                    sum += volume;
                    squares += volume * volume;
                }
            }
            let mean = sum / 100_000.0;
            let variance = squares / 100_000.0 - mean * mean;
            assert!((mean - 50.0).abs() < 2.5, "seed {seed}: mean {mean}");
            assert!((variance - 500.0).abs() < 75.0, "seed {seed}: variance {variance}");
        }
    }
}
