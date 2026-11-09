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
/// and a canonical thermostat at the same temperature. It has no restart API.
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

    pub(super) fn setup(&mut self, system: &System) -> Result<(), String> {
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
        for seed in [1729, 104729] {
            let mut system = System::with_cell(UnitCell::cubic(50.0_f64.cbrt()));
            for i in 0..4 {
                let mut atom =
                    Particle::with_position("Ar", Vector3D::new(i as f64 * 0.5, 0.1, 0.1));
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
