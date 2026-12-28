// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use gumol_core::consts::K_BOLTZMANN;
use gumol_core::System;

use rand::{self, RngCore, SeedableRng};
use rand_distr::{Distribution, Gamma, Normal};

use crate::velocities;

/// Trait for thermostat algorithms some parameters in a system during a simulation.
pub trait Thermostat {
    /// Canonical target temperature when the algorithm supports molecular NPT
    /// trials. This capability does not qualify a complete trajectory ensemble.
    fn canonical_temperature(&self) -> Option<f64> {
        None
    }
    /// Function called once at the beginning of the simulation, which allow
    /// for some setup of the thermostat algorithm if needed.
    fn setup(&mut self, _: &System) {}

    /// Main thermostating function. THis should update the system velocities
    /// in some way to produce constant temperature
    fn apply(&mut self, system: &mut System);

    /// Whether this thermostat implements uniform scalar velocity rescaling via
    /// [`Self::compute_velocity_scale_factor`] for GPU-resident integration.
    fn supports_velocity_scale_factor(&self) -> bool {
        false
    }

    /// Compute the uniform velocity rescaling factor `alpha` from instantaneous
    /// `kinetic_energy` and `dof` (advancing any internal RNG state identically
    /// to [`Self::apply`]). Returns `None` if unsupported.
    fn compute_velocity_scale_factor(&mut self, _kinetic_energy: f64, _dof: usize) -> Option<f64> {
        None
    }

    /// Capture the CSVR random stream when supported by this thermostat.
    fn csvr_random_state(&self) -> Result<CSVRRandomState, &'static str> {
        Err("thermostat does not expose a CSVR random stream")
    }

    /// Restore a CSVR random stream when supported by this thermostat.
    fn restore_csvr_random_state(&mut self, _state: &CSVRRandomState) -> Result<(), &'static str> {
        Err("thermostat does not expose a CSVR random stream")
    }

    /// Function called once at the end of the simulation.
    fn finish(&mut self, _: &System) {}
}

/// Velocity rescaling thermostat.
///
/// This algorithm controls the temperature by rescaling all the velocities when
/// the temperature differs exceedingly from the desired temperature. A
/// tolerance parameter prevent this algorithm from running too often: if
/// tolerance is 10K and the target temperature is 300K, the algorithm will only
/// run if the instant temperature is below 290K or above 310K.
///
/// **WARNING**: This thermostat does NOT produces a NVT or NPT ensemble. It
/// will not even produce correct average temperature, except if the rescaling
/// is done at every step. It can It can still be usefull in the equilibration
/// of a system at a given temperature before an actual simulation. A good
/// alternative is the CSVR thermostat, which produces correct ensemble.
pub struct RescaleThermostat {
    /// Target temperature
    temperature: f64,
    /// Tolerance in temperature
    tol: f64,
}

impl RescaleThermostat {
    /// Create a new `RescaleThermostat` acting at temperature `temperature`, with a
    /// tolerance of `5% * temperature`.
    pub fn new(temperature: f64) -> RescaleThermostat {
        assert!(temperature >= 0.0, "The temperature must be positive in thermostats.");
        let tol = 0.05 * temperature;
        RescaleThermostat::with_tolerance(temperature, tol)
    }

    /// Create a new `RescaleThermostat` acting at temperature `T`, with a
    /// tolerance of `tol`. For rescaling all the steps, use `tol = 0`.
    pub fn with_tolerance(temperature: f64, tol: f64) -> RescaleThermostat {
        RescaleThermostat {
            temperature: temperature,
            tol: tol,
        }
    }
}

impl Thermostat for RescaleThermostat {
    fn apply(&mut self, system: &mut System) {
        let instant_temperature = system.temperature();
        if f64::abs(instant_temperature - self.temperature) > self.tol {
            velocities::scale(system, self.temperature);
        }
    }
}

/// Berendsen (or weak coupling) thermostat.
///
/// The Berendsen thermostat sets the simulation temperature by exponentially
/// relaxing to a desired temperature. A more complete description of this
/// algorithm can be found in the original article [1].
///
/// **WARNING**: This thermostat does NOT produces a reliable NVT or NPT
/// ensemble (See [2]). While it produces correct average temperature, it does
/// not reproduce the fluctuations of said temperature. It can still be usefull,
/// especialy for the equilibration part of a simulation. Good alternatives
/// include the CSVR or Nosé-Hoover thermostats (not yet implemented in gumol),
/// which produce correct ensembles.
///
/// [1] Berendsen et al. J. Chem Phys 81, 3684 (1984); doi: 10.1063/1.448118
///
/// [2] Braun et al. J. Chem. Theo. Comp. 14, 10 (2018) doi: 10.1021/acs.jctc
pub struct BerendsenThermostat {
    /// Target temperature
    temperature: f64,
    /// Timestep of the thermostat, expressed as a multiplicative factor of the
    /// integrator timestep.
    tau: f64,
}

impl BerendsenThermostat {
    /// Create a new `BerendsenThermostat` acting at the given `temperature`,
    /// with a timestep of `tau` times the integrator timestep.
    pub fn new(temperature: f64, tau: f64) -> BerendsenThermostat {
        assert!(temperature >= 0.0, "The temperature must be positive in thermostats.");
        assert!(tau >= 1.0, "The timestep must be larger than 1 in berendsen thermostat.");
        BerendsenThermostat {
            temperature: temperature,
            tau: tau,
        }
    }

    /// Apply the explicit reference-bounded variant for an experimental
    /// synchronized pressure-coupling diagnostic. The ordinary thermostat
    /// remains uncapped.
    pub(crate) fn apply_reference_bounded(&self, system: &mut System) -> Result<(), String> {
        let temperature = system.temperature();
        if !temperature.is_finite()
            || temperature < 1e-10
            || !self.temperature.is_finite()
            || !self.tau.is_finite()
        {
            return Err("invalid reference-bounded thermostat state".into());
        }
        let factor = (1.0 + (self.temperature / temperature - 1.0) / self.tau).sqrt();
        if !factor.is_finite() {
            return Err("invalid reference-bounded thermostat scale".into());
        }
        let factor = factor.clamp(0.8, 1.25);
        for velocity in system.velocities_mut() {
            *velocity *= factor;
        }
        Ok(())
    }
}

impl Thermostat for BerendsenThermostat {
    fn supports_velocity_scale_factor(&self) -> bool {
        true
    }

    fn compute_velocity_scale_factor(&mut self, kinetic_energy: f64, dof: usize) -> Option<f64> {
        let dof = dof as f64;
        if dof < 1.0 {
            return Some(1.0);
        }
        let instant_temperature = 2.0 * kinetic_energy / (dof * K_BOLTZMANN);
        if instant_temperature < 1e-10 {
            return Some(1.0);
        }
        Some(f64::sqrt(1.0 + (self.temperature / instant_temperature - 1.0) / self.tau))
    }

    fn apply(&mut self, system: &mut System) {
        let instant_temperature = system.temperature();
        // Avoid SIGFPE (division by zero) when instant_temperature is near zero
        if instant_temperature < 1e-10 {
            return;
        }
        let factor = f64::sqrt(1.0 + (self.temperature / instant_temperature - 1.0) / self.tau);
        for velocity in system.velocities_mut() {
            *velocity *= factor;
        }
    }
}

enum ThermostatRng {
    BuiltIn(rand_xorshift::XorShiftRng),
    External(Box<dyn RngCore>),
}

impl RngCore for ThermostatRng {
    fn next_u32(&mut self) -> u32 {
        match self {
            Self::BuiltIn(rng) => rng.next_u32(),
            Self::External(rng) => rng.next_u32(),
        }
    }
    fn next_u64(&mut self) -> u64 {
        match self {
            Self::BuiltIn(rng) => rng.next_u64(),
            Self::External(rng) => rng.next_u64(),
        }
    }
    fn fill_bytes(&mut self, dest: &mut [u8]) {
        match self {
            Self::BuiltIn(rng) => rng.fill_bytes(dest),
            Self::External(rng) => rng.fill_bytes(dest),
        }
    }
    fn try_fill_bytes(&mut self, dest: &mut [u8]) -> Result<(), rand::Error> {
        match self {
            Self::BuiltIn(rng) => rng.try_fill_bytes(dest),
            Self::External(rng) => rng.try_fill_bytes(dest),
        }
    }
}

/// Random stream state only; this is not a complete simulation checkpoint.
#[derive(Clone)]
pub struct CSVRRandomState {
    rng: rand_xorshift::XorShiftRng,
    target_kinetic_per_dof: f64,
    tau: f64,
}

impl CSVRRandomState {
    /// Encode a versioned representation of the built-in random stream.
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({"version": 1, "algorithm": "rand_xorshift-0.3.0", "state": self.rng,
            "target_kinetic_per_dof_bits": format!("{:016x}", self.target_kinetic_per_dof.to_bits()),
            "tau_bits": format!("{:016x}", self.tau.to_bits())})
    }

    /// Decode a saved state, rejecting unknown formats and the all-zero state.
    pub fn from_json(value: &serde_json::Value) -> Result<Self, String> {
        let root = value.as_object().ok_or("CSVR random state must be an object")?;
        if root.len() != 5
            || root.get("version").and_then(serde_json::Value::as_u64) != Some(1)
            || root.get("algorithm").and_then(serde_json::Value::as_str)
                != Some("rand_xorshift-0.3.0")
        {
            return Err("unsupported CSVR random state format".into());
        }
        let state = root
            .get("state")
            .and_then(serde_json::Value::as_object)
            .ok_or("CSVR generator state must be an object")?;
        if state.len() != 4 {
            return Err("invalid CSVR generator state".into());
        }
        let words: Option<Vec<u64>> = ["x", "y", "z", "w"]
            .iter()
            .map(|key| state.get(*key).and_then(serde_json::Value::as_u64))
            .collect();
        let words = words.ok_or("invalid CSVR generator words")?;
        if words.iter().any(|&word| word > u64::from(u32::MAX))
            || words.iter().all(|&word| word == 0)
        {
            return Err("invalid CSVR generator words".into());
        }
        let read_float = |key: &str| -> Result<f64, String> {
            let text = root
                .get(key)
                .and_then(serde_json::Value::as_str)
                .ok_or_else(|| format!("missing CSVR setting {key}"))?;
            if text.len() != 16 {
                return Err(format!("invalid CSVR setting {key}"));
            }
            let bits =
                u64::from_str_radix(text, 16).map_err(|_| format!("invalid CSVR setting {key}"))?;
            Ok(f64::from_bits(bits))
        };
        let target_kinetic_per_dof = read_float("target_kinetic_per_dof_bits")?;
        let tau = read_float("tau_bits")?;
        if !target_kinetic_per_dof.is_finite()
            || target_kinetic_per_dof < 0.0
            || !tau.is_finite()
            || tau < 1.0
        {
            return Err("invalid CSVR thermostat settings".into());
        }
        let rng = serde_json::from_value(root["state"].clone()).map_err(|err| err.to_string())?;
        Ok(Self {
            rng,
            target_kinetic_per_dof,
            tau,
        })
    }
}

/// A thermostat using the Canonical Sampling Through Velocities Rescaling
/// algorithm.
///
/// This algorithm combines relaxation toward the target temperature with
/// stochastic sampling of the NVT kinetic-energy distribution.
///
/// Bussi et al. J. Chem. Phys. 126, 014101 (2007), doi: 10.1063/1.2408420.
pub struct CSVRThermostat {
    /// Target kinetic energy for the system, per degree of freedom
    target_kinetic_per_dof: f64,
    /// Timestep of the thermostat, expressed as a multiplicative factor of the
    /// integrator timestep.
    tau: f64,
    /// Random number generator for the stochatsic propagation of kinetic energy
    rng: ThermostatRng,
    /// normal (i.e. gaussian) distribution
    normal: Normal<f64>,
    /// Cached gamma distribution, keyed by its integer shape parameter. The
    /// shape only depends on the number of degrees of freedom, which is
    /// constant for a given system, so this avoids re-creating the
    /// distribution on every thermostat application.
    gamma: Option<(usize, Gamma<f64>)>,
}

impl CSVRThermostat {
    /// Create a new `CSVRThermostat` enforcing the given `temperature`, with a
    /// timestep of `tau` times the integrator timestep.
    pub fn new(temperature: f64, tau: f64) -> CSVRThermostat {
        let rng = rand_xorshift::XorShiftRng::from_seed([
            0xeb, 0xa8, 0xe4, 0x29, 0xca, 0x60, 0x44, 0xb0, 0xd3, 0x77, 0xc6, 0xa0, 0x21, 0x71,
            0x37, 0xf7,
        ]);
        return CSVRThermostat::with_rng(temperature, tau, ThermostatRng::BuiltIn(rng));
    }

    /// Create a thermostat with an explicitly seeded random stream.
    /// Use a distinct seed for each independently seeded replica.
    pub fn with_seed(temperature: f64, tau: f64, seed: u64) -> CSVRThermostat {
        let rng = rand_xorshift::XorShiftRng::seed_from_u64(seed);
        CSVRThermostat::with_rng(temperature, tau, ThermostatRng::BuiltIn(rng))
    }

    /// Create a new `CSVRThermostat` enforcing the given `temperature`, with a
    /// timestep of `tau` times the integrator timestep, using the given `rng`
    /// when generating random noise.
    pub fn from_rng(temperature: f64, tau: f64, rng: Box<dyn RngCore>) -> CSVRThermostat {
        Self::with_rng(temperature, tau, ThermostatRng::External(rng))
    }

    fn with_rng(temperature: f64, tau: f64, rng: ThermostatRng) -> CSVRThermostat {
        assert!(temperature >= 0.0, "The temperature must be positive in thermostats.");
        assert!(tau >= 1.0, "The timestep must be larger than 1 in CSVR thermostat.");
        CSVRThermostat {
            target_kinetic_per_dof: K_BOLTZMANN * temperature / 2.0,
            tau: tau,
            rng: rng,
            normal: Normal::new(0.0, 1.0).expect("bad normal distribution"),
            gamma: None,
        }
    }

    /// Capture only the built-in random stream. External generators cannot be captured.
    pub fn random_state(&self) -> Result<CSVRRandomState, &'static str> {
        if !self.target_kinetic_per_dof.is_finite() || !self.tau.is_finite() {
            return Err("non-finite CSVR settings cannot be checkpointed");
        }
        match &self.rng {
            ThermostatRng::BuiltIn(rng) => Ok(CSVRRandomState {
                rng: rng.clone(),
                target_kinetic_per_dof: self.target_kinetic_per_dof,
                tau: self.tau,
            }),
            ThermostatRng::External(_) => {
                Err("external CSVR random generator is not checkpointable")
            }
        }
    }

    /// Restore only the random stream after checking the saved thermostat settings.
    /// Simulation, integrator and output state must be restored separately.
    pub fn restore_random_state(&mut self, state: &CSVRRandomState) -> Result<(), &'static str> {
        if self.target_kinetic_per_dof.to_bits() != state.target_kinetic_per_dof.to_bits()
            || self.tau.to_bits() != state.tau.to_bits()
        {
            return Err("CSVR thermostat settings do not match saved state");
        }
        match &mut self.rng {
            ThermostatRng::BuiltIn(rng) => {
                *rng = state.rng.clone();
                Ok(())
            }
            ThermostatRng::External(_) => {
                Err("external CSVR random generator is not checkpointable")
            }
        }
    }

    /// Get the cached gamma distribution with the given `shape`, re-creating
    /// it only when the shape changed.
    fn gamma_with_shape(&mut self, shape: usize) -> Gamma<f64> {
        match self.gamma {
            Some((cached_shape, gamma)) if cached_shape == shape => gamma,
            _ => {
                let gamma = Gamma::new(shape as f64, 1.0).expect("bad gamma distribution");
                self.gamma = Some((shape, gamma));
                gamma
            }
        }
    }

    /// Get the sum of n independent gaussian noises squared, i.e. the Wiener
    /// noise in equation 4 of Bussi2007.
    ///
    /// This functions returns two values: a single gaussian noise and the sum
    /// of n squared gaussian noises.
    fn sum_noises(&mut self, n: usize) -> (f64, f64) {
        if n == 0 {
            return (self.normal.sample(&mut self.rng), 0.0);
        } else if n == 1 {
            let rr = self.normal.sample(&mut self.rng);
            let independent = self.normal.sample(&mut self.rng);
            return (rr, independent * independent);
        }

        let rr = self.normal.sample(&mut self.rng);
        if n.is_multiple_of(2) {
            let gamma = self.gamma_with_shape(n / 2);
            return (rr, 2.0 * gamma.sample(&mut self.rng));
        } else {
            let gamma = self.gamma_with_shape((n - 1) / 2);
            let independent = self.normal.sample(&mut self.rng);
            let wiener = 2.0 * gamma.sample(&mut self.rng) + independent * independent;
            return (rr, wiener);
        }
    }
}

impl Thermostat for CSVRThermostat {
    fn canonical_temperature(&self) -> Option<f64> {
        Some(2.0 * self.target_kinetic_per_dof / K_BOLTZMANN)
    }
    fn csvr_random_state(&self) -> Result<CSVRRandomState, &'static str> {
        self.random_state()
    }

    fn restore_csvr_random_state(&mut self, state: &CSVRRandomState) -> Result<(), &'static str> {
        self.restore_random_state(state)
    }

    fn supports_velocity_scale_factor(&self) -> bool {
        true
    }

    fn compute_velocity_scale_factor(&mut self, kinetic: f64, dof: usize) -> Option<f64> {
        if kinetic < 1e-10 {
            return Some(1.0);
        }
        let kinetic_factor = self.target_kinetic_per_dof / kinetic;
        let exp_1 = f64::exp(-1.0 / self.tau);
        let exp_2 = (1.0 - exp_1) * kinetic_factor;

        let (gauss, wiener) = self.sum_noises(dof - 1);

        let scale =
            exp_1 + exp_2 * (gauss * gauss + wiener) + 2.0 * gauss * f64::sqrt(exp_1 * exp_2);
        let sign = if exp_2 > 0.0 && gauss + (exp_1 / exp_2).sqrt() < 0.0 {
            -1.0
        } else {
            1.0
        };
        Some(sign * f64::sqrt(scale.max(0.0)))
    }

    fn apply(&mut self, system: &mut System) {
        let kinetic = system.kinetic_energy();
        let dof = system.degrees_of_freedom();
        let Some(alpha) = self.compute_velocity_scale_factor(kinetic, dof) else {
            return;
        };
        if alpha.to_bits() == 1.0_f64.to_bits() && kinetic < 1e-10 {
            return;
        }
        for velocity in system.velocities_mut() {
            *velocity *= alpha;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // The actual thermostat code is tested in gumol-sim/tests/thermostats.rs

    #[test]
    fn csvr_random_state_roundtrip_preserves_draws_and_rejects_bad_input() {
        let mut first = CSVRThermostat::with_seed(300.0, 100.0, 41);
        for n in [0, 1, 2, 9, 100] {
            let _ = first.sum_noises(n);
        }
        let json = first.random_state().unwrap().to_json();
        let persisted = serde_json::to_string(&json).unwrap();
        let restored =
            CSVRRandomState::from_json(&serde_json::from_str(&persisted).unwrap()).unwrap();
        let mut resumed = CSVRThermostat::with_seed(300.0, 100.0, 999);
        resumed.restore_random_state(&restored).unwrap();
        let mut wrong_temperature = CSVRThermostat::with_seed(310.0, 100.0, 999);
        assert!(wrong_temperature.restore_random_state(&restored).is_err());
        let mut wrong_tau = CSVRThermostat::with_seed(300.0, 200.0, 999);
        assert!(wrong_tau.restore_random_state(&restored).is_err());
        for n in [0, 1, 2, 9, 100, 5, 1] {
            assert_eq!(first.sum_noises(n), resumed.sum_noises(n));
        }
        let mut invalid = json.clone();
        invalid["version"] = serde_json::json!(2);
        assert!(CSVRRandomState::from_json(&invalid).is_err());
        let mut invalid = json.clone();
        invalid["state"] = serde_json::json!({"x": 0, "y": 0, "z": 0, "w": 0});
        assert!(CSVRRandomState::from_json(&invalid).is_err());
        let mut invalid = json.clone();
        invalid["tau_bits"] = serde_json::json!("7ff0000000000000");
        assert!(CSVRRandomState::from_json(&invalid).is_err());
        let mut invalid = json;
        invalid["state"]["x"] = serde_json::json!(u64::from(u32::MAX) + 1);
        assert!(CSVRRandomState::from_json(&invalid).is_err());
    }

    #[test]
    fn csvr_legacy_stream_is_unchanged_and_external_rng_cannot_be_snapshotted() {
        let seed = [
            0xeb, 0xa8, 0xe4, 0x29, 0xca, 0x60, 0x44, 0xb0, 0xd3, 0x77, 0xc6, 0xa0, 0x21, 0x71,
            0x37, 0xf7,
        ];
        let mut builtin = CSVRThermostat::new(300.0, 100.0);
        let mut external = CSVRThermostat::from_rng(
            300.0,
            100.0,
            Box::new(rand_xorshift::XorShiftRng::from_seed(seed)),
        );
        for n in [0, 1, 2, 9, 100] {
            assert_eq!(builtin.sum_noises(n), external.sum_noises(n));
        }
        assert!(external.random_state().is_err());
        assert!(external.restore_random_state(&builtin.random_state().unwrap()).is_err());
    }

    #[test]
    fn csvr_random_state_resumes_identical_velocity_scaling() {
        use gumol_core::{Molecule, Particle};
        let mut system = System::new();
        for velocity in [[0.01, 0.02, 0.03], [-0.02, 0.03, 0.01]] {
            let mut particle = Particle::new("Ar");
            particle.velocity = velocity.into();
            system.add_molecule(Molecule::new(particle));
        }
        let mut original = CSVRThermostat::with_seed(300.0, 100.0, 17);
        for _ in 0..10 {
            original.apply(&mut system);
        }
        let encoded = original.random_state().unwrap().to_json();
        let mut restored = CSVRThermostat::with_seed(300.0, 100.0, 99);
        restored
            .restore_random_state(&CSVRRandomState::from_json(&encoded).unwrap())
            .unwrap();
        let mut restored_system = system.clone();
        for _ in 0..50 {
            original.apply(&mut system);
            restored.apply(&mut restored_system);
            assert_eq!(system.particles().velocity, restored_system.particles().velocity);
        }
    }

    #[test]
    fn csvr_seed_selects_reproducible_distinct_streams() {
        let mut first = CSVRThermostat::with_seed(300.0, 100.0, 17);
        let mut repeat = CSVRThermostat::with_seed(300.0, 100.0, 17);
        let mut other = CSVRThermostat::with_seed(300.0, 100.0, 18);
        let first_draws = (first.sum_noises(5), first.sum_noises(5));
        assert_eq!(first_draws, (repeat.sum_noises(5), repeat.sum_noises(5)));
        assert_ne!(first_draws, (other.sum_noises(5), other.sum_noises(5)));
    }

    #[test]
    #[should_panic(expected = "The temperature must be positive in thermostats.")]
    fn negative_temperature_rescale() {
        let _ = RescaleThermostat::new(-56.0);
    }

    #[test]
    #[should_panic(expected = "The temperature must be positive in thermostats.")]
    fn negative_temperature_berendsen() {
        let _ = BerendsenThermostat::new(-56.0, 1000.0);
    }

    #[test]
    #[should_panic(expected = "The timestep must be larger than 1 in berendsen thermostat.")]
    fn negative_timestep_berendsen() {
        let _ = BerendsenThermostat::new(56.0, -2.0);
    }

    #[test]
    #[should_panic(expected = "The timestep must be larger than 1 in berendsen thermostat.")]
    fn too_small_timestep_berendsen() {
        let _ = BerendsenThermostat::new(56.0, 0.3);
    }

    #[test]
    #[should_panic(expected = "The temperature must be positive in thermostats.")]
    fn negative_temperature_csvr() {
        let _ = CSVRThermostat::new(-56.0, 1000.0);
    }

    #[test]
    #[should_panic(expected = "The timestep must be larger than 1 in CSVR thermostat.")]
    fn negative_timestep_csvr() {
        let _ = CSVRThermostat::new(56.0, -2.0);
    }

    #[test]
    #[should_panic(expected = "The timestep must be larger than 1 in CSVR thermostat.")]
    fn too_small_timestep_csvr() {
        let _ = CSVRThermostat::new(56.0, 0.3);
    }
}
