// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! A limited, read-only Amber reconstruction boundary for recovery diagnostics.

use gumol_core::{units, CellShape, DegreesOfFreedom, Matrix3, System, Trajectory};
use gumol_sim::md::{
    CSVRThermostat, ConstraintPolicy, ExperimentalSynchronizedBarostat, Integrator, Thermostat,
    VelocityVerlet,
};
use gumol_sim::recovery::UnconstrainedMdBundle;
use gumol_sim::{BoltzmannVelocities, InitVelocities};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::amber::{read_amber_with_dispersion, validate_recovery_amber_finite};
use crate::{AmberCoulomb, AmberOptions, Error};

/// Versioned identity of exact Amber topology and coordinate bytes and import settings.
///
/// This recipe is not authenticated and does not establish scientific validity.
/// Its author must independently establish that these bytes and settings are the
/// intended inputs. The identity does not identify the executable or runtime.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AmberSystemRecipe {
    version: u8,
    topology_sha256: String,
    coordinates_sha256: String,
    #[serde(deserialize_with = "required_cutoff")]
    cutoff_bits: Option<String>,
    coulomb: String,
    ewald_accuracy_bits: String,
    pme_spacing_bits: String,
    dispersion_correction: bool,
}

/// A freshly reconstructed Amber system held behind an immutable API.
///
/// This wrapper permits inspection and diagnostic bundle checks. It does not
/// expose a mutable system, run a simulation, restore a checkpoint or establish
/// that an earlier simulation used these settings. Clones made from `system()`
/// are outside this boundary and carry no verified-mutation guarantee.
pub struct VerifiedAmberSystem {
    system: System,
    recipe_sha256: String,
    coulomb: String,
    recipe: AmberSystemRecipe,
}

/// Maximum particle count for the bounded diagnostic session.
pub const AMBER_DIAGNOSTIC_MAX_ATOMS: usize = 128;
/// Maximum total integration steps for the bounded diagnostic session.
pub const AMBER_DIAGNOSTIC_MAX_STEPS: u64 = 10_000;
/// Maximum atoms in the separately opted-in larger variable-cell smoke profile.
pub const AMBER_VARIABLE_SMOKE_MAX_ATOMS: usize = 40_000;
/// Maximum steps in the larger variable-cell smoke profile.
pub const AMBER_VARIABLE_SMOKE_MAX_STEPS: u64 = 4;
/// Maximum atom-count multiplied by completed steps in the larger smoke profile.
pub const AMBER_VARIABLE_SMOKE_MAX_PARTICLE_STEPS: u64 = 80_000;
/// Experimental pressure relaxation time in femtoseconds, not a production setting.
pub const EXPERIMENTAL_VARIABLE_TAU_FS: f64 = 1300.0;
/// Experimental compressibility in inverse bar, not a production setting.
pub const EXPERIMENTAL_VARIABLE_COMPRESSIBILITY_PER_BAR: f64 = 0.003;
/// Experimental lateral target pressure in bar, not a production setting.
pub const EXPERIMENTAL_VARIABLE_LATERAL_BAR: f64 = 110.0;
/// Experimental normal target pressure in bar, not a production setting.
pub const EXPERIMENTAL_VARIABLE_NORMAL_BAR: f64 = 90.0;

/// Explicit settings for a fresh, unconstrained Amber diagnostic run.
#[derive(Clone, Copy, Debug)]
pub struct DiagnosticMdSettings {
    /// Fixed integration timestep in femtoseconds.
    pub timestep_fs: f64,
    /// CSVR target temperature in kelvin.
    pub temperature_kelvin: f64,
    /// CSVR relaxation time measured in integration steps; at least one.
    pub thermostat_tau_steps: f64,
    /// Seed for the built-in CSVR random stream.
    pub thermostat_seed: u64,
}

/// Owns a restricted fresh Amber diagnostic run through component capture.
///
/// No mutable system, integrator or thermostat access is exposed. This is not
/// a study runner, a checkpoint/resume interface or a scientific validation.
/// It accepts at most [`AMBER_DIAGNOSTIC_MAX_ATOMS`] atoms and
/// [`AMBER_DIAGNOSTIC_MAX_STEPS`] total steps, without constraints, controls,
/// a GPU provider or PME. The caller supplies the input-bundle digest;
/// its origin is not checked here. The run starts its own clock at zero and
/// uses either the Amber coordinates' velocities or the explicitly seeded
/// Boltzmann initializer selected at construction.
/// A panic or non-finite state during stepping invalidates the session.
///
/// ```compile_fail
/// use gumol_input::AmberDiagnosticSession;
/// #[allow(dead_code)]
/// fn change_force_field(session: &mut AmberDiagnosticSession) {
///     let _ = &mut session.system;
/// }
/// ```
pub struct AmberDiagnosticSession {
    system: System,
    integrator: VelocityVerlet,
    thermostat: CSVRThermostat,
    settings: DiagnosticMdSettings,
    recipe_sha256: String,
    input_bundle_sha256: String,
    failed: bool,
}

/// Bounded research-only Amber session with experimental constrained pressure coupling.
///
/// It owns all mutable simulation components. Its capture is diagnostic data,
/// not a checkpoint, authenticated attestation or production validation.
pub struct ExperimentalAmberVariableSession {
    system: System,
    integrator: ExperimentalSynchronizedBarostat,
    thermostat: CSVRThermostat,
    settings: DiagnosticMdSettings,
    recipe_sha256: String,
    input_bundle_sha256: String,
    larger_smoke: bool,
    failed: bool,
}

/// Check the Amber coordinate header and the larger smoke profile's work budget.
///
/// The complete Amber files still require normal parsing and validation. This
/// inexpensive preflight is not a wall-time or memory guarantee.
pub fn validate_amber_variable_smoke_budget(
    coordinates: &[u8],
    steps: u64,
) -> Result<usize, Error> {
    let text = std::str::from_utf8(coordinates)
        .map_err(|_| Error::from("Amber coordinates are not UTF-8"))?;
    let atoms = text
        .lines()
        .nth(1)
        .and_then(|line| line.split_whitespace().next())
        .and_then(|value| value.parse::<usize>().ok())
        .ok_or_else(|| Error::from("invalid Amber coordinate atom count"))?;
    if atoms == 0 || atoms > AMBER_VARIABLE_SMOKE_MAX_ATOMS {
        return Err(Error::from("larger variable-cell smoke atom limit exceeded"));
    }
    if steps == 0 || steps > AMBER_VARIABLE_SMOKE_MAX_STEPS {
        return Err(Error::from("larger variable-cell smoke step limit exceeded"));
    }
    let work = u64::try_from(atoms)
        .ok()
        .and_then(|n| n.checked_mul(steps))
        .ok_or_else(|| Error::from("larger variable-cell smoke work budget overflow"))?;
    if work > AMBER_VARIABLE_SMOKE_MAX_PARTICLE_STEPS {
        return Err(Error::from("larger variable-cell smoke particle-step budget exceeded"));
    }
    Ok(atoms)
}

/// In-memory evidence that a diagnostic bundle came from a controlled session.
///
/// This type has no public constructor or deserializer. Its underlying bundle
/// can be serialized, but this in-memory provenance is not preserved or
/// authenticated across serialization. It is not a complete checkpoint.
///
/// ```compile_fail
/// use gumol_input::{AmberDiagnosticCapture, DiagnosticMdSettings};
/// use gumol_sim::recovery::UnconstrainedMdBundle;
/// #[allow(dead_code)]
/// fn forge(bundle: UnconstrainedMdBundle, settings: DiagnosticMdSettings) {
///     let _ = AmberDiagnosticCapture { bundle, settings, recipe_sha256: String::new() };
/// }
/// ```
pub struct AmberDiagnosticCapture {
    bundle: UnconstrainedMdBundle,
    settings: DiagnosticMdSettings,
    recipe_sha256: String,
}

impl AmberDiagnosticCapture {
    /// Borrow the diagnostic bundle. The source guarantee is lost if it is
    /// serialized and later read as a standalone bundle.
    pub fn bundle(&self) -> &UnconstrainedMdBundle {
        &self.bundle
    }

    /// Recipe identity of the controlled session.
    pub fn recipe_sha256(&self) -> &str {
        &self.recipe_sha256
    }

    /// Settings fixed at session construction.
    pub fn settings(&self) -> DiagnosticMdSettings {
        self.settings
    }
}

fn required_cutoff<'de, D>(deserializer: D) -> Result<Option<String>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    Option::<String>::deserialize(deserializer)
}

fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn is_digest(text: &str) -> bool {
    text.len() == 64
        && text.bytes().all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}

fn encode(value: f64) -> String {
    format!("{:016x}", value.to_bits())
}

fn positive_float(text: &str, field: &str) -> Result<f64, Error> {
    if text.len() != 16
        || !text.bytes().all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        return Err(Error::from(format!("invalid Amber recipe {field} encoding")));
    }
    let bits = u64::from_str_radix(text, 16)
        .map_err(|_| Error::from(format!("invalid Amber recipe {field} encoding")))?;
    let value = f64::from_bits(bits);
    if !value.is_finite() || value <= 0.0 {
        return Err(Error::from(format!("Amber recipe {field} must be finite and positive")));
    }
    Ok(value)
}

impl AmberSystemRecipe {
    /// Create a recipe from exact source bytes and explicit Amber import options.
    pub fn from_sources(
        topology: &[u8],
        coordinates: &[u8],
        options: &AmberOptions,
        dispersion_correction: bool,
    ) -> Result<Self, Error> {
        let coulomb = match options.coulomb {
            AmberCoulomb::Ewald => "ewald",
            #[cfg(feature = "pme")]
            AmberCoulomb::Pme => "pme",
        };
        let recipe = Self {
            version: 1,
            topology_sha256: digest(topology),
            coordinates_sha256: digest(coordinates),
            cutoff_bits: options.cutoff.map(encode),
            coulomb: coulomb.into(),
            ewald_accuracy_bits: encode(options.ewald_accuracy),
            pme_spacing_bits: encode(options.pme_spacing),
            dispersion_correction,
        };
        let _ = recipe.options()?;
        Ok(recipe)
    }

    fn options(&self) -> Result<AmberOptions, Error> {
        if self.version != 1
            || !is_digest(&self.topology_sha256)
            || !is_digest(&self.coordinates_sha256)
        {
            return Err(Error::from("invalid Amber recipe version or digest"));
        }
        let coulomb = match self.coulomb.as_str() {
            "ewald" => AmberCoulomb::Ewald,
            #[cfg(feature = "pme")]
            "pme" => AmberCoulomb::Pme,
            #[cfg(not(feature = "pme"))]
            "pme" => return Err(Error::from("Amber recipe requires the pme feature")),
            _ => return Err(Error::from("unsupported Amber recipe Coulomb solver")),
        };
        Ok(AmberOptions {
            cutoff: self
                .cutoff_bits
                .as_deref()
                .map(|bits| positive_float(bits, "cutoff"))
                .transpose()?,
            coulomb,
            ewald_accuracy: positive_float(&self.ewald_accuracy_bits, "Ewald accuracy")?,
            pme_spacing: positive_float(&self.pme_spacing_bits, "PME spacing")?,
        })
    }

    /// Serialize the versioned recipe.
    pub fn to_json(&self) -> Result<String, Error> {
        let _ = self.options()?;
        serde_json::to_string(self).map_err(|error| Error::from(error.to_string()))
    }

    /// Parse a recipe, rejecting unknown fields, unsupported features and invalid values.
    pub fn from_json(text: &str) -> Result<Self, Error> {
        let recipe: Self =
            serde_json::from_str(text).map_err(|error| Error::from(error.to_string()))?;
        let _ = recipe.options()?;
        Ok(recipe)
    }

    /// Return the SHA-256 identity of the canonical version 1 recipe.
    pub fn sha256(&self) -> Result<String, Error> {
        let json = self.to_json()?;
        let mut hash = Sha256::new();
        hash.update(b"gumol-amber-system-recipe-v1\0");
        hash.update((json.len() as u64).to_le_bytes());
        hash.update(json.as_bytes());
        Ok(format!("{:x}", hash.finalize()))
    }

    /// Rebuild a read-only system only if both byte sequences match the recipe.
    ///
    /// The parser consumes these in-memory bytes, so later file changes cannot
    /// change this reconstruction. This does not validate the force field or
    /// authenticate the recipe. Errors and unwinding parser panics are reported
    /// as errors; process aborts are outside this API's control.
    pub fn reconstruct(
        &self,
        topology: &[u8],
        coordinates: &[u8],
    ) -> Result<VerifiedAmberSystem, Error> {
        let options = self.options()?;
        if digest(topology) != self.topology_sha256
            || digest(coordinates) != self.coordinates_sha256
        {
            return Err(Error::from("Amber source bytes differ from recipe"));
        }
        let topology = std::str::from_utf8(topology)
            .map_err(|_| Error::from("Amber topology is not UTF-8"))?;
        let coordinates = std::str::from_utf8(coordinates)
            .map_err(|_| Error::from("Amber coordinates are not UTF-8"))?;
        let system = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            validate_recovery_amber_finite(topology, coordinates)?;
            let system = read_amber_with_dispersion(
                topology,
                coordinates,
                &options,
                self.dispersion_correction,
            )?;
            if !system.cell.is_infinite()
                && (!system.cell.volume().is_finite() || system.cell.volume() <= 0.0)
            {
                return Err(Error::from("Amber cell must have finite positive volume"));
            }
            for particle in system.particles() {
                if !particle.mass.is_finite()
                    || *particle.mass < 0.0
                    || !particle.charge.is_finite()
                    || !particle.position.iter().all(|value| value.is_finite())
                    || !particle.velocity.iter().all(|value| value.is_finite())
                {
                    return Err(Error::from(
                        "Amber particle data must be finite and mass non-negative",
                    ));
                }
            }
            Ok(system)
        }))
        .map_err(|_| Error::from("Amber reconstruction panicked"))??;
        Ok(VerifiedAmberSystem {
            system,
            recipe_sha256: self.sha256()?,
            coulomb: self.coulomb.clone(),
            recipe: self.clone(),
        })
    }
}

impl VerifiedAmberSystem {
    /// Read-only access to the reconstructed system.
    pub fn system(&self) -> &System {
        &self.system
    }

    /// Identity of the recipe used to build this system.
    pub fn recipe_sha256(&self) -> &str {
        &self.recipe_sha256
    }

    /// Consume this fresh reconstruction into a bounded diagnostic session.
    ///
    /// The recipe re-verifies and reconstructs from the supplied bytes again,
    /// so the session does not reuse any previously exposed system or caches.
    /// The run starts at step and time zero, using the Amber input velocities.
    /// The input-bundle digest is a caller-provided label and is not verified
    /// against a run record. This cannot start from a checkpoint.
    pub fn into_diagnostic_session(
        self,
        topology: &[u8],
        coordinates: &[u8],
        settings: DiagnosticMdSettings,
        input_bundle_sha256: &str,
    ) -> Result<AmberDiagnosticSession, Error> {
        self.into_session(topology, coordinates, settings, input_bundle_sha256, None)
    }

    /// Start the bounded session with the normal seeded Boltzmann initializer.
    ///
    /// Initialization happens inside the owned session before integrator setup.
    /// The caller must verify the input-bundle label and seed against its record.
    pub fn into_seeded_diagnostic_session(
        self,
        topology: &[u8],
        coordinates: &[u8],
        settings: DiagnosticMdSettings,
        input_bundle_sha256: &str,
        velocity_temperature_kelvin: f64,
        velocity_seed: u64,
    ) -> Result<AmberDiagnosticSession, Error> {
        if !velocity_temperature_kelvin.is_finite() || velocity_temperature_kelvin <= 0.0 {
            return Err(Error::from(
                "velocity initialization temperature must be finite and positive",
            ));
        }
        self.into_session(
            topology,
            coordinates,
            settings,
            input_bundle_sha256,
            Some((velocity_temperature_kelvin, velocity_seed)),
        )
    }

    /// Start the explicitly experimental variable-cell diagnostic profile.
    ///
    /// Its fixed research pressure settings are 1.3 ps relaxation,
    /// 0.003 bar^-1 compressibility and lateral/normal targets 110/90 bar.
    /// They are not validated for a membrane or production simulation.
    pub fn into_experimental_variable_session(
        self,
        topology: &[u8],
        coordinates: &[u8],
        settings: DiagnosticMdSettings,
        input_bundle_sha256: &str,
        velocity_temperature_kelvin: f64,
        velocity_seed: u64,
    ) -> Result<ExperimentalAmberVariableSession, Error> {
        self.into_variable_session(
            topology,
            coordinates,
            settings,
            input_bundle_sha256,
            velocity_temperature_kelvin,
            velocity_seed,
            false,
        )
    }

    /// Start the separately bounded, larger variable-cell engineering smoke profile.
    /// Its pressure settings remain experimental and are not membrane validation.
    pub fn into_experimental_variable_smoke_session(
        self,
        topology: &[u8],
        coordinates: &[u8],
        settings: DiagnosticMdSettings,
        input_bundle_sha256: &str,
        velocity_temperature_kelvin: f64,
        velocity_seed: u64,
    ) -> Result<ExperimentalAmberVariableSession, Error> {
        self.into_variable_session(
            topology,
            coordinates,
            settings,
            input_bundle_sha256,
            velocity_temperature_kelvin,
            velocity_seed,
            true,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn into_variable_session(
        self,
        topology: &[u8],
        coordinates: &[u8],
        settings: DiagnosticMdSettings,
        input_bundle_sha256: &str,
        velocity_temperature_kelvin: f64,
        velocity_seed: u64,
        larger_smoke: bool,
    ) -> Result<ExperimentalAmberVariableSession, Error> {
        if !is_digest(input_bundle_sha256)
            || !settings.timestep_fs.is_finite()
            || settings.timestep_fs <= 0.0
            || !settings.temperature_kelvin.is_finite()
            || settings.temperature_kelvin <= 0.0
            || !settings.thermostat_tau_steps.is_finite()
            || settings.thermostat_tau_steps < 1.0
            || !velocity_temperature_kelvin.is_finite()
            || velocity_temperature_kelvin <= 0.0
        {
            return Err(Error::from("invalid experimental Amber diagnostic settings"));
        }
        if larger_smoke {
            let _ = validate_amber_variable_smoke_budget(coordinates, 1)?;
        }
        let recipe = self.recipe.clone();
        drop(self);
        let fresh = recipe.reconstruct(topology, coordinates)?;
        if fresh.system.size() == 0
            || fresh.system.size()
                > if larger_smoke {
                    AMBER_VARIABLE_SMOKE_MAX_ATOMS
                } else {
                    AMBER_DIAGNOSTIC_MAX_ATOMS
                }
            || fresh.system.cell.shape() != CellShape::Orthorhombic
            || fresh.coulomb != "ewald"
        {
            return Err(Error::from("experimental Amber system is outside supported limits"));
        }
        let mut system = fresh.system;
        let mut integrator = ExperimentalSynchronizedBarostat::new(
            settings.timestep_fs,
            EXPERIMENTAL_VARIABLE_TAU_FS / settings.timestep_fs,
            units::from(EXPERIMENTAL_VARIABLE_COMPRESSIBILITY_PER_BAR, "bar^-1")
                .map_err(|e| Error::from(e.to_string()))?,
            units::from(EXPERIMENTAL_VARIABLE_LATERAL_BAR, "bar")
                .map_err(|e| Error::from(e.to_string()))?,
            units::from(EXPERIMENTAL_VARIABLE_NORMAL_BAR, "bar")
                .map_err(|e| Error::from(e.to_string()))?,
        )
        .map_err(Error::from)?;
        let thermostat = CSVRThermostat::with_seed(
            settings.temperature_kelvin,
            settings.thermostat_tau_steps,
            settings.thermostat_seed,
        );
        let setup = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let mut initializer = BoltzmannVelocities::new(velocity_temperature_kelvin);
            initializer.seed(velocity_seed);
            initializer.init(&mut system);
            system.step = 0;
            system.set_simulation_time_fs(Some(0.0));
            system.simulated_temperature(None);
            system.check();
            system.update_neighbor_list();
            let frozen = VelocityVerlet::new(settings.timestep_fs)
                .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
                .constrained_degrees_of_freedom(&system);
            if frozen == 0 || frozen >= 3 * system.size() {
                return Err("invalid experimental constrained degrees of freedom".to_owned());
            }
            system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(frozen);
            integrator.setup(&mut system)?;
            if integrator.constrained_degrees_of_freedom(&system) != frozen {
                return Err("experimental constraint count changed during setup".to_owned());
            }
            Ok::<(), String>(())
        }))
        .map_err(|_| Error::from("experimental Amber setup panicked"))?;
        setup.map_err(Error::from)?;
        let session = ExperimentalAmberVariableSession {
            system,
            integrator,
            thermostat,
            settings,
            recipe_sha256: fresh.recipe_sha256,
            input_bundle_sha256: input_bundle_sha256.into(),
            larger_smoke,
            failed: false,
        };
        let _ = session.capture_json()?;
        Ok(session)
    }

    fn into_session(
        self,
        topology: &[u8],
        coordinates: &[u8],
        settings: DiagnosticMdSettings,
        input_bundle_sha256: &str,
        velocity_initialization: Option<(f64, u64)>,
    ) -> Result<AmberDiagnosticSession, Error> {
        if !is_digest(input_bundle_sha256) {
            return Err(Error::from("invalid diagnostic input-bundle digest"));
        }
        if !settings.timestep_fs.is_finite() || settings.timestep_fs <= 0.0 {
            return Err(Error::from("diagnostic timestep must be finite and positive"));
        }
        if !settings.temperature_kelvin.is_finite() || settings.temperature_kelvin < 0.0 {
            return Err(Error::from("diagnostic temperature must be finite and non-negative"));
        }
        if !settings.thermostat_tau_steps.is_finite() || settings.thermostat_tau_steps < 1.0 {
            return Err(Error::from(
                "diagnostic CSVR relaxation must be finite and at least one step",
            ));
        }
        let fresh = self.recipe.reconstruct(topology, coordinates)?;
        if fresh.system.size() == 0 || fresh.system.size() > AMBER_DIAGNOSTIC_MAX_ATOMS {
            return Err(Error::from("diagnostic atom count is outside the supported limit"));
        }
        if fresh.system.cell.is_infinite() {
            return Err(Error::from("diagnostic session requires a finite fixed cell"));
        }
        if fresh.coulomb != "ewald" {
            return Err(Error::from("diagnostic session does not support PME"));
        }
        let mut system = fresh.system;
        let mut integrator = VelocityVerlet::new(settings.timestep_fs);
        let thermostat = CSVRThermostat::with_seed(
            settings.temperature_kelvin,
            settings.thermostat_tau_steps,
            settings.thermostat_seed,
        );
        let setup = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            if let Some((temperature, seed)) = velocity_initialization {
                let mut initializer = BoltzmannVelocities::new(temperature);
                initializer.seed(seed);
                initializer.init(&mut system);
            }
            system.step = 0;
            system.set_simulation_time_fs(Some(0.0));
            system.simulated_temperature(None);
            system.simulated_degrees_of_freedom = DegreesOfFreedom::Particles;
            system.check();
            system.update_neighbor_list();
            integrator.setup(&mut system);
            UnconstrainedMdBundle::capture(
                &system,
                &integrator,
                &thermostat,
                &fresh.recipe_sha256,
                input_bundle_sha256,
            )
        }))
        .map_err(|_| Error::from("diagnostic setup panicked"))?;
        let _ = setup.map_err(Error::from)?;
        Ok(AmberDiagnosticSession {
            system,
            integrator,
            thermostat,
            settings,
            recipe_sha256: fresh.recipe_sha256,
            input_bundle_sha256: input_bundle_sha256.into(),
            failed: false,
        })
    }

    /// Check selected diagnostic bundle components against this fresh system.
    ///
    /// The bundle's phase input digest must equal this wrapper's recipe digest.
    /// The separate input-bundle digest remains caller-supplied and must be
    /// verified against the run record. This does not verify that the source
    /// simulation actually used the recipe, or permit restore or resume.
    pub fn verify_recovery_components(
        &self,
        bundle: &UnconstrainedMdBundle,
        integrator: &VelocityVerlet,
        thermostat: &CSVRThermostat,
        input_bundle_sha256: &str,
    ) -> Result<(), Error> {
        bundle
            .verify_component_compatibility(
                &self.system,
                integrator,
                thermostat,
                &self.recipe_sha256,
                input_bundle_sha256,
            )
            .map_err(Error::from)
    }

    /// Check an in-memory capture produced by a controlled diagnostic session.
    ///
    /// The input-bundle digest must be independently verified by the caller.
    /// The capture's source guarantee applies only in this process, does not
    /// authenticate serialized data, and does not establish scientific validity.
    pub fn verify_diagnostic_capture(
        &self,
        capture: &AmberDiagnosticCapture,
        input_bundle_sha256: &str,
    ) -> Result<(), Error> {
        if capture.recipe_sha256 != self.recipe_sha256 {
            return Err(Error::from("diagnostic capture recipe differs from target"));
        }
        let settings = capture.settings;
        let integrator = VelocityVerlet::new(settings.timestep_fs);
        let thermostat = CSVRThermostat::with_seed(
            settings.temperature_kelvin,
            settings.thermostat_tau_steps,
            settings.thermostat_seed,
        );
        self.verify_recovery_components(
            &capture.bundle,
            &integrator,
            &thermostat,
            input_bundle_sha256,
        )
    }
}

impl AmberDiagnosticSession {
    /// Current completed integration step, or None if the session failed.
    pub fn step(&self) -> Option<u64> {
        (!self.failed).then_some(self.system.step)
    }

    /// Physical time in femtoseconds since this diagnostic session started.
    pub fn time_fs(&self) -> Option<f64> {
        if self.failed {
            None
        } else {
            self.system.simulation_time_fs()
        }
    }

    /// The immutable recipe identity used to reconstruct the system.
    pub fn recipe_sha256(&self) -> &str {
        &self.recipe_sha256
    }

    /// Settings selected when the session was constructed.
    pub fn settings(&self) -> DiagnosticMdSettings {
        self.settings
    }

    /// Write the current completed state to a concrete trajectory writer.
    ///
    /// A write failure invalidates the session and prevents further capture.
    /// The caller owns scheduling, closing, syncing and verifying the file.
    pub fn write_trajectory_frame(&mut self, trajectory: &mut Trajectory) -> Result<(), Error> {
        self.write_frame(trajectory, false)
    }

    /// Write centered, atom-wise wrapped coordinates without changing the MD state.
    ///
    /// Only finite orthorhombic cells are supported. Whole molecules may be
    /// split across images. A failure invalidates the diagnostic session.
    pub fn write_centered_wrapped_trajectory_frame(
        &mut self,
        trajectory: &mut Trajectory,
    ) -> Result<(), Error> {
        self.write_frame(trajectory, true)
    }

    fn write_frame(&mut self, trajectory: &mut Trajectory, wrapped: bool) -> Result<(), Error> {
        if self.failed {
            return Err(Error::from("diagnostic session is invalid"));
        }
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            if wrapped {
                let mut snapshot = self.system.clone();
                let cell = snapshot.cell;
                for position in snapshot.particles_mut().position {
                    cell.wrap_centered_orthorhombic(position).map_err(str::to_owned)?;
                }
                trajectory
                    .write_with_time(&snapshot, snapshot.simulation_time_fs())
                    .map_err(|error| error.to_string())
            } else {
                trajectory
                    .write_with_time(&self.system, self.system.simulation_time_fs())
                    .map_err(|error| error.to_string())
            }
        }));
        match outcome {
            Ok(Ok(())) => Ok(()),
            Ok(Err(error)) => {
                self.failed = true;
                Err(Error::from(format!("diagnostic trajectory write failed: {error}")))
            }
            Err(_) => {
                self.failed = true;
                Err(Error::from("diagnostic trajectory write panicked"))
            }
        }
    }

    /// Advance up to the total diagnostic step limit.
    ///
    /// A panic or non-finite state invalidates the session; subsequent stepping
    /// and capture return errors. A request exceeding the limit is rejected
    /// before any step is taken. Process aborts cannot be caught here.
    pub fn advance(&mut self, steps: u64) -> Result<(), Error> {
        if self.failed {
            return Err(Error::from("diagnostic session is invalid"));
        }
        let end = self
            .system
            .step
            .checked_add(steps)
            .ok_or_else(|| Error::from("diagnostic step count overflow"))?;
        if end > AMBER_DIAGNOSTIC_MAX_STEPS {
            return Err(Error::from("diagnostic step limit exceeded"));
        }
        for _ in 0..steps {
            let Some(current_time) = self.system.simulation_time_fs() else {
                self.failed = true;
                return Err(Error::from("diagnostic clock is unknown"));
            };
            let next_time = current_time + self.settings.timestep_fs;
            if !next_time.is_finite() || next_time <= current_time {
                self.failed = true;
                return Err(Error::from("diagnostic clock cannot advance"));
            }
            let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                self.system.step += 1;
                self.integrator.integrate(&mut self.system);
                self.thermostat.apply(&mut self.system);
                self.system.set_simulation_time_fs(Some(next_time));
                self.integrator.capture_state(&self.system, &self.recipe_sha256).is_ok()
            }));
            if !matches!(outcome, Ok(true)) {
                self.failed = true;
                return Err(Error::from("diagnostic step failed or produced non-finite state"));
            }
        }
        Ok(())
    }

    /// Capture diagnostic components at the current completed step.
    ///
    /// The result is not a complete checkpoint and cannot resume this session.
    pub fn capture(&self) -> Result<AmberDiagnosticCapture, Error> {
        if self.failed {
            return Err(Error::from("diagnostic session is invalid"));
        }
        let bundle = UnconstrainedMdBundle::capture(
            &self.system,
            &self.integrator,
            &self.thermostat,
            &self.recipe_sha256,
            &self.input_bundle_sha256,
        )
        .map_err(Error::from)?;
        Ok(AmberDiagnosticCapture {
            bundle,
            settings: self.settings,
            recipe_sha256: self.recipe_sha256.clone(),
        })
    }
}

impl ExperimentalAmberVariableSession {
    /// Advance the bounded experimental session; errors invalidate it.
    pub fn advance(&mut self, steps: u64) -> Result<(), Error> {
        if self.failed {
            return Err(Error::from("experimental Amber session is invalid"));
        }
        let end = self
            .system
            .step
            .checked_add(steps)
            .ok_or_else(|| Error::from("step overflow"))?;
        let valid = if self.larger_smoke {
            end <= AMBER_VARIABLE_SMOKE_MAX_STEPS
                && u64::try_from(self.system.size())
                    .ok()
                    .and_then(|n| n.checked_mul(end))
                    .is_some_and(|work| work <= AMBER_VARIABLE_SMOKE_MAX_PARTICLE_STEPS)
        } else {
            end <= AMBER_DIAGNOSTIC_MAX_STEPS
        };
        if !valid {
            return Err(Error::from("experimental Amber step limit exceeded"));
        }
        for _ in 0..steps {
            let current =
                self.system.simulation_time_fs().ok_or_else(|| Error::from("missing clock"))?;
            let next = current + self.settings.timestep_fs;
            if !next.is_finite() || next <= current {
                self.failed = true;
                return Err(Error::from("experimental Amber clock cannot advance"));
            }
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let _ = self
                    .integrator
                    .step_with_csvr_thermostat(&mut self.system, &mut self.thermostat)?;
                self.system.step += 1;
                self.system.set_simulation_time_fs(Some(next));
                Ok::<(), String>(())
            }));
            match result {
                Ok(Ok(())) => {}
                Ok(Err(message)) => {
                    self.failed = true;
                    return Err(Error::from(format!("experimental Amber step failed: {message}")));
                }
                Err(_) => {
                    self.failed = true;
                    return Err(Error::from("experimental Amber step panicked"));
                }
            }
            if let Err(error) = self.validate_phase() {
                self.failed = true;
                return Err(Error::from(format!("experimental Amber state is invalid: {error}")));
            }
        }
        Ok(())
    }

    /// Write a completed frame; an error invalidates the session.
    pub fn write_trajectory_frame(&mut self, trajectory: &mut Trajectory) -> Result<(), Error> {
        if self.failed {
            return Err(Error::from("experimental Amber session is invalid"));
        }
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            trajectory.write_with_time(&self.system, self.system.simulation_time_fs())
        }));
        if !matches!(outcome, Ok(Ok(()))) {
            self.failed = true;
            return Err(Error::from("experimental Amber trajectory write failed"));
        }
        Ok(())
    }

    fn validate_phase(&self) -> Result<(f64, Matrix3), Error> {
        if self.failed || self.system.cell.shape() != CellShape::Orthorhombic {
            return Err(Error::from("invalid experimental Amber state"));
        }
        let time = self.system.simulation_time_fs().ok_or_else(|| Error::from("missing clock"))?;
        let cell = self.system.cell.matrix();
        if !time.is_finite()
            || time < 0.0
            || (0..3)
                .any(|i| (0..3).any(|j| !cell[i][j].is_finite() || (i == j && cell[i][j] <= 0.0)))
            || self
                .system
                .particles()
                .position
                .iter()
                .chain(self.system.particles().velocity.iter())
                .any(|v| (0..3).any(|i| !v[i].is_finite()))
        {
            return Err(Error::from("non-finite experimental Amber state"));
        }
        let _ = self.thermostat.random_state().map_err(Error::from)?;
        Ok((time, cell))
    }

    /// Return the current finite cell as binary64 bit strings without copying particle state.
    pub fn cell_bits(&self) -> Result<[[String; 3]; 3], Error> {
        let (_, cell) = self.validate_phase()?;
        Ok(std::array::from_fn(|i| std::array::from_fn(|j| encode(cell[i][j]))))
    }

    /// Return finite final diagnostic state; this is not a restart bundle.
    pub fn capture_json(&self) -> Result<serde_json::Value, Error> {
        let (time, cell) = self.validate_phase()?;
        let positions: Vec<[String; 3]> = self
            .system
            .particles()
            .position
            .iter()
            .map(|v| std::array::from_fn(|i| encode(v[i])))
            .collect();
        let velocities: Vec<[String; 3]> = self
            .system
            .particles()
            .velocity
            .iter()
            .map(|v| std::array::from_fn(|i| encode(v[i])))
            .collect();
        let cell_bits: [[String; 3]; 3] =
            std::array::from_fn(|i| std::array::from_fn(|j| encode(cell[i][j])));
        Ok(serde_json::json!({"version":1,"kind":"experimental-variable-phase",
            "recipe_sha256":self.recipe_sha256,"input_bundle_sha256":self.input_bundle_sha256,
            "constraint_dof":self.integrator.constrained_degrees_of_freedom(&self.system),
            "phase":{"step":self.system.step.to_string(),"time_fs_bits":encode(time),
                "position_bits":positions,"velocity_bits":velocities,"cell_bits":cell_bits},
            "csvr_random_state":self.thermostat.random_state().map_err(Error::from)?.to_json()}))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{units, EnergyEvaluator, Harmonic};
    use gumol_sim::md::Integrator;

    const BUNDLE: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";

    #[test]
    fn larger_variable_smoke_budget_checks_atom_steps_and_malformed_headers() {
        let header = |atoms: usize| format!("fixture\n{atoms}\n").into_bytes();
        assert_eq!(validate_amber_variable_smoke_budget(&header(40_000), 2).unwrap(), 40_000);
        assert!(validate_amber_variable_smoke_budget(&header(40_000), 3).is_err());
        assert!(validate_amber_variable_smoke_budget(&header(40_001), 1).is_err());
        assert!(validate_amber_variable_smoke_budget(&header(1), 5).is_err());
        assert!(validate_amber_variable_smoke_budget(&header(0), 1).is_err());
        assert!(validate_amber_variable_smoke_budget(&header(1), 0).is_err());
        assert!(validate_amber_variable_smoke_budget(b"fixture\nnot-an-integer\n", 1).is_err());
        assert!(validate_amber_variable_smoke_budget(b"\xff", 1).is_err());
    }

    fn floats(values: &[f64]) -> String {
        use std::fmt::Write as _;
        let mut output = String::new();
        for value in values {
            write!(&mut output, "{value:16.8E}").unwrap();
        }
        output.push('\n');
        output
    }

    fn ints(values: &[i64]) -> String {
        use std::fmt::Write as _;
        let mut output = String::new();
        for value in values {
            write!(&mut output, "{value:8}").unwrap();
        }
        output.push('\n');
        output
    }

    fn topology(bond_strength: f64) -> Vec<u8> {
        format!(
            "%FLAG TITLE\n%FORMAT(20a4)\ntest\n\
             %FLAG CHARGE\n%FORMAT(5E16.8)\n{}\
             %FLAG MASS\n%FORMAT(5E16.8)\n{}\
             %FLAG ATOM_TYPE_INDEX\n%FORMAT(10I8)\n{}\
             %FLAG NONBONDED_PARM_INDEX\n%FORMAT(10I8)\n{}\
             %FLAG BOND_FORCE_CONSTANT\n%FORMAT(5E16.8)\n{}\
             %FLAG BOND_EQUIL_VALUE\n%FORMAT(5E16.8)\n{}\
             %FLAG BONDS_WITHOUT_HYDROGEN\n%FORMAT(10I8)\n{}\
             %FLAG LENNARD_JONES_ACOEF\n%FORMAT(5E16.8)\n{}\
             %FLAG LENNARD_JONES_BCOEF\n%FORMAT(5E16.8)\n{}\
             %FLAG AMBER_ATOM_TYPE\n%FORMAT(20a4)\nCT  CT  \n",
            floats(&[0.0, 0.0]),
            floats(&[12.0, 12.0]),
            ints(&[1, 1]),
            ints(&[1]),
            floats(&[bond_strength]),
            floats(&[1.0]),
            ints(&[0, 3, 1]),
            floats(&[0.0]),
            floats(&[0.0]),
        )
        .into_bytes()
    }

    fn coordinates() -> Vec<u8> {
        b"bond\n       2\n   0.0000000   0.0000000   0.0000000   1.2000000   0.0000000   0.0000000\n   0.0 0.0 0.0 0.0 0.0 0.0\n   30.0 30.0 30.0 90.0 90.0 90.0\n".to_vec()
    }

    fn diagnostic_settings() -> DiagnosticMdSettings {
        DiagnosticMdSettings {
            timestep_fs: 1.0,
            temperature_kelvin: 300.0,
            thermostat_tau_steps: 100.0,
            thermostat_seed: 17,
        }
    }

    #[test]
    fn exact_bytes_and_settings_reconstruct_and_round_trip() {
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let restored = AmberSystemRecipe::from_json(&recipe.to_json().unwrap()).unwrap();
        assert_eq!(recipe.sha256().unwrap(), restored.sha256().unwrap());
        let verified = restored.reconstruct(&top, &coord).unwrap();
        assert_eq!(verified.recipe_sha256(), recipe.sha256().unwrap());
        assert_eq!(verified.system().size(), 2);
        let energy = EnergyEvaluator::new(verified.system()).bonds();
        let expected = units::from(4.0, "kcal/mol").unwrap();
        assert!((energy - expected).abs() / expected < 1e-12);
        assert!(restored.reconstruct(&topology(101.0), &coord).is_err());
        let mut modified = coord.clone();
        modified.push(b' ');
        assert!(restored.reconstruct(&top, &modified).is_err());
        let options = AmberOptions {
            cutoff: Some(5.0),
            ..AmberOptions::default()
        };
        let other = AmberSystemRecipe::from_sources(&top, &coord, &options, false).unwrap();
        assert_ne!(recipe.sha256().unwrap(), other.sha256().unwrap());
    }

    #[test]
    fn rejects_bad_recipe_and_invalid_numeric_options() {
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let encoded = recipe.to_json().unwrap();
        for (key, value) in [
            ("version", serde_json::json!(2)),
            ("topology_sha256", serde_json::json!("bad")),
            ("ewald_accuracy_bits", serde_json::json!("7ff8000000000000")),
            ("pme_spacing_bits", serde_json::json!("0000000000000000")),
            ("coulomb", serde_json::json!("unknown")),
            ("unknown", serde_json::json!(1)),
        ] {
            let mut data: serde_json::Value = serde_json::from_str(&encoded).unwrap();
            data[key] = value;
            assert!(AmberSystemRecipe::from_json(&data.to_string()).is_err());
        }
        let mut missing: serde_json::Value = serde_json::from_str(&encoded).unwrap();
        let _ = missing.as_object_mut().unwrap().remove("cutoff_bits");
        assert!(AmberSystemRecipe::from_json(&missing.to_string()).is_err());
        let mut options = AmberOptions {
            ewald_accuracy: f64::NAN,
            ..AmberOptions::default()
        };
        assert!(AmberSystemRecipe::from_sources(&top, &coord, &options, false).is_err());
        options.ewald_accuracy = 1e-5;
        options.cutoff = Some(f64::INFINITY);
        assert!(AmberSystemRecipe::from_sources(&top, &coord, &options, false).is_err());
        let invalid =
            AmberSystemRecipe::from_sources(b"bad", &coord, &AmberOptions::default(), false)
                .unwrap();
        assert!(invalid.reconstruct(b"bad", &coord).is_err());
        let nan_topology = topology(f64::NAN);
        let nan_recipe =
            AmberSystemRecipe::from_sources(&nan_topology, &coord, &AmberOptions::default(), false)
                .unwrap();
        assert!(nan_recipe.reconstruct(&nan_topology, &coord).is_err());
        let nan_coordinates = String::from_utf8(coord.clone())
            .unwrap()
            .replace("1.2000000", "NaN")
            .into_bytes();
        let nan_recipe = AmberSystemRecipe::from_sources(
            &top,
            &nan_coordinates,
            &AmberOptions::default(),
            false,
        )
        .unwrap();
        assert!(nan_recipe.reconstruct(&top, &nan_coordinates).is_err());
    }

    #[test]
    fn pme_recipe_requires_the_pme_build_feature() {
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let mut json: serde_json::Value = serde_json::from_str(&recipe.to_json().unwrap()).unwrap();
        json["coulomb"] = serde_json::json!("pme");
        #[cfg(feature = "pme")]
        {
            let pme = AmberSystemRecipe::from_json(&json.to_string()).unwrap();
            assert_ne!(pme.sha256().unwrap(), recipe.sha256().unwrap());
            let system = pme.reconstruct(&top, &coord).unwrap();
            assert!(system
                .into_diagnostic_session(&top, &coord, diagnostic_settings(), BUNDLE)
                .is_err());
        }
        #[cfg(not(feature = "pme"))]
        assert!(AmberSystemRecipe::from_json(&json.to_string()).is_err());
    }

    #[cfg(feature = "pme")]
    #[test]
    fn reconstructs_a_small_charged_pme_system() {
        let topology = String::from_utf8(topology(100.0))
            .unwrap()
            .replacen(&floats(&[0.0, 0.0]), &floats(&[18.2223, -18.2223]), 1)
            .into_bytes();
        let coord = coordinates();
        let options = AmberOptions {
            cutoff: Some(8.0),
            coulomb: AmberCoulomb::Pme,
            ..AmberOptions::default()
        };
        let recipe = AmberSystemRecipe::from_sources(&topology, &coord, &options, false).unwrap();
        let system = recipe.reconstruct(&topology, &coord).unwrap();
        assert!(system.system().interactions().coulomb.is_some());
        assert!(system.system().potential_energy().is_finite());
        assert!(system
            .system()
            .forces()
            .iter()
            .flat_map(|vector| vector.iter())
            .all(|value| value.is_finite()));
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "verify exact preservation of the recorded numeric state"
    )]
    fn verifies_diagnostic_bundle_against_fresh_recipe_without_mutation() {
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let verified = recipe.reconstruct(&top, &coord).unwrap();
        let mut source = verified.system().clone();
        source.set_simulation_time_fs(Some(0.0));
        let mut integrator = VelocityVerlet::new(1.0);
        integrator.setup(&mut source);
        let thermostat = CSVRThermostat::with_seed(300.0, 100.0, 17);
        let bundle = UnconstrainedMdBundle::capture(
            &source,
            &integrator,
            &thermostat,
            verified.recipe_sha256(),
            BUNDLE,
        )
        .unwrap();
        verified
            .verify_recovery_components(&bundle, &integrator, &thermostat, BUNDLE)
            .unwrap();
        let changed_top = topology(101.0);
        let other_recipe =
            AmberSystemRecipe::from_sources(&changed_top, &coord, &AmberOptions::default(), false)
                .unwrap();
        let other_system = other_recipe.reconstruct(&changed_top, &coord).unwrap();
        assert!(other_system
            .verify_recovery_components(&bundle, &integrator, &thermostat, BUNDLE)
            .is_err());
        assert!(verified
            .verify_recovery_components(&bundle, &integrator, &thermostat, &"c".repeat(64))
            .is_err());
        let old_energy = EnergyEvaluator::new(verified.system()).bonds();
        source.set_indexed_bond_potential(
            0,
            1,
            Box::new(Harmonic {
                k: 10000.0,
                x0: 1.0,
            }),
        );
        assert_ne!(EnergyEvaluator::new(&source).bonds(), old_energy);
        assert_eq!(EnergyEvaluator::new(verified.system()).bonds(), old_energy);
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "verify exact preservation of the recorded numeric state"
    )]
    fn caller_can_mislabel_a_modified_source_so_recovery_is_not_yet_trusted() {
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let verified = recipe.reconstruct(&top, &coord).unwrap();
        let mut source = verified.system().clone();
        source.set_indexed_bond_potential(
            0,
            1,
            Box::new(Harmonic {
                k: 10000.0,
                x0: 1.0,
            }),
        );
        source.set_simulation_time_fs(Some(0.0));
        let mut integrator = VelocityVerlet::new(1.0);
        integrator.setup(&mut source);
        let thermostat = CSVRThermostat::with_seed(300.0, 100.0, 17);
        // This intentionally false source attestation demonstrates the remaining
        // gap: a caller-provided recipe hash does not prove the source system's
        // forces still came from that recipe.
        let bundle = UnconstrainedMdBundle::capture(
            &source,
            &integrator,
            &thermostat,
            verified.recipe_sha256(),
            BUNDLE,
        )
        .unwrap();
        assert!(verified
            .verify_recovery_components(&bundle, &integrator, &thermostat, BUNDLE)
            .is_ok());
        assert_ne!(
            EnergyEvaluator::new(&source).bonds(),
            EnergyEvaluator::new(verified.system()).bonds()
        );
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "verify exact preservation of the recorded numeric state"
    )]
    #[expect(
        clippy::too_many_lines,
        reason = "keep the complete controlled-session comparison together"
    )]
    fn controlled_session_matches_md_and_captures_its_owned_system() {
        use gumol_sim::md::MolecularDynamics;
        use gumol_sim::Simulation;
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let verified = recipe.reconstruct(&top, &coord).unwrap();
        let mut expected = verified.system().clone();
        let mut outside = verified.system().clone();
        outside.set_indexed_bond_potential(
            0,
            1,
            Box::new(Harmonic {
                k: 10000.0,
                x0: 1.0,
            }),
        );
        assert_ne!(
            EnergyEvaluator::new(&outside).bonds(),
            EnergyEvaluator::new(verified.system()).bonds()
        );
        // Even an altered pre-session wrapper (only possible here through
        // private test access) is reconstructed again from verified bytes.
        let mut altered_wrapper = recipe.reconstruct(&top, &coord).unwrap();
        altered_wrapper.system.set_indexed_bond_potential(
            0,
            1,
            Box::new(Harmonic {
                k: 10000.0,
                x0: 1.0,
            }),
        );
        let clean_session = altered_wrapper
            .into_diagnostic_session(&top, &coord, diagnostic_settings(), BUNDLE)
            .unwrap();
        assert_eq!(
            EnergyEvaluator::new(&clean_session.system).bonds(),
            EnergyEvaluator::new(verified.system()).bonds()
        );
        assert!(recipe
            .reconstruct(&top, &coord)
            .unwrap()
            .into_diagnostic_session(&topology(101.0), &coord, diagnostic_settings(), BUNDLE)
            .is_err());
        let settings = diagnostic_settings();
        let mut session = verified.into_diagnostic_session(&top, &coord, settings, BUNDLE).unwrap();
        assert_eq!(session.step(), Some(0));
        assert_eq!(session.time_fs(), Some(0.0));
        session.advance(2).unwrap();
        let bundle = session.capture().unwrap();
        let saved: serde_json::Value =
            serde_json::from_str(&bundle.bundle().to_json().unwrap()).unwrap();
        assert_eq!(saved["phase"]["step"], "2");
        assert_eq!(saved["phase"]["input_sha256"], recipe.sha256().unwrap());
        assert_eq!(saved["input_bundle_sha256"], BUNDLE);
        let target = recipe.reconstruct(&top, &coord).unwrap();
        let target_integrator = VelocityVerlet::new(settings.timestep_fs);
        let target_thermostat = CSVRThermostat::with_seed(
            settings.temperature_kelvin,
            settings.thermostat_tau_steps,
            99,
        );
        target.verify_diagnostic_capture(&bundle, BUNDLE).unwrap();
        target
            .verify_recovery_components(
                bundle.bundle(),
                &target_integrator,
                &target_thermostat,
                BUNDLE,
            )
            .unwrap();
        let changed_top = topology(101.0);
        let changed_recipe =
            AmberSystemRecipe::from_sources(&changed_top, &coord, &AmberOptions::default(), false)
                .unwrap();
        let changed_target = changed_recipe.reconstruct(&changed_top, &coord).unwrap();
        assert!(changed_target.verify_diagnostic_capture(&bundle, BUNDLE).is_err());
        assert!(changed_target
            .verify_recovery_components(
                bundle.bundle(),
                &target_integrator,
                &target_thermostat,
                BUNDLE
            )
            .is_err());
        assert!(target.verify_diagnostic_capture(&bundle, &"c".repeat(64)).is_err());
        session.advance(4).unwrap();
        let mut md = MolecularDynamics::new(settings.timestep_fs);
        md.set_thermostat(Box::new(CSVRThermostat::with_seed(
            settings.temperature_kelvin,
            settings.thermostat_tau_steps,
            settings.thermostat_seed,
        )));
        let mut simulation = Simulation::new(Box::new(md));
        simulation.run(&mut expected, 6);
        assert_eq!(session.step(), Some(6));
        assert_eq!(session.time_fs(), Some(6.0));
        assert_eq!(session.system.particles().position, expected.particles().position);
        assert_eq!(session.system.particles().velocity, expected.particles().velocity);
        assert_eq!(
            session.thermostat.random_state().unwrap().to_json(),
            simulation.csvr_random_state().unwrap().to_json()
        );
    }

    #[test]
    fn controlled_session_rejects_invalid_settings_and_preserves_limit() {
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let base = diagnostic_settings();
        for invalid in [
            DiagnosticMdSettings {
                timestep_fs: 0.0,
                ..base
            },
            DiagnosticMdSettings {
                timestep_fs: f64::NAN,
                ..base
            },
            DiagnosticMdSettings {
                temperature_kelvin: -1.0,
                ..base
            },
            DiagnosticMdSettings {
                temperature_kelvin: f64::INFINITY,
                ..base
            },
            DiagnosticMdSettings {
                thermostat_tau_steps: 0.5,
                ..base
            },
            DiagnosticMdSettings {
                thermostat_tau_steps: f64::NAN,
                ..base
            },
        ] {
            assert!(recipe
                .reconstruct(&top, &coord)
                .unwrap()
                .into_diagnostic_session(&top, &coord, invalid, BUNDLE)
                .is_err());
        }
        assert!(recipe
            .reconstruct(&top, &coord)
            .unwrap()
            .into_diagnostic_session(&top, &coord, base, "bad")
            .is_err());
        let no_cell = b"bond\n2\n0.0 0.0 0.0 1.2 0.0 0.0\n";
        let no_cell_recipe =
            AmberSystemRecipe::from_sources(&top, no_cell, &AmberOptions::default(), false)
                .unwrap();
        assert!(no_cell_recipe
            .reconstruct(&top, no_cell)
            .unwrap()
            .into_diagnostic_session(&top, no_cell, base, BUNDLE)
            .is_err());
        let count = AMBER_DIAGNOSTIC_MAX_ATOMS + 1;
        let float_rows = |values: Vec<f64>| values.chunks(5).map(floats).collect::<String>();
        let int_rows = |values: Vec<i64>| values.chunks(10).map(ints).collect::<String>();
        let large_top = format!(
            "%FLAG CHARGE\n%FORMAT(5E16.8)\n{}%FLAG MASS\n%FORMAT(5E16.8)\n{}\
             %FLAG ATOM_TYPE_INDEX\n%FORMAT(10I8)\n{}%FLAG NONBONDED_PARM_INDEX\n%FORMAT(10I8)\n{}\
             %FLAG LENNARD_JONES_ACOEF\n%FORMAT(5E16.8)\n{}%FLAG LENNARD_JONES_BCOEF\n%FORMAT(5E16.8)\n{}",
            float_rows(vec![0.0; count]), float_rows(vec![12.0; count]), int_rows(vec![1; count]),
            ints(&[1]), floats(&[0.0]), floats(&[0.0]),
        ).into_bytes();
        let large_coord =
            format!("large\n{count}\n{}\n30 30 30 90 90 90\n", vec!["0.0"; count * 3].join(" "))
                .into_bytes();
        let large_recipe = AmberSystemRecipe::from_sources(
            &large_top,
            &large_coord,
            &AmberOptions::default(),
            false,
        )
        .unwrap();
        assert!(large_recipe
            .reconstruct(&large_top, &large_coord)
            .unwrap()
            .into_diagnostic_session(&large_top, &large_coord, base, BUNDLE)
            .is_err());
        let mut session = recipe
            .reconstruct(&top, &coord)
            .unwrap()
            .into_diagnostic_session(&top, &coord, base, BUNDLE)
            .unwrap();
        assert!(session.advance(AMBER_DIAGNOSTIC_MAX_STEPS + 1).is_err());
        assert_eq!(session.step(), Some(0));
        assert!(session.capture().is_ok());
        session.advance(1).unwrap();
        assert_eq!(session.step(), Some(1));
        assert!(session.advance(u64::MAX).is_err());
        assert_eq!(session.step(), Some(1));
        assert!(session.capture().is_ok());
    }

    #[test]
    fn controlled_session_invalidates_after_failed_step() {
        use std::sync::Arc;
        struct PanicProvider;
        impl gumol_core::ForceProvider for PanicProvider {
            fn forces(&self, _system: &System) -> Vec<gumol_core::Vector3D> {
                panic!("injected force failure")
            }
        }
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let mut session = recipe
            .reconstruct(&top, &coord)
            .unwrap()
            .into_diagnostic_session(&top, &coord, diagnostic_settings(), BUNDLE)
            .unwrap();
        // Fault injection uses private test access; the public session API does
        // not expose a way to install a force provider.
        session.system.set_force_provider(Arc::new(PanicProvider));
        assert!(session.advance(1).is_err());

        let mut nonfinite = recipe
            .reconstruct(&top, &coord)
            .unwrap()
            .into_diagnostic_session(&top, &coord, diagnostic_settings(), BUNDLE)
            .unwrap();
        nonfinite.system.particles_mut().position[0][0] = f64::NAN;
        assert!(nonfinite.advance(1).is_err());
        assert!(nonfinite.capture().is_err());
        assert_eq!(nonfinite.step(), None);

        let mut stalled_clock = recipe
            .reconstruct(&top, &coord)
            .unwrap()
            .into_diagnostic_session(&top, &coord, diagnostic_settings(), BUNDLE)
            .unwrap();
        stalled_clock.system.set_simulation_time_fs(Some(f64::MAX));
        assert!(stalled_clock.advance(1).is_err());
        assert!(stalled_clock.capture().is_err());
        assert_eq!(stalled_clock.time_fs(), None);
        assert_eq!(session.step(), None);
        assert_eq!(session.time_fs(), None);
        assert!(session.capture().is_err());
        assert!(session.advance(1).is_err());
    }

    #[test]
    fn failed_trajectory_write_invalidates_session() {
        use gumol_core::TrajectoryBuilder;
        let top = topology(100.0);
        let coord = coordinates();
        let recipe =
            AmberSystemRecipe::from_sources(&top, &coord, &AmberOptions::default(), false).unwrap();
        let mut session = recipe
            .reconstruct(&top, &coord)
            .unwrap()
            .into_diagnostic_session(&top, &coord, diagnostic_settings(), BUNDLE)
            .unwrap();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("read-only.xyz");
        std::fs::write(&path, "1\ntest\nAr 0 0 0\n").unwrap();
        let mut reader = TrajectoryBuilder::new().open(&path).unwrap();
        assert!(session.write_trajectory_frame(&mut reader).is_err());
        assert!(session.capture().is_err());
        assert!(session.advance(1).is_err());
    }
}
