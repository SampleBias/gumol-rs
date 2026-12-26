// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
#![allow(clippy::wildcard_imports)]

use toml::value::Table;

use gumol_core::units;
use gumol_sim::md::*;

use crate::alternator::Alternator;
use crate::extract;
use crate::{Error, FromToml, FromTomlWithData};

impl FromToml for MolecularDynamics {
    fn from_toml(config: &Table) -> Result<MolecularDynamics, Error> {
        // Get the timestep of the simulation
        let timestep = extract::str("timestep", config, "molecular dynamics propagator")?;
        let timestep = units::from_str(timestep)?;
        if !timestep.is_finite() || timestep <= 0.0 {
            return Err(Error::from(
                "'timestep' must be finite and positive in molecular dynamics",
            ));
        }

        let mut md;
        if let Some(integrator) = config.get("integrator") {
            let integrator = integrator
                .as_table()
                .ok_or(Error::from("'integrator' must be a table in molecular dynamics"))?;

            let integrator: Box<dyn Integrator> = match extract::typ(integrator, "integrator")? {
                "BerendsenBarostat" => {
                    Box::new(BerendsenBarostat::from_toml(integrator, timestep)?)
                }
                "AnisoBerendsenBarostat" => {
                    Box::new(AnisoBerendsenBarostat::from_toml(integrator, timestep)?)
                }
                "CRescale" => Box::new(CRescaleBarostat::from_toml(integrator, timestep)?),
                "Verlet" => Box::new(Verlet::from_toml(integrator, timestep)?),
                "VelocityVerlet" => Box::new(VelocityVerlet::from_toml(integrator, timestep)?),
                "LeapFrog" => Box::new(LeapFrog::from_toml(integrator, timestep)?),
                other => return Err(Error::from(format!("unknown integrator '{other}'"))),
            };

            md = MolecularDynamics::from_integrator(integrator);
        } else {
            md = MolecularDynamics::new(timestep);
        }

        if let Some(thermostat) = config.get("thermostat") {
            let thermostat = thermostat
                .as_table()
                .ok_or(Error::from("'thermostat' must be a table in molecular dynamics"))?;

            let thermostat: Box<dyn Thermostat> = match extract::typ(thermostat, "thermostat")? {
                "Berendsen" => Box::new(BerendsenThermostat::from_toml(thermostat)?),
                "Rescale" => Box::new(RescaleThermostat::from_toml(thermostat)?),
                "CSVR" => Box::new(CSVRThermostat::from_toml(thermostat)?),
                other => return Err(Error::from(format!("unknown thermostat type '{other}'"))),
            };
            md.set_thermostat(thermostat);
        }

        if let Some(controls) = config.get("controls") {
            let controls = controls.as_array().ok_or(Error::from(
                "'controls' must be an array of tables in molecular dynamics",
            ))?;

            for control in controls {
                let control = control.as_table().ok_or(Error::from(
                    "'controls' must be an array of tables in molecular dynamics",
                ))?;

                let control: Box<dyn Control> = match extract::typ(control, "control")? {
                    "RemoveTranslation" => {
                        Box::new(Alternator::<RemoveTranslation>::from_toml(control)?)
                    }
                    "RemoveRotation" => Box::new(Alternator::<RemoveRotation>::from_toml(control)?),
                    "Rewrap" => Box::new(Alternator::<Rewrap>::from_toml(control)?),
                    other => return Err(Error::from(format!("unknown control '{other}'"))),
                };
                md.add_control(control);
            }
        }

        if let Some(barostat) = config.get("barostat") {
            let barostat = barostat
                .as_table()
                .ok_or(Error::from("'barostat' must be a table in molecular dynamics"))?;
            md.set_experimental_molecular_barostat(molecular_monte_carlo(barostat)?)
                .map_err(Error::from)?;
            log::warn!("experimental molecular Monte Carlo pressure coupling is not qualified for production");
        }
        Ok(md)
    }
}

fn molecular_monte_carlo(config: &Table) -> Result<ExperimentalMolecularMonteCarloBarostat, Error> {
    let context = "experimental molecular Monte Carlo barostat";
    if extract::typ(config, context)? != "ExperimentalMolecularMonteCarlo" {
        return Err(Error::from("unknown MD barostat type; use the explicit ExperimentalMolecularMonteCarlo type for development trials"));
    }
    for key in config.keys() {
        if ![
            "type",
            "temperature",
            "pressure",
            "volume_change",
            "interval",
            "coupling",
            "seed",
        ]
        .contains(&key.as_str())
        {
            return Err(Error::from(format!("unknown key '{key}' in {context}")));
        }
    }
    let temperature = units::from_str(extract::str("temperature", config, context)?)?;
    let pressure = units::from_str(extract::str("pressure", config, context)?)?;
    let volume_change = units::from_str(extract::str("volume_change", config, context)?)?;
    let interval = extract::uint("interval", config, context)?;
    let seed = extract::uint("seed", config, context)?;
    let coupling = match extract::str("coupling", config, context)? {
        "isotropic" => MolecularVolumeCoupling::Isotropic,
        "semi-isotropic" => MolecularVolumeCoupling::SemiIsotropic,
        other => {
            return Err(Error::from(format!("unsupported molecular volume coupling '{other}'")))
        }
    };
    ExperimentalMolecularMonteCarloBarostat::new(
        temperature,
        pressure,
        volume_change,
        interval,
        coupling,
        seed,
    )
    .map_err(Error::from)
}

fn constraint_policy(config: &Table, context: &str) -> Result<ConstraintPolicy, Error> {
    let Some(value) = config.get("constraints") else {
        return Ok(ConstraintPolicy::None);
    };
    let name = value
        .as_str()
        .ok_or_else(|| Error::from(format!("'constraints' must be a string in {context}")))?;
    match name {
        "none" => Ok(ConstraintPolicy::None),
        "hydrogen-bonds" => Ok(ConstraintPolicy::HydrogenBonds),
        other => Err(Error::from(format!(
            "unknown constraints '{other}' in {context} (use \"none\" or \"hydrogen-bonds\")"
        ))),
    }
}

fn ensure_unconstrained(config: &Table, context: &str) -> Result<(), Error> {
    if constraint_policy(config, context)? != ConstraintPolicy::None {
        return Err(Error::from("constraints require VelocityVerlet or a Berendsen barostat"));
    }
    Ok(())
}

fn barostat_constraint_policy(config: &Table, context: &str) -> Result<ConstraintPolicy, Error> {
    let policy = constraint_policy(config, context)?;
    let allow = match config.get("allow_uncorrected_constraint_pressure") {
        None => false,
        Some(value) => value.as_bool().ok_or_else(|| {
            Error::from(format!(
                "'allow_uncorrected_constraint_pressure' must be a boolean in {context}"
            ))
        })?,
    };
    if policy == ConstraintPolicy::HydrogenBonds {
        if !allow {
            return Err(Error::from(format!(
                "{context} with hydrogen-bond constraints omits the constraint virial; \
                 for diagnostic use only, set allow_uncorrected_constraint_pressure = true"
            )));
        }
        log::warn!(
            "{context} uses uncorrected constrained pressure; this override is for diagnostics only"
        );
    }
    Ok(policy)
}

impl FromTomlWithData for Verlet {
    type Data = f64;
    fn from_toml(config: &Table, timestep: f64) -> Result<Verlet, Error> {
        ensure_unconstrained(config, "Verlet integrator")?;
        Ok(Verlet::new(timestep))
    }
}

impl FromTomlWithData for VelocityVerlet {
    type Data = f64;
    fn from_toml(config: &Table, timestep: f64) -> Result<VelocityVerlet, Error> {
        let policy = constraint_policy(config, "VelocityVerlet integrator")?;
        Ok(VelocityVerlet::new(timestep).with_constraint_policy(policy))
    }
}

impl FromTomlWithData for LeapFrog {
    type Data = f64;
    fn from_toml(config: &Table, timestep: f64) -> Result<LeapFrog, Error> {
        ensure_unconstrained(config, "LeapFrog integrator")?;
        Ok(LeapFrog::new(timestep))
    }
}

fn extract_optional_compressibility(config: &Table, context: &str) -> Result<Option<f64>, Error> {
    let Some(value) = config.get("compressibility") else {
        return Ok(None);
    };
    let compressibility = match *value {
        toml::Value::String(ref s) => units::from_str(s)?,
        toml::Value::Integer(v) => v as f64,
        toml::Value::Float(v) => v,
        _ => {
            return Err(Error::from(format!(
                "'compressibility' must be a string or a number in {context}"
            )))
        }
    };
    if compressibility <= 0.0 {
        return Err(Error::from(format!("'compressibility' must be positive in {context}")));
    }
    Ok(Some(compressibility))
}

impl FromTomlWithData for BerendsenBarostat {
    type Data = f64;
    fn from_toml(config: &Table, timestep: f64) -> Result<BerendsenBarostat, Error> {
        let pressure = extract::str("pressure", config, "Berendsen barostat")?;
        let pressure = units::from_str(pressure)?;
        let tau = extract::number("timestep", config, "Berendsen barostat")?;
        let barostat = if let Some(compressibility) =
            extract_optional_compressibility(config, "Berendsen barostat")?
        {
            BerendsenBarostat::with_compressibility(timestep, pressure, tau, compressibility)
        } else {
            BerendsenBarostat::new(timestep, pressure, tau)
        };
        let policy = barostat_constraint_policy(config, "Berendsen barostat")?;
        Ok(barostat.with_constraint_policy(policy))
    }
}

impl FromTomlWithData for AnisoBerendsenBarostat {
    type Data = f64;
    fn from_toml(config: &Table, timestep: f64) -> Result<AnisoBerendsenBarostat, Error> {
        let pressure = extract::str("pressure", config, "anisotropic Berendsen barostat")?;
        let pressure = units::from_str(pressure)?;
        let tau = extract::number("timestep", config, "anisotropic Berendsen barostat")?;
        let coupling = match config.get("coupling") {
            None => "anisotropic",
            Some(value) => value.as_str().ok_or(Error::from(
                "'coupling' must be a string in anisotropic Berendsen barostat",
            ))?,
        };
        let compressibility =
            extract_optional_compressibility(config, "anisotropic Berendsen barostat")?;
        let barostat = match (coupling, compressibility) {
            ("anisotropic", Some(compressibility)) => {
                AnisoBerendsenBarostat::hydrostatic_with_compressibility(
                    timestep,
                    pressure,
                    tau,
                    compressibility,
                )
            }
            ("anisotropic", None) => AnisoBerendsenBarostat::hydrostatic(timestep, pressure, tau),
            ("semi-isotropic", Some(compressibility)) => {
                AnisoBerendsenBarostat::semi_isotropic_with_compressibility(
                    timestep,
                    pressure,
                    tau,
                    compressibility,
                )
            }
            ("semi-isotropic", None) => {
                AnisoBerendsenBarostat::semi_isotropic(timestep, pressure, tau)
            }
            (other, _) => {
                return Err(Error::from(format!(
                    "unknown barostat coupling '{other}' (use anisotropic or semi-isotropic)"
                )))
            }
        };
        let barostat = match config.get("scaling") {
            None => barostat,
            Some(value) => {
                match value.as_str() {
                    Some("legacy") => barostat,
                    Some("reference-linear") if coupling == "semi-isotropic" => {
                        if !tau.is_finite() || tau <= 0.0 {
                            return Err(Error::from("reference-linear scaling requires a positive finite barostat timestep"));
                        }
                        barostat.with_reference_linear_scaling()
                    }
                    Some("reference-linear") => {
                        return Err(Error::from(
                            "reference-linear scaling requires semi-isotropic coupling",
                        ));
                    }
                    _ => {
                        return Err(Error::from(
                            "unknown barostat scaling (use legacy or reference-linear)",
                        ))
                    }
                }
            }
        };
        let policy = barostat_constraint_policy(config, "anisotropic Berendsen barostat")?;
        Ok(barostat.with_constraint_policy(policy))
    }
}

impl FromTomlWithData for CRescaleBarostat {
    type Data = f64;
    fn from_toml(config: &Table, timestep: f64) -> Result<CRescaleBarostat, Error> {
        const ALLOWED_KEYS: &[&str] = &[
            "type",
            "pressure",
            "temperature",
            "timestep",
            "coupling",
            "compressibility",
            "constraints",
            "seed",
        ];
        for key in config.keys() {
            if !ALLOWED_KEYS.contains(&key.as_str()) {
                return Err(Error::from(format!(
                    "unknown key '{key}' in C-rescale barostat configuration"
                )));
            }
        }
        let pressure = extract::str("pressure", config, "C-rescale barostat")?;
        let pressure = units::from_str(pressure)?;
        let temperature = extract::str("temperature", config, "C-rescale barostat")?;
        let temperature = units::from_str(temperature)?;
        if !temperature.is_finite() || temperature <= 0.0 {
            return Err(Error::from("'temperature' must be positive in C-rescale barostat"));
        }
        let tau = extract::number("timestep", config, "C-rescale barostat")?;
        if !tau.is_finite() || tau <= 0.0 {
            return Err(Error::from("'timestep' must be positive in C-rescale barostat"));
        }
        let coupling = match config.get("coupling") {
            None => CRescaleCoupling::Isotropic,
            Some(value) => match value.as_str() {
                Some("isotropic") => CRescaleCoupling::Isotropic,
                Some("semi-isotropic") => CRescaleCoupling::SemiIsotropic,
                Some(other) => {
                    return Err(Error::from(format!(
                        "unknown C-rescale coupling '{other}' (use isotropic or semi-isotropic)"
                    )))
                }
                None => {
                    return Err(Error::from("'coupling' must be a string in C-rescale barostat"))
                }
            },
        };
        let compressibility = extract_optional_compressibility(config, "C-rescale barostat")?;
        let mut barostat = match (coupling, compressibility) {
            (CRescaleCoupling::Isotropic, None) => {
                CRescaleBarostat::isotropic(timestep, pressure, temperature, tau)
            }
            (CRescaleCoupling::SemiIsotropic, None) => {
                CRescaleBarostat::semi_isotropic(timestep, pressure, temperature, tau)
            }
            (mode, Some(comp)) => {
                CRescaleBarostat::new(timestep, pressure, temperature, tau, comp, mode)
            }
        };
        if let Some(seed_val) = config.get("seed") {
            let seed = seed_val.as_integer().filter(|&s| s >= 0).ok_or_else(|| {
                Error::from("'seed' must be a non-negative integer in C-rescale barostat")
            })?;
            barostat = barostat.with_seed(seed as u64);
        }
        // CRescaleBarostat includes the full step-averaged constraint virial directly.
        let policy = constraint_policy(config, "C-rescale barostat")?;
        Ok(barostat.with_constraint_policy(policy))
    }
}

impl FromToml for BerendsenThermostat {
    fn from_toml(config: &Table) -> Result<BerendsenThermostat, Error> {
        let temperature = extract::str("temperature", config, "Berendsen thermostat")?;
        let temperature = units::from_str(temperature)?;
        let tau = extract::number("timestep", config, "Berendsen thermostat")?;
        Ok(BerendsenThermostat::new(temperature, tau))
    }
}

impl FromToml for RescaleThermostat {
    fn from_toml(config: &Table) -> Result<RescaleThermostat, Error> {
        let temperature = extract::str("temperature", config, "rescale thermostat")?;
        let temperature = units::from_str(temperature)?;

        if let Some(tolerance) = config.get("tolerance") {
            let tolerance = tolerance
                .as_str()
                .ok_or(Error::from("'tolerance' must be a string rescale thermostat"))?;
            let tolerance = units::from_str(tolerance)?;

            Ok(RescaleThermostat::with_tolerance(temperature, tolerance))
        } else {
            Ok(RescaleThermostat::new(temperature))
        }
    }
}

impl FromToml for CSVRThermostat {
    fn from_toml(config: &Table) -> Result<CSVRThermostat, Error> {
        let temperature = extract::str("temperature", config, "CSVR thermostat")?;
        let temperature = units::from_str(temperature)?;
        let tau = extract::number("timestep", config, "CSVR thermostat")?;
        match config.get("seed") {
            None => Ok(CSVRThermostat::new(temperature, tau)),
            Some(value) => {
                let seed = value.as_integer().filter(|seed| *seed >= 0).ok_or_else(|| {
                    Error::from("'seed' must be a non-negative integer in CSVR thermostat")
                })?;
                Ok(CSVRThermostat::with_seed(temperature, tau, seed as u64))
            }
        }
    }
}

impl FromToml for Alternator<RemoveTranslation> {
    fn from_toml(config: &Table) -> Result<Alternator<RemoveTranslation>, Error> {
        let every = if config.contains_key("every") {
            extract::uint("every", config, "RemoveTranslation control")?
        } else {
            1
        };
        Ok(Alternator::new(every, RemoveTranslation))
    }
}

impl FromToml for Alternator<RemoveRotation> {
    fn from_toml(config: &Table) -> Result<Alternator<RemoveRotation>, Error> {
        let every = if config.contains_key("every") {
            extract::uint("every", config, "RemoveRotation control")?
        } else {
            1
        };
        Ok(Alternator::new(every, RemoveRotation))
    }
}

impl FromToml for Alternator<Rewrap> {
    fn from_toml(config: &Table) -> Result<Alternator<Rewrap>, Error> {
        let every = if config.contains_key("every") {
            extract::uint("every", config, "Rewrap control")?
        } else {
            1
        };
        Ok(Alternator::new(every, Rewrap))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use toml::value::Table;

    use crate::FromToml;
    use gumol_core::{DegreesOfFreedom, Molecule, Particle, System, UnitCell, Vector3D};
    use gumol_sim::md::MolecularDynamics;
    use gumol_sim::Propagator;

    fn water() -> System {
        let angle = 104.52_f64.to_radians();
        let oh = 0.9572;
        let mut system = System::with_cell(UnitCell::cubic(20.0));
        let mut molecule = Molecule::new(Particle::with_position("O", Vector3D::zero()));
        molecule
            .add_particle_bonded_to(0, Particle::with_position("H", Vector3D::new(oh, 0.0, 0.0)));
        molecule.add_particle_bonded_to(
            0,
            Particle::with_position("H", Vector3D::new(oh * angle.cos(), oh * angle.sin(), 0.0)),
        );
        system.add_molecule(molecule);
        system
    }

    fn propagator(text: &str) -> Result<MolecularDynamics, Error> {
        let config: Table = toml::from_str(text).expect("test toml");
        MolecularDynamics::from_toml(&config)
    }

    #[test]
    fn csvr_seed_is_checked_and_controls_the_stream() {
        fn thermostat(seed: &str) -> Result<CSVRThermostat, Error> {
            let config: Table =
                toml::from_str(&format!("temperature = '300 K'\ntimestep = 100\nseed = {seed}\n"))
                    .expect("test toml");
            CSVRThermostat::from_toml(&config)
        }
        let mut velocities = Vec::new();
        for seed in ["17", "17", "18"] {
            let mut system = water();
            system.particles_mut().velocity[0] = Vector3D::new(1.0, 0.0, 0.0);
            thermostat(seed).unwrap().apply(&mut system);
            velocities.push(system.particles().velocity[0]);
        }
        assert_eq!(velocities[0], velocities[1]);
        assert_ne!(velocities[0], velocities[2]);
        assert!(thermostat("-1").is_err());
        assert!(thermostat("'17'").is_err());
    }

    #[test]
    fn hydrogen_bond_constraints_reduce_degrees_of_freedom() {
        let md = propagator(
            r#"
            timestep = "2 fs"
            integrator = {type = "VelocityVerlet", constraints = "hydrogen-bonds"}
            "#,
        )
        .expect("constraints");
        assert_eq!(md.degrees_of_freedom(&water()), DegreesOfFreedom::Frozen(3));
    }

    #[test]
    fn missing_constraints_keep_particle_degrees_of_freedom() {
        let md = propagator(
            r#"
            timestep = "2 fs"
            integrator = {type = "VelocityVerlet"}
            "#,
        )
        .expect("default integrator");
        assert_eq!(md.degrees_of_freedom(&water()), DegreesOfFreedom::Particles);
    }

    #[test]
    fn unknown_constraints_are_rejected() {
        let Err(error) = propagator(
            r#"
            timestep = "2 fs"
            integrator = {type = "VelocityVerlet", constraints = "all-bonds"}
            "#,
        ) else {
            panic!("unknown constraints were accepted");
        };
        assert!(error.to_string().contains("unknown constraints"), "{error}");
    }

    #[test]
    fn verlet_rejects_constraints() {
        let Err(error) = propagator(
            r#"
            timestep = "2 fs"
            integrator = {type = "Verlet", constraints = "hydrogen-bonds"}
            "#,
        ) else {
            panic!("Verlet accepted hydrogen-bond constraints");
        };
        assert!(error.to_string().contains("VelocityVerlet"), "{error}");
    }

    #[test]
    fn constrained_barostats_require_diagnostic_override() {
        for kind in ["BerendsenBarostat", "AnisoBerendsenBarostat"] {
            for override_field in ["", ", allow_uncorrected_constraint_pressure = false"] {
                let text = format!(
                    "timestep = '2 fs'\nintegrator = {{type = '{kind}', pressure = '1 bar', \
                     timestep = 500, constraints = 'hydrogen-bonds'{override_field}}}"
                );
                let Err(error) = propagator(&text) else {
                    panic!("{kind} accepted unacknowledged constrained pressure");
                };
                assert!(error.to_string().contains("omits the constraint virial"), "{error}");
            }
            let text = format!(
                "timestep = '2 fs'\nintegrator = {{type = '{kind}', pressure = '1 bar', \
                 timestep = 500, constraints = 'hydrogen-bonds', \
                 allow_uncorrected_constraint_pressure = true}}"
            );
            let md = propagator(&text).expect("explicit diagnostic override");
            assert_eq!(md.degrees_of_freedom(&water()), DegreesOfFreedom::Frozen(3));

            let bad_type = text.replace(
                "allow_uncorrected_constraint_pressure = true",
                "allow_uncorrected_constraint_pressure = 'true'",
            );
            let Err(error) = propagator(&bad_type) else {
                panic!("{kind} accepted a non-boolean override");
            };
            assert!(error.to_string().contains("must be a boolean"), "{error}");

            let unconstrained = format!(
                "timestep = '2 fs'\nintegrator = {{type = '{kind}', pressure = '1 bar', timestep = 500}}"
            );
            assert!(propagator(&unconstrained).is_ok(), "unconstrained {kind}");
        }
    }

    #[test]
    fn semi_isotropic_coupling_is_opt_in() {
        use crate::FromTomlWithData;
        use gumol_sim::md::BarostatCoupling;

        let config: Table = toml::from_str(
            r#"
            pressure = "1 atm"
            timestep = 500
            coupling = "semi-isotropic"
            "#,
        )
        .expect("toml");
        let barostat = AnisoBerendsenBarostat::from_toml(&config, 2.0).expect("barostat");
        assert_eq!(barostat.coupling(), BarostatCoupling::SemiIsotropic);
    }

    #[test]
    fn reference_linear_scaling_requires_semi_isotropic_and_positive_tau() {
        for (coupling, scaling, tau, allowed) in [
            ("semi-isotropic", "reference-linear", "500", true),
            ("semi-isotropic", "legacy", "500", true),
            ("anisotropic", "reference-linear", "500", false),
            ("semi-isotropic", "reference-linear", "0", false),
            ("semi-isotropic", "invalid", "500", false),
        ] {
            let text = format!(
                "pressure = '1 bar'\ntimestep = {tau}\ncoupling = '{coupling}'\nscaling = '{scaling}'"
            );
            let config: Table = toml::from_str(&text).unwrap();
            assert_eq!(AnisoBerendsenBarostat::from_toml(&config, 2.0).is_ok(), allowed, "{text}");
        }
    }
}
