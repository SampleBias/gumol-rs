// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Optional TOML-driven radiation reporting: environment summary and sampled tracks.

use gumol_core::{CellShape, System, Vector3D};
use log::{info, warn};
use rand::rngs::StdRng;
use rand::Rng;
use rand::SeedableRng;
use rand_distr::{Distribution, UnitSphere};

use super::environment::{
    deep_space_gcr, leo_trapped, mars_surface, solar_maximum, SpaceRadiationEnvironment,
};
use super::radicals::{RadicalKinetics, RadicalSpecies, WaterRadiolysis};
use super::track::TrackGenerator;

/// Summary metrics produced by [`evaluate_radiation_report`].
#[derive(Debug, Clone)]
pub struct RadiationReportSummary {
    /// Resolved environment preset display name.
    pub environment_name: String,
    /// Estimated dose rate in Gy/day.
    pub dose_rate_gy_per_day: f64,
    /// Number of primary events sampled and traced.
    pub sampled_events: usize,
    /// Total energy deposited across all sampled tracks (eV).
    pub total_deposited_ev: f64,
    /// Total radiolytic hydroxyl radical (`•OH`) yield across sampled tracks.
    pub hydroxyl_yield: f64,
    /// Total radiolytic hydrated electron (`e⁻_aq`) yield across sampled tracks.
    pub hydrated_electron_yield: f64,
    /// Total radiolytic hydrogen peroxide (`H₂O₂`) yield across sampled tracks.
    pub hydrogen_peroxide_yield: f64,
    /// Total radiolytic superoxide (`O₂⁻•`) yield across sampled tracks.
    pub superoxide_yield: f64,
    /// SOD3 protection factor at physiological $10\,\mu\text{M}$ over $1\,\mu\text{s}$.
    pub sod_protection_factor: f64,
}

/// Settings for the CLI / TOML **radiation phase** (environment log + optional track samples).
///
/// Parsed from an optional `[radiation]` table in the main input file. This phase runs on the
/// CPU before the MD/MC propagator and does **not** modify atomic positions or the force field.
#[derive(Debug, Clone)]
pub struct RadiationTomlSettings {
    /// When `true`, run [`run_radiation_report`] after loading the system.
    pub enabled: bool,
    /// Preset name: `deep_space_gcr`, `leo_trapped`, `solar_maximum`, `mars_surface` (aliases
    /// such as `gcr` / `mars` are accepted). Required when `enabled` is `true`.
    pub environment: Option<String>,
    /// Number of stochastic primary particles to sample and trace through the simulation box.
    /// If `0`, only the environment summary and dose-rate line are logged.
    pub sample_events: usize,
    /// RNG seed for reproducible `sample_events` (uniform direction, entry point, spectrum draw).
    pub seed: u64,
    /// Override track box size in Å. If `None`, the smallest orthorhombic edge of the system
    /// unit cell is used when available.
    pub cell_length_angstrom: Option<f64>,
}

impl Default for RadiationTomlSettings {
    fn default() -> Self {
        RadiationTomlSettings {
            enabled: false,
            environment: None,
            sample_events: 0,
            seed: 42,
            cell_length_angstrom: None,
        }
    }
}

/// Build a [`SpaceRadiationEnvironment`] from a preset string (case-insensitive, `-` → `_`).
pub fn environment_from_preset(name: &str) -> Result<SpaceRadiationEnvironment, String> {
    let key = name.trim().to_ascii_lowercase().replace('-', "_");
    match key.as_str() {
        "deep_space_gcr" | "gcr" => Ok(deep_space_gcr()),
        "leo_trapped" | "leo" => Ok(leo_trapped()),
        "solar_maximum" | "solar_max" | "spe" => Ok(solar_maximum()),
        "mars_surface" | "mars" => Ok(mars_surface()),
        other => Err(format!(
            "unknown radiation environment '{other}' (use deep_space_gcr, leo_trapped, \
             solar_maximum, mars_surface)"
        )),
    }
}

fn infer_cell_length(system: &System) -> Option<f64> {
    let cell = &system.cell;
    if cell.is_infinite() {
        return None;
    }
    match cell.shape() {
        CellShape::Orthorhombic | CellShape::Triclinic => {
            let a = cell.a();
            let b = cell.b();
            let c = cell.c();
            if a <= 0.0 || b <= 0.0 || c <= 0.0 {
                None
            } else {
                Some(a.min(b).min(c))
            }
        }
        CellShape::Infinite => None,
    }
}

/// Build a stable, multi-line text summary of a radiation environment.
///
/// Intended for CLI logging (Dev 07): field order and labels are fixed so
/// downstream tests can match against golden strings.
pub fn format_environment_report(env: &SpaceRadiationEnvironment) -> String {
    let mut lines = Vec::new();
    lines.push(format!("environment: {}", env.name));
    lines.push(format!("components: {}", env.num_components()));
    for comp in &env.components {
        lines.push(format!(
            "  component: {} weight={:.4} flux={:.6e}",
            comp.name,
            comp.weight,
            comp.spectrum.total_flux()
        ));
    }
    lines.push(format!("dose_rate_gy_per_day: {:.6e}", env.estimated_dose_rate_gy_per_day()));
    lines.join("\n")
}

/// Stable text representation of [`RadiationTomlSettings`] for logging/tests.
pub fn format_radiation_settings(settings: &RadiationTomlSettings) -> String {
    format!(
        "enabled={} environment={:?} sample_events={} seed={} cell_length={:?}",
        settings.enabled,
        settings.environment,
        settings.sample_events,
        settings.seed,
        settings.cell_length_angstrom,
    )
}

/// Log environment metadata and optionally sample [`super::track::RadiationTrack`]s,
/// coupled with [`WaterRadiolysis`] radical generation and [`RadicalKinetics`] SOD3 protection.
///
/// Returns `Err` for invalid configuration (e.g. enabled without `environment`, or
/// `sample_events > 0` with no usable box size).
pub fn evaluate_radiation_report(
    settings: &RadiationTomlSettings,
    system: &System,
) -> Result<Option<RadiationReportSummary>, String> {
    if !settings.enabled {
        return Ok(None);
    }
    let env_name = settings.environment.as_deref().ok_or_else(|| {
        "radiation.enabled = true requires 'environment' (e.g. mars_surface)".to_string()
    })?;
    let env = environment_from_preset(env_name)?;
    info!("{}", format_environment_report(&env));

    let dose_rate_gy_per_day = env.estimated_dose_rate_gy_per_day();
    let kinetics = RadicalKinetics::with_sod(1.0e-5);
    let sod_protection_factor = kinetics.protection_factor(1.0e-6);

    if settings.sample_events == 0 {
        info!("radiation.sample_events = 0 — skipping stochastic track samples");
        return Ok(Some(RadiationReportSummary {
            environment_name: env.name,
            dose_rate_gy_per_day,
            sampled_events: 0,
            total_deposited_ev: 0.0,
            hydroxyl_yield: 0.0,
            hydrated_electron_yield: 0.0,
            hydrogen_peroxide_yield: 0.0,
            superoxide_yield: 0.0,
            sod_protection_factor,
        }));
    }

    let cell_length = settings
        .cell_length_angstrom
        .or_else(|| infer_cell_length(system))
        .filter(|&l| l > 0.0)
        .ok_or_else(|| {
            "radiation: set cell_length (Å) or a finite orthorhombic/triclinic unit cell — \
             cannot infer track box size"
                .to_string()
        })?;

    let mut rng = StdRng::seed_from_u64(settings.seed);
    let radiolysis = WaterRadiolysis::new();

    let mut sampled_events = 0usize;
    let mut total_deposited_ev = 0.0;
    let mut hydroxyl_yield = 0.0;
    let mut hydrated_electron_yield = 0.0;
    let mut hydrogen_peroxide_yield = 0.0;
    let mut superoxide_yield = 0.0;

    for i in 0..settings.sample_events {
        let u_c: f64 = rng.gen();
        let u_e: f64 = rng.gen();
        let Some(particle) = env.sample_event(u_c, u_e) else {
            warn!("radiation sample {}: environment returned no particle", i + 1);
            continue;
        };

        let entry = Vector3D::new(
            rng.gen::<f64>() * cell_length,
            rng.gen::<f64>() * cell_length,
            rng.gen::<f64>() * cell_length,
        );
        let dir_v = UnitSphere.sample(&mut rng);
        let direction = Vector3D::new(dir_v[0], dir_v[1], dir_v[2]);

        let mut gen = TrackGenerator::new(cell_length);
        gen.set_straggling_seed(settings.seed.wrapping_add(i as u64 + 1));
        let track = gen.generate(particle, entry, direction);
        let inventory = radiolysis.generate_from_track(&track);

        sampled_events += 1;
        total_deposited_ev += track.total_deposited_ev;
        hydroxyl_yield += inventory.total_count(RadicalSpecies::Hydroxyl);
        hydrated_electron_yield += inventory.total_count(RadicalSpecies::HydratedElectron);
        hydrogen_peroxide_yield += inventory.total_count(RadicalSpecies::HydrogenPeroxide);
        superoxide_yield += inventory.total_count(RadicalSpecies::Superoxide);

        info!(
            "radiation sample {}: {} — segments={}, deposited={:.1} eV, mean LET={:.2} keV/µm, •OH={:.1}, O₂⁻•={:.2}",
            i + 1,
            track.particle,
            track.segments.len(),
            track.total_deposited_ev,
            track.mean_let(),
            inventory.total_count(RadicalSpecies::Hydroxyl),
            inventory.total_count(RadicalSpecies::Superoxide),
        );
    }

    info!(
        "radiation radiolysis summary: events={}, total_deposited={:.1} eV, •OH={:.1}, e⁻_aq={:.1}, H₂O₂={:.1}, O₂⁻•={:.2}, SOD3_PF(10µM,1µs)={:.1}x",
        sampled_events,
        total_deposited_ev,
        hydroxyl_yield,
        hydrated_electron_yield,
        hydrogen_peroxide_yield,
        superoxide_yield,
        sod_protection_factor,
    );

    Ok(Some(RadiationReportSummary {
        environment_name: env.name,
        dose_rate_gy_per_day,
        sampled_events,
        total_deposited_ev,
        hydroxyl_yield,
        hydrated_electron_yield,
        hydrogen_peroxide_yield,
        superoxide_yield,
        sod_protection_factor,
    }))
}

/// Log environment metadata and optionally sample [`super::track::RadiationTrack`]s through the box.
///
/// Returns `Err` for invalid configuration (e.g. enabled without `environment`, or
/// `sample_events > 0` with no usable box size).
pub fn run_radiation_report(
    settings: &RadiationTomlSettings,
    system: &System,
) -> Result<(), String> {
    evaluate_radiation_report(settings, system).map(|_| ())
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::System;

    #[test]
    fn environment_report_format_stable() {
        let env = environment_from_preset("mars_surface").unwrap();
        let report = format_environment_report(&env);
        assert!(report.starts_with("environment: Mars Surface"));
        assert!(report.contains("components: 2"));
        assert!(report.contains("dose_rate_gy_per_day:"));
        // Golden substring check for CLI stability
        assert!(report.contains("component: GCR protons (Mars)"));
    }

    #[test]
    fn radiation_settings_format_stable() {
        let settings = RadiationTomlSettings {
            enabled: true,
            environment: Some("deep_space_gcr".to_string()),
            sample_events: 10,
            seed: 123,
            cell_length_angstrom: Some(50.0),
        };
        let s = format_radiation_settings(&settings);
        assert_eq!(
            s,
            "enabled=true environment=Some(\"deep_space_gcr\") sample_events=10 seed=123 cell_length=Some(50.0)"
        );
    }

    #[test]
    fn preset_mars() {
        let env = environment_from_preset("Mars-Surface").unwrap();
        assert!(env.name.contains("Mars"));
    }

    #[test]
    fn report_disabled_noop() {
        let s = RadiationTomlSettings::default();
        let system = System::new();
        run_radiation_report(&s, &system).unwrap();
    }

    #[test]
    fn report_enabled_needs_env() {
        let s = RadiationTomlSettings {
            enabled: true,
            ..Default::default()
        };
        let system = System::new();
        assert!(run_radiation_report(&s, &system).is_err());
    }

    #[test]
    fn report_mars_samples_deterministic_smoke() {
        use gumol_core::UnitCell;
        let system = System::with_cell(UnitCell::cubic(40.0));

        let settings = RadiationTomlSettings {
            enabled: true,
            environment: Some("mars_surface".to_string()),
            sample_events: 4,
            seed: 99_001,
            cell_length_angstrom: Some(40.0),
            ..Default::default()
        };
        let summary = evaluate_radiation_report(&settings, &system)
            .expect("mars + samples should run")
            .expect("enabled radiation should produce summary");
        assert_eq!(summary.sampled_events, 4);
        assert!(summary.total_deposited_ev > 0.0);
        assert!(summary.hydroxyl_yield > 0.0);
        assert!(summary.hydrated_electron_yield > 0.0);
        assert!(summary.sod_protection_factor > 1.0);
    }

    #[test]
    fn environment_presets_are_finite() {
        for name in [
            "deep_space_gcr",
            "leo_trapped",
            "solar_maximum",
            "mars_surface",
        ] {
            let env = environment_from_preset(name).unwrap_or_else(|e| panic!("{name}: {e}"));
            let dr = env.estimated_dose_rate_gy_per_day();
            assert!(dr.is_finite() && dr >= 0.0, "{name}: dose_rate_gy_per_day={dr}");
        }
    }
}
