// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Library-level radiation report smoke tests (Dev 08 / Dev 07 `[radiation]` block).

use gumol::input::Input;
use gumol::sim::radiation::{
    environment_from_preset, format_environment_report, format_radiation_settings,
    run_radiation_report, RadiationTomlSettings,
};
use gumol::UnitCell;
use gumol::{System, Vector3D};

use std::path::Path;
use std::sync::Once;

static START: Once = Once::new();

#[test]
fn radiation_block_parses_from_toml() {
    START.call_once(::env_logger::init);

    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("gumol-input/tests/simulation/good/radiation.toml");
    let config = Input::new(path).unwrap().read().unwrap();

    let radiation = config
        .radiation
        .as_ref()
        .expect("radiation fixture should parse");
    assert!(!radiation.enabled);
    assert_eq!(radiation.environment.as_deref(), Some("mars_surface"));
    assert_eq!(radiation.sample_events, 4);
    assert_eq!(radiation.seed, 99);
    assert_eq!(radiation.cell_length_angstrom, Some(12.0));
}

#[test]
fn environment_presets_produce_stable_report() {
    for name in [
        "deep_space_gcr",
        "leo_trapped",
        "solar_maximum",
        "mars_surface",
    ] {
        let env = environment_from_preset(name).expect("preset should resolve");
        let report = format_environment_report(&env);
        assert!(report.starts_with("environment:"));
        assert!(report.contains("components:"));
        assert!(report.contains("dose_rate_gy_per_day:"));
        assert!(env.estimated_dose_rate_gy_per_day() > 0.0);
    }
}

#[test]
fn enabled_report_samples_tracks_deterministically() {
    START.call_once(|| {});

    let mut system = System::with_cell(UnitCell::cubic(40.0));
    let mut particle = gumol::Particle::new("Ar");
    particle.position = Vector3D::new(1.0, 1.0, 1.0);
    system.add_molecule(gumol::Molecule::new(particle));

    let settings = RadiationTomlSettings {
        enabled: true,
        environment: Some("mars_surface".to_string()),
        sample_events: 4,
        seed: 99_001,
        cell_length_angstrom: Some(40.0),
        ..RadiationTomlSettings::default()
    };

    let summary = format_radiation_settings(&settings);
    assert!(summary.contains("enabled=true"));
    assert!(summary.contains("mars_surface"));

    run_radiation_report(&settings, &system).expect("radiation report should succeed");
}

#[test]
fn enabled_radiation_fixture_runs_report() {
    START.call_once(::env_logger::init);

    let path = Path::new(file!())
        .parent()
        .unwrap()
        .join("data")
        .join("radiation")
        .join("enabled-mars.toml");

    let config = Input::new(path).unwrap().read().unwrap();
    let radiation = config.radiation.expect("enabled radiation fixture");
    assert!(radiation.enabled);
    run_radiation_report(&radiation, &config.system).expect("mars preset samples should run");
}
