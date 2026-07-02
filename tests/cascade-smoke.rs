// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! End-to-end cascade smoke test via TOML input (Dev 08 / Dev 07 handoff).

use gumol::input::Input;
use gumol::sim::radiation::DamageAnalysis;

use std::path::Path;
use std::sync::Once;

static START: Once = Once::new();

#[test]
fn cascade_completes_without_panic() {
    START.call_once(::env_logger::init);

    let path = Path::new(file!())
        .parent()
        .unwrap()
        .join("data")
        .join("cascade")
        .join("smoke.toml");

    let mut config = Input::new(path).unwrap().read().unwrap();
    assert!(config.system.size() > 0, "cascade fixture should load a non-empty system");

    let damage = DamageAnalysis::new(&config.system);
    let step_before = config.system.step;

    config.simulation.run(&mut config.system, config.nsteps);

    // CascadePropagator runs the full workflow in setup(); step should advance.
    assert!(
        config.system.step > step_before,
        "cascade should advance system.step (before={step_before}, after={})",
        config.system.step
    );

    let report = damage.analyze(&config.system);
    assert_eq!(report.defects.len(), config.system.size());
    assert!(report.frenkel_pairs <= config.system.size());
}
