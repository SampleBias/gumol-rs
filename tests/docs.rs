// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Checking that the documentation tutorials run
use gumol::input::Input;

use std::path::Path;
use std::sync::{Mutex, Once};
static START: Once = Once::new();
// Tutorial inputs write relative output files (`trajectory.xyz`, `energy.dat`) into the
// process working directory, so serialize test execution to prevent concurrent clobbering.
static DOCS_LOCK: Mutex<()> = Mutex::new(());

struct Cleaner {
    files: Vec<&'static str>,
}

impl Cleaner {
    fn new(files: Vec<&'static str>) -> Cleaner {
        Cleaner { files }
    }
}

impl Drop for Cleaner {
    fn drop(&mut self) {
        for file in &self.files {
            let _ = std::fs::remove_file(file);
        }
    }
}

#[test]
fn argon() {
    let _guard = DOCS_LOCK.lock().unwrap_or_else(|e| e.into_inner());
    START.call_once(::env_logger::init);
    let _cleaner = Cleaner::new(vec!["energy.dat", "trajectory.xyz"]);
    let path = Path::new(file!())
        .parent()
        .unwrap()
        .join("..")
        .join("doc")
        .join("src")
        .join("data")
        .join("argon.toml");
    let mut config = Input::new(path).unwrap().read().unwrap();

    config.simulation.run(&mut config.system, 1);
}

#[test]
fn nacl() {
    let _guard = DOCS_LOCK.lock().unwrap_or_else(|e| e.into_inner());
    START.call_once(::env_logger::init);
    let _cleaner = Cleaner::new(vec!["trajectory.xyz"]);
    let path = Path::new(file!())
        .parent()
        .unwrap()
        .join("..")
        .join("doc")
        .join("src")
        .join("data")
        .join("nacl.toml");
    let mut config = Input::new(path).unwrap().read().unwrap();

    config.simulation.run(&mut config.system, 1);
}

#[test]
fn water() {
    let _guard = DOCS_LOCK.lock().unwrap_or_else(|e| e.into_inner());
    START.call_once(::env_logger::init);
    let _cleaner = Cleaner::new(vec!["trajectory.xyz"]);
    let path = Path::new(file!())
        .parent()
        .unwrap()
        .join("..")
        .join("doc")
        .join("src")
        .join("data")
        .join("water.toml");
    let mut config = Input::new(path).unwrap().read().unwrap();

    config.simulation.run(&mut config.system, 1);
}
