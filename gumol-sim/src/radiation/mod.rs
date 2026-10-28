// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Radiation-environment simulation toolkit.
//!
//! Gumol’s **radiation layer** composes with **any** [`gumol_core::System`] you
//! load from PDB/XYZ (Chemfiles) or build in code—provided interactions are
//! parameterized. Typical uses: **materials cascades**, **radiolysis + bulk
//! kinetics** near a solute, and **hypothesis testing** for engineered
//! biomolecules under ionizing-radiation–like insults (validated separately in
//! the lab).
//!
//! For what is regression-tested versus exploratory in CI, see **`doc/VALIDATION.md`**
//! at the Gumol workspace root.
//!
//! **Core building blocks:**
//!
//! - [`PKAInjection`] -- Primary knock-on atom for cascade starts.
//! - [`CascadeSimulation`] -- ZBL-class potentials, electronic stopping,
//!   adaptive timestep, damage analysis workflow.
//! - [`DamageAnalysis`] -- Wigner-Seitz–style defect accounting (vacancies,
//!   interstitials, replacements).
//! - [`RadiationParticle`], [`RadiationTrack`] -- Particle types and tracks
//!   with Bethe-Bloch-style energy deposition.
//! - [`SpaceRadiationEnvironment`] -- GCR, SPE, trapped belt, Mars-style
//!   presets; sampling and dose-rate estimates.
//! - [`WaterRadiolysis`], [`RadicalInventory`], [`RadicalKinetics`] --
//!   G-value radical generation, spatial inventory, scavenging kinetics.

mod pka;
pub use self::pka::PKAInjection;

mod cascade;
pub use self::cascade::{CascadeConfig, CascadePhase, CascadeReport, CascadeSimulation};

mod damage;
pub use self::damage::{DamageAnalysis, DamageReport, DefectType};

pub mod track;
pub use self::track::{
    nearest_atom, RadiationParticle, RadiationTrack, TrackGenerator, TrackSegment,
};

pub mod environment;
pub use self::environment::{
    deep_space_gcr, leo_trapped, mars_surface, solar_maximum, EnergySpectrum, RadiationComponent,
    SpaceRadiationEnvironment,
};

mod report;
pub use self::report::{
    environment_from_preset, evaluate_radiation_report, format_environment_report,
    format_radiation_settings, run_radiation_report, RadiationReportSummary, RadiationTomlSettings,
};

pub mod advanced;
pub mod radicals;
pub use self::radicals::{
    LocalizedRadical, RadicalInventory, RadicalKinetics, RadicalSpecies, WaterRadiolysis,
};
mod site_index;
