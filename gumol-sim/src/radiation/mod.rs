// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Radiation simulation toolkit.
//!
//! This module provides the building blocks for simulating radiation damage
//! in materials and biological systems:
//!
//! - [`PKAInjection`] -- Initialize a Primary Knock-on Atom with a given
//!   energy and direction to start a cascade.
//! - [`CascadeSimulation`] -- High-level orchestrator that wires together
//!   ZBL potentials, electronic stopping, adaptive timestep, and damage
//!   analysis into a complete cascade workflow.
//! - [`DamageAnalysis`] -- Wigner-Seitz cell analysis to quantify radiation
//!   damage: vacancies, interstitials, replacements, and displacements.
//! - [`RadiationParticle`], [`RadiationTrack`] -- Particle types and 3-D
//!   track structure with Bethe-Bloch energy deposition.
//! - [`SpaceRadiationEnvironment`] -- GCR, SPE, and trapped belt radiation
//!   environments with dose-rate estimation and event sampling.
//! - [`WaterRadiolysis`], [`RadicalInventory`], [`RadicalKinetics`] --
//!   G-value-based radical generation, spatial tracking, and SOD-catalyzed
//!   scavenging kinetics.

mod pka;
pub use self::pka::PKAInjection;

mod cascade;
pub use self::cascade::{CascadeSimulation, CascadeConfig, CascadePhase, CascadeReport};

mod damage;
pub use self::damage::{DamageAnalysis, DamageReport, DefectType};

pub mod track;
pub use self::track::{
    RadiationParticle, RadiationTrack, TrackSegment, TrackGenerator, nearest_atom,
};

pub mod environment;
pub use self::environment::{
    SpaceRadiationEnvironment, EnergySpectrum, RadiationComponent,
    deep_space_gcr, leo_trapped, solar_maximum, mars_surface,
};

pub mod radicals;
pub use self::radicals::{
    RadicalSpecies, LocalizedRadical, RadicalInventory,
    WaterRadiolysis, RadicalKinetics,
};
