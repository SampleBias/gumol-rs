// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Radiation cascade simulation toolkit.
//!
//! This module provides the building blocks for simulating radiation damage
//! cascades in crystalline materials:
//!
//! - [`PKAInjection`] -- Initialize a Primary Knock-on Atom with a given
//!   energy and direction to start a cascade.
//! - [`CascadeSimulation`] -- High-level orchestrator that wires together
//!   ZBL potentials, electronic stopping, adaptive timestep, and damage
//!   analysis into a complete cascade workflow.
//! - [`DamageAnalysis`] -- Wigner-Seitz cell analysis to quantify radiation
//!   damage: vacancies, interstitials, replacements, and displacements.

mod pka;
pub use self::pka::PKAInjection;

mod cascade;
pub use self::cascade::{CascadeSimulation, CascadeConfig, CascadePhase, CascadeReport};

mod damage;
pub use self::damage::{DamageAnalysis, DamageReport, DefectType};
