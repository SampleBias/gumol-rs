// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Workflows that sit on a native PDB topology.
//!
//! CMAP corrections and reference-checked dosimetry live here. Direct
//! ionization stays in a later phase of the advanced radiation plan.

pub mod cmap;
pub mod dosimetry;
