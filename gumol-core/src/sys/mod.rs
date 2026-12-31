// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Representations of a simulated system

mod config;
pub use self::config::*;

mod force_provider;
pub use self::force_provider::{
    BondConstraintDesc, ConstraintTopologyDesc, ForceError, ForceProvider, GpuResidentStepOutput,
    WaterConstraintDesc,
};

mod atom_label;
mod bilayer;
mod metal;
mod system;
pub use self::atom_label::AtomLabel;
pub use self::bilayer::*;
pub use self::metal::*;
pub use self::system::DegreesOfFreedom;
pub use self::system::System;

mod interactions;
pub use self::interactions::ExplicitDihedral;
pub use self::interactions::Interactions;

mod energy;
pub use self::energy::EnergyEvaluator;

mod cache;
mod spatial_bins;
pub use self::cache::EnergyCache;

mod neighbor;
pub use self::neighbor::{
    build_cell_bins, cell_bin_dimensions, max_displacement_squared, NeighborList,
    NeighborListSource,
};

mod chfl;
pub use self::chfl::read_molecule;
pub use self::chfl::{OpenMode, Trajectory, TrajectoryBuilder};
pub use chemfiles::Error as TrajectoryError;

pub mod compute;
