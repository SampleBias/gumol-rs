// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Gumol is a classical molecular simulation engine that provides a solid
//! base for developing new algorithms and methods.
//!
//! Using Gumol, you can customize the behavior of all the algorithms in a
//! simulation (from force fields to barostats and Monte Carlo moves).
//!
//! Gumol goals are to be:
//!
//! - **Easy to extend**: the code is modular, object-oriented, well documented,
//!   well tested, open-source and readable;
//! - **Easy to use**: the user interface is nice, with human-oriented input
//!   files;
//! - **Stable**: it will never crash on a good input, and provides helpful
//!   error messages.

/// The full version of the crate, containing git state if available
pub static VERSION: &str = env!("GUMOL_FULL_GIT_VERSION");

pub mod input;
pub mod sim;

/// Re-export of [`gumol_gpu`] when built with `--features gpu` (for integration tests and embedders).
#[cfg(feature = "gpu")]
pub mod gpu {
    pub use gumol_gpu::*;
}

pub use gumol_core::*;
