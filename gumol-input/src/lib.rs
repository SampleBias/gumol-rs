// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Input system for gumol using TOML as a language

#![warn(
    missing_docs,
    trivial_casts,
    unused_import_braces,
    variant_size_differences
)]
#![warn(unused_qualifications, unused_results, rust_2018_idioms)]
// Clippy configuration
#![warn(clippy::all, clippy::pedantic)]
// Not embed software, integer and float arithmetic are allowed
#![allow(clippy::float_arithmetic, clippy::indexing_slicing)]
// Cast issues
#![allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
#![allow(clippy::cast_sign_loss, clippy::cast_possible_wrap)]
// Style issues
#![allow(clippy::shadow_reuse, clippy::shadow_same, clippy::shadow_unrelated)]
#![allow(clippy::use_self, clippy::redundant_field_names, clippy::or_fun_call)]
#![allow(
    clippy::needless_return,
    clippy::needless_range_loop,
    clippy::doc_markdown
)]
#![allow(clippy::missing_docs_in_private_items, clippy::module_name_repetitions)]
#![allow(
    clippy::new_without_default,
    clippy::range_plus_one,
    clippy::missing_panics_doc
)]
#![allow(clippy::if_not_else, clippy::redundant_closure_for_method_calls)]
#![allow(clippy::must_use_candidate, clippy::return_self_not_must_use)]
#![allow(clippy::missing_errors_doc)]
// deny(warnings) in doc tests
#![doc(test(attr(deny(warnings))))]
#![doc(test(attr(allow(unused_variables))))]

use toml::value::Table;

macro_rules! try_io {
    ($expr: expr, $path: expr) => {
        match $expr {
            Ok(val) => val,
            Err(err) => {
                return Err(Error::from((err, $path)));
            }
        }
    };
}

mod alternator;
mod amber;
mod analysis;
mod error;
mod extract;
mod interactions;
mod metal;
mod simulations;
mod study;
mod verified_amber;

#[cfg(feature = "pme")]
pub use self::amber::read_amber_with_pme_order;
pub use self::amber::{read_amber, AmberCoulomb, AmberOptions};
pub use self::amber::{read_amber_with_nonbonded_options, AmberNonbondedOptions};
pub use self::analysis::parse_analysis_strict;

pub use self::error::Error;
pub use self::interactions::InteractionsInput;
pub use self::simulations::{setup_agent_logger, setup_default_logger};
pub use self::simulations::{Config, Input};
pub use self::study::{
    read_study, study_cells_from_str, ConditionKind, ConstructRole, Study, StudyCell, StudyRole,
};
pub use self::verified_amber::{
    validate_amber_variable_smoke_budget, AmberDiagnosticCapture, AmberDiagnosticSession,
    AmberSystemRecipe, DiagnosticMdSettings, ExperimentalAmberVariableSession, VerifiedAmberSystem,
    AMBER_DIAGNOSTIC_MAX_ATOMS, AMBER_DIAGNOSTIC_MAX_STEPS, AMBER_VARIABLE_SMOKE_MAX_ATOMS,
    AMBER_VARIABLE_SMOKE_MAX_PARTICLE_STEPS, AMBER_VARIABLE_SMOKE_MAX_STEPS,
    EXPERIMENTAL_VARIABLE_COMPRESSIBILITY_PER_BAR, EXPERIMENTAL_VARIABLE_LATERAL_BAR,
    EXPERIMENTAL_VARIABLE_NORMAL_BAR, EXPERIMENTAL_VARIABLE_TAU_FS,
};

/// Convert a TOML table to a Rust type.
pub trait FromToml: Sized {
    /// Do the conversion from `table` to Self.
    fn from_toml(table: &Table) -> Result<Self, Error>;
}

/// Convert a TOML table and some additional owned data to a Rust type.
pub trait FromTomlWithData: Sized {
    /// The type of the additional data needed.
    type Data;
    /// Do the conversion from `table` and `data` to Self.
    fn from_toml(table: &Table, data: Self::Data) -> Result<Self, Error>;
}

/// Convert a TOML table to a Rust type using information from an additional reference.
pub trait FromTomlWithRefData: Sized {
    /// The type of the additional data needed.
    type Data;
    /// Do the conversion from `table` and `data` to Self.
    fn from_toml(table: &Table, data: &Self::Data) -> Result<Self, Error>;
}

fn validate(config: &Table) -> Result<(), Error> {
    validate_finite(&toml::Value::Table(config.clone()))?;
    let input = config.get("input").ok_or(Error::from("missing 'input' table"))?;

    let version = input
        .get("version")
        .ok_or(Error::from("missing 'version' key in 'input' table"))?;

    let version = version.as_integer().ok_or(Error::from("'input.version' must be an integer"))?;

    if version != 1 {
        return Err(Error::from(format!(
            "can only read version 1 of input, got version {version}"
        )));
    }
    Ok(())
}

fn validate_finite(value: &toml::Value) -> Result<(), Error> {
    match value {
        toml::Value::Float(v) if !v.is_finite() => {
            return Err(Error::from("numeric parameters must be finite"))
        }
        toml::Value::Array(values) => {
            for value in values {
                validate_finite(value)?;
            }
        }
        toml::Value::Table(values) => {
            for value in values.values() {
                validate_finite(value)?;
            }
        }
        _ => {}
    }
    Ok(())
}
