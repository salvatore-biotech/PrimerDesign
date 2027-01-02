//! Core types of PrimerDesign: bases, sequences, reaction chemistry, design
//! configuration, targets and errors.
//!
//! Every type is plain owned data (`Send + Sync`), there is no global state, and
//! no function panics or terminates the process on malformed input.
#![forbid(unsafe_code)]

mod base;
mod chemistry;
mod config;
mod error;
mod polymerase;
mod sequence;
mod target;

pub use base::{Base, IupacBase};
pub use chemistry::{
    Chemistry, DMSO_FACTOR_CHESTER_MARSHAK, DMSO_FACTOR_VON_AHSEN, FreeMgModel, MAX_SALT_MM,
    MAX_STRAND_NM, MIN_ION_MOLAR, MonovalentSalt, OWCZARZY_MG_DNTP_KA,
};
pub use config::{
    Bounds, DesignConfig, JunctionMode, JunctionRule, ProbeConfig, QPCR_MAX_TM_DIFFERENCE, TmModel,
};
pub use error::{PrimerError, Result};
pub use polymerase::{PolymeraseProfile, SaltOverride};
pub use sequence::{DnaSequence, MAX_EXPANDED_BASES};
pub use target::{Junction, NormalizedTarget, SeqTarget, Warning};

#[cfg(test)]
mod tests;
