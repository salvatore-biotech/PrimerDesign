//! Dynamic programming over SantaLucia & Hicks (2004) parameters.
//!
//! - [`ThalScratchpad`]: dimers, monomer folding and local template folding.
//! - [`DpalScratchpad`]: classic complementarity alignment.
//! - [`seed_hits`]: exact 3'-seed screen before any DP on long templates.
//!
//! Scratchpads own every buffer and are reused: after the first call of a given
//! size no heap allocation happens. They hold no global state; use one per
//! thread.
//!
//! # Energy model
//!
//! Helices contain Watson-Crick pairs only; G·T and other pairs are mismatches.
//! The structure reported is the one of lowest ΔG at the scoring temperature.
#![forbid(unsafe_code)]

mod dpal;
mod fold;
mod model;
mod seed;
mod thal;

pub use dpal::{DpalMode, DpalScores, DpalScratchpad};
pub use fold::{MAX_FOLD_LEN, TemplateFold};
pub use model::{DimerScoringMode, EnergyModel, Structure};
pub use seed::{SeedHit, SeedStrand, seed_hits};
pub use thal::{AlignMode, MAX_DIMER_CELLS, MAX_LOOP, ThalScratchpad};

#[cfg(test)]
mod tests;
