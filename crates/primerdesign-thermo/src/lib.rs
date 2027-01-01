//! Thermodynamics of DNA duplexes: nearest neighbors (SantaLucia & Hicks 2004),
//! salt corrections (Owczarzy et al. 2004, 2008), Mg2+ chelation and
//! cosolvents (von Ahsen et al. 2001).
//!
//! All quantities are `f64`: ΔH° in kcal/mol, ΔS° in cal/(mol·K), ΔG° in
//! kcal/mol, temperatures in °C unless the name says Kelvin.
#![forbid(unsafe_code)]

mod duplex;
mod legacy;
mod melting;
mod motifs;
mod multiloop;
mod param;
mod salt;
pub mod tables;

pub use duplex::{Concentration, DuplexThermo, nearest_neighbor, primer_tm_c, tm_range_c};
pub use legacy::{gc_formula_tm_c, von_ahsen_sodium_equivalent_mm};
pub use melting::{MAX_MELT_LEN, Melting};
pub use motifs::{
    LoopKind, dangling_end_3p, dangling_end_5p, hairpin_loop, internal_mismatch, loop_dg37,
    special_hairpin, terminal_mismatch,
};
pub use multiloop::{
    MULTILOOP_A_DG37, MULTILOOP_B_DG37, MULTILOOP_C_DG37, MULTILOOP_OFFSET_DG37, MULTILOOP_TABLE_S2,
};
pub use param::{
    Aligned, GAS_CONSTANT, HELIX_INITIATION, KELVIN_OFFSET, NnParam, SYMMETRY_CORRECTION,
    T37_KELVIN, TERMINAL_AT,
};
pub use salt::{
    SALT_DS_PER_STACK, SaltCorrection, SaltRegime, adjusted_entropy, cosolvent_delta_tm_c,
    owczarzy_correction, salted_entropy,
};
