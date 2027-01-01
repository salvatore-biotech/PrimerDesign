//! Template masking before primer design.
//!
//! - [`KmerList`]: sorted k-mer frequency lists, memory mapped.
//! - [`Masker`]: the logistic PCR failure model of Kõressaar et al. (2018).
//! - [`SnpSet`]: known variant positions.
//! - [`SpecificityChecker`]: off-target binding sites.
//!
//! The only `unsafe` code of the workspace is the memory mapping in `map`.

mod list;
#[allow(unsafe_code)]
mod map;
mod mask;
mod model;
mod records;
mod snp;
mod specificity;
mod word;

pub use list::{KmerList, read_counts, write_list};
pub use mask::{Mask, MaskExtent, Masker};
pub use model::FailureModel;
pub use records::{HEADER_LEN, KmerTable, MAGIC, RECORD_LEN};
pub use snp::{MAX_SNP_INTERVALS, SnpSet};
pub use specificity::{
    MAX_MISMATCHES, OffTarget, ReferenceScan, Sites, SpecificityChecker, Strand,
};
pub use word::{MAX_K, canonical, encode, reverse_complement};
