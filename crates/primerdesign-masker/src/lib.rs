//! Template masking before primer design.
//!
//! - [`KmerList`]: sorted k-mer frequency lists, memory mapped.
//! - [`Masker`]: the logistic PCR failure model of Kõressaar et al. (2018).
//! - [`SnpSet`]: known variant positions.
//! - [`SpecificityChecker`]: off-target binding sites in small references.
//! - [`Genome`]: binding sites and amplicons in whole genomes.
//! - [`read_annotation`]: exon junctions of transcripts.
//!
//! The only `unsafe` code of the workspace is the memory mapping in `map`
//! and the call of the vectorized scan in `genome`.

mod annotation;
mod genome;
mod list;
#[allow(unsafe_code)]
mod map;
mod mask;
mod model;
mod records;
mod snp;
mod specificity;
mod word;

pub use annotation::{
    Transcript, accession, check_length, from_exons, missing, open_annotation, read_annotation,
};
pub use genome::{Amplicon, Genome, Progress, Site, SiteSearch, THREE_PRIME};
pub use list::{KmerList, read_counts, write_list};
pub use mask::{Mask, MaskExtent, Masker};
pub use model::FailureModel;
pub use records::{HEADER_LEN, KmerTable, MAGIC, RECORD_LEN};
pub use snp::{MAX_SNP_INTERVALS, SnpSet};
pub use specificity::{
    MAX_MISMATCHES, OffTarget, ReferenceScan, Sites, SpecificityChecker, Strand,
};
pub use word::{MAX_K, canonical, encode, reverse_complement};
