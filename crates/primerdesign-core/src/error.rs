//! Typed errors shared by all PrimerDesign library crates.

use std::path::PathBuf;

/// Result alias used across the workspace.
pub type Result<T, E = PrimerError> = std::result::Result<T, E>;

/// Every failure a library crate can report.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum PrimerError {
    /// The sequence is shorter than the model requires.
    #[error("sequence too short: {len} nt, at least {min} required")]
    SequenceTooShort {
        /// Length received.
        len: usize,
        /// Minimum accepted length.
        min: usize,
    },
    /// A sequence longer than the operation accepts.
    #[error("sequence too long: {len} nt, at most {max}")]
    SequenceTooLong {
        /// Length received.
        len: usize,
        /// Largest accepted length.
        max: usize,
    },
    /// A byte that is not an IUPAC DNA code.
    #[error("invalid base 0x{byte:02x} at position {position}")]
    InvalidBase {
        /// 0-based position.
        position: usize,
        /// Offending byte.
        byte: u8,
    },
    /// A degenerate base where only A, C, G or T are meaningful.
    #[error("ambiguous base at position {position} is not allowed here")]
    AmbiguousBase {
        /// 0-based position.
        position: usize,
    },
    /// Neither monovalent cations nor free Mg2+ are present.
    #[error("zero ionic strength: no monovalent cations and no free Mg2+")]
    ZeroIonicStrength,
    /// A numeric or structural parameter outside its domain.
    #[error("invalid parameter `{name}`: {reason}")]
    InvalidParameter {
        /// Parameter name.
        name: &'static str,
        /// Why it was rejected.
        reason: String,
    },
    /// A computation produced NaN or infinity.
    #[error("non-finite result while computing {what}")]
    NonFinite {
        /// Quantity being computed.
        what: &'static str,
    },
    /// An interval that does not fit in the template.
    #[error("{what} interval {start}..{end} is empty or outside a sequence of {len} nt")]
    RangeOutOfBounds {
        /// Interval list name.
        what: &'static str,
        /// Start (0-based, inclusive).
        start: usize,
        /// End (exclusive).
        end: usize,
        /// Sequence length.
        len: usize,
    },
    /// An interval list longer than the configured limit.
    #[error("{count} {what} intervals exceed the limit of {max}")]
    TooManyIntervals {
        /// Interval list name.
        what: &'static str,
        /// Number received.
        count: usize,
        /// Configured limit.
        max: usize,
    },
    /// A degenerate sequence with too many concrete expansions.
    #[error("degenerate sequence expands to more than {max} concrete sequences")]
    TooManyExpansions {
        /// Configured limit.
        max: usize,
    },
    /// A k-mer list or other binary index that does not follow its format.
    #[error("corrupt index{}: {reason}", path.as_ref().map(|p| format!(" {}", p.display())).unwrap_or_default())]
    CorruptIndex {
        /// File involved, when the data came from one.
        path: Option<PathBuf>,
        /// What is wrong.
        reason: String,
    },
    /// The caller asked the run to stop.
    #[error("cancelled")]
    Cancelled,
    /// Filesystem failure, with the full path.
    #[error("I/O error on {}: {source}", path.display())]
    Io {
        /// File involved.
        path: PathBuf,
        /// Underlying error.
        #[source]
        source: std::io::Error,
    },
}
