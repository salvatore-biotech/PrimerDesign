//! Primer pair design over a template.
//!
//! The pipeline has no global state: a [`Designer`] is immutable and `Sync`,
//! every worker owns its scratchpad, and the result does not depend on the
//! number of threads.
//!
//! 1. Candidates of both strands in parallel, filtered in order of cost.
//! 2. Spatial pair search over all product size ranges at once.
//! 3. Duplex checks in order of increasing penalty, with a bounded cache.
//! 4. Exact selection of the best set of pairs with distinct 3' ends.
#![forbid(unsafe_code)]

mod cache;
mod candidate;
mod library;
mod pairs;
mod probe;
mod quality;
mod saddle;
mod select;
mod settings;

pub use cache::{CompactPairEval, PairCache};
pub use candidate::{Candidate, OligoStats};
pub use library::{DEFAULT_MAX_LIBRARY_SCORE, MisprimingLibrary};
pub use pairs::{DesignResult, Designer, JunctionSite, JunctionUse, PairStats, PrimerPair, Sites};
pub use probe::Probe;
pub use quality::{Complementarity, Quality, complementarity};
pub use saddle::{Multiplex, SaddleSettings, badness, optimize_multiplex};
pub use select::{Conflict, Selection, select_pairs};
pub use settings::{EngineSettings, HairpinLimit, Objective, ScoringConditions};
