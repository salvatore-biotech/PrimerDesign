//! Applies the failure model along a template, separately for both strands.

use primerdesign_core::{Base, DnaSequence, PrimerError, Result};

use crate::list::KmerList;
use crate::model::FailureModel;
use crate::records::KmerTable;
use crate::word::encode;

const SHORT: usize = 11;
const LONG: usize = 16;

/// What gets masked when a 16-nt window fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MaskExtent {
    /// Only the position of the primer's 3' end (published default).
    #[default]
    ThreePrimeBase,
    /// The whole window.
    Window,
}

/// Masked template positions, in template coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mask {
    /// Positions a forward (left) primer should not end on.
    pub forward: Vec<bool>,
    /// Positions a reverse (right) primer should not end on, its 3' end being
    /// its leftmost template position.
    pub reverse: Vec<bool>,
}

impl Mask {
    /// A mask with nothing masked.
    #[must_use]
    pub fn clear(len: usize) -> Self {
        Self {
            forward: vec![false; len],
            reverse: vec![false; len],
        }
    }
}

/// The two lists and the model.
#[derive(Debug)]
pub struct Masker {
    list_11: KmerList,
    list_16: KmerList,
    model: FailureModel,
    extent: MaskExtent,
}

impl Masker {
    /// Checks that the lists hold 11-mers and 16-mers, the lengths the model
    /// was fitted on. It does not scan the records: see [`KmerList::verify`].
    pub fn new(
        list_11: KmerList,
        list_16: KmerList,
        model: FailureModel,
        extent: MaskExtent,
    ) -> Result<Self> {
        model.validate()?;
        for (list, k) in [(&list_11, SHORT), (&list_16, LONG)] {
            let found = list.table()?.k();
            if found != k {
                return Err(PrimerError::InvalidParameter {
                    name: "k-mer list",
                    reason: format!("{} holds {found}-mers, not {k}-mers", list.path().display()),
                });
            }
        }
        Ok(Self {
            list_11,
            list_16,
            model,
            extent,
        })
    }

    /// Masks `template`. Windows holding a degenerate base are not scored, and
    /// templates shorter than 16 nt are returned clear.
    pub fn mask(&self, template: &DnaSequence) -> Result<Mask> {
        let (short, long) = (self.list_11.table()?, self.list_16.table()?);
        // Degenerate codes become N, which `encode` refuses.
        let bases: Vec<Base> = template
            .codes()
            .iter()
            .map(|c| c.concrete().unwrap_or(Base::N))
            .collect();
        let mut mask = Mask::clear(bases.len());
        for (start, window) in bases.windows(LONG).enumerate() {
            let Some(word) = encode(window) else {
                continue;
            };
            // Forward primer: its 3' end is the right end of the window.
            if self.fails(short, long, &window[LONG - SHORT..], word) {
                self.cover(&mut mask.forward, start, start + LONG - 1);
            }
            // Reverse primer: the reverse complement of the window, whose 3'
            // end is the left end. Lists count both strands together.
            if self.fails(short, long, &window[..SHORT], word) {
                self.cover(&mut mask.reverse, start, start);
            }
        }
        Ok(mask)
    }

    fn fails(&self, short: KmerTable<'_>, long: KmerTable<'_>, end: &[Base], word: u64) -> bool {
        let f11 = encode(end).and_then(|w| short.frequency(w)).unwrap_or(0);
        let f16 = long.frequency(word).unwrap_or(0);
        self.model.probability(f11, f16) > self.model.cutoff
    }

    fn cover(&self, strand: &mut [bool], start: usize, end: usize) {
        let range = match self.extent {
            MaskExtent::ThreePrimeBase => end..end + 1,
            MaskExtent::Window => start..start + LONG,
        };
        if let Some(positions) = strand.get_mut(range) {
            positions.fill(true);
        }
    }
}
