//! Exact 3'-seed screen: full DP only where a primer's 3' end can anneal.

use std::ops::Range;

use primerdesign_core::{Base, PrimerError, Result};

use crate::model::{EnergyModel, Structure, complementary};
use crate::thal::{AlignMode, DIRECT_MAX_LEN, ThalScratchpad};

/// Templates up to this length are aligned whole, without seeding.
const WHOLE_TEMPLATE: usize = 200;
/// Template bases kept beyond the primer's length on each side of a seed.
const PAD: usize = 6;

/// Which template strand a seed anneals to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeedStrand {
    /// The primer anneals to the template as given.
    Given,
    /// The primer anneals to its complement (the template holds the primer's
    /// own 3' k-mer).
    Complement,
}

/// An exact 3'-seed match.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeedHit {
    /// Start of the k-mer in the template as given.
    pub position: usize,
    /// Annealing strand.
    pub strand: SeedStrand,
}

/// Every position where the last `k` bases of `primer` can pair exactly with
/// either strand of `template`. `N` matches nothing.
pub fn seed_hits<'a>(
    primer: &'a [Base],
    template: &'a [Base],
    k: usize,
) -> Result<impl Iterator<Item = SeedHit> + 'a> {
    if k == 0 || k > primer.len() {
        return Err(PrimerError::InvalidParameter {
            name: "seed length",
            reason: format!("{k} is not within 1..={}", primer.len()),
        });
    }
    let tail = &primer[primer.len() - k..];
    Ok(template
        .windows(k)
        .enumerate()
        .flat_map(move |(position, w)| {
            let given = tail.iter().rev().zip(w).all(|(&p, &t)| complementary(p, t));
            let complement = tail.iter().zip(w).all(|(&p, &t)| p == t && p != Base::N);
            [
                given.then_some(SeedHit {
                    position,
                    strand: SeedStrand::Given,
                }),
                complement.then_some(SeedHit {
                    position,
                    strand: SeedStrand::Complement,
                }),
            ]
            .into_iter()
            .flatten()
        }))
}

impl ThalScratchpad {
    /// Most stable 3'-anchored duplex of `primer` anywhere on either strand of
    /// `template`, with the position and strand of its 3' end. Long templates
    /// are screened with a `k`-base 3' seed (4 to 6 is usual). The intended
    /// binding site, if present, is reported like any other.
    ///
    /// Afterwards [`Self::pairs`] holds the pairs of that site as `(primer,
    /// template)` indices, both in the sequences as given. Time is linear in
    /// the template: overlapping seed windows are merged.
    pub fn mispriming(
        &mut self,
        model: &EnergyModel,
        primer: &[Base],
        template: &[Base],
        k: usize,
    ) -> Result<Option<(Structure, SeedHit)>> {
        let hits = seed_hits(primer, template, k)?;
        // Taken out so that the scratchpad stays borrowable; put back below.
        let mut window = std::mem::take(&mut self.window);
        let mut sites = std::mem::take(&mut self.best_pairs);
        sites.clear();
        let mut search = Search {
            pad: self,
            model,
            primer,
            template,
            k,
            window: &mut window,
            sites: &mut sites,
            best: None,
        };
        let result = search.run(hits);
        let best = search.best;
        self.pairs.clear();
        self.pairs.extend_from_slice(&sites);
        self.window = window;
        self.best_pairs = sites;
        result.map(|()| best)
    }
}

/// State of one mispriming search.
struct Search<'a> {
    pad: &'a mut ThalScratchpad,
    model: &'a EnergyModel,
    primer: &'a [Base],
    template: &'a [Base],
    k: usize,
    window: &'a mut Vec<Base>,
    sites: &'a mut Vec<(usize, usize)>,
    best: Option<(Structure, SeedHit)>,
}

impl Search<'_> {
    fn run(&mut self, hits: impl Iterator<Item = SeedHit>) -> Result<()> {
        let len = self.template.len();
        if len <= WHOLE_TEMPLATE {
            self.align(0..len, SeedStrand::Given)?;
            return self.align(0..len, SeedStrand::Complement);
        }
        let reach = self.primer.len() + PAD;
        // Longest merged window, short enough for the direct solver.
        let longest = DIRECT_MAX_LEN.max(reach + PAD);
        let mut pending: [Option<Range<usize>>; 2] = [None, None];
        // Hits of one strand arrive in increasing position.
        for hit in hits {
            let range = match hit.strand {
                SeedStrand::Given => {
                    hit.position.saturating_sub(PAD)..(hit.position + reach).min(len)
                }
                SeedStrand::Complement => {
                    (hit.position + self.k).saturating_sub(reach)
                        ..(hit.position + self.k + PAD).min(len)
                }
            };
            let slot = &mut pending[hit.strand as usize];
            match slot {
                Some(open) if range.start <= open.end && range.end - open.start <= longest => {
                    open.end = open.end.max(range.end);
                }
                _ => {
                    if let Some(done) = slot.replace(range) {
                        self.align(done, hit.strand)?;
                    }
                }
            }
        }
        for (slot, strand) in pending
            .into_iter()
            .zip([SeedStrand::Given, SeedStrand::Complement])
        {
            if let Some(range) = slot {
                self.align(range, strand)?;
            }
        }
        Ok(())
    }

    /// Aligns the primer's 3' end within `range` of the template and keeps the
    /// site if it is the best so far.
    fn align(&mut self, range: Range<usize>, strand: SeedStrand) -> Result<()> {
        if range.is_empty() {
            return Ok(());
        }
        load(self.window, &self.template[range.clone()], strand);
        let Some(found) = self
            .pad
            .dimer(self.model, self.primer, self.window, AlignMode::End3)?
        else {
            return Ok(());
        };
        if self.best.is_some_and(|(b, _)| found.dg >= b.dg) {
            return Ok(());
        }
        let to_template = |w: usize| match strand {
            SeedStrand::Given => range.start + w,
            SeedStrand::Complement => range.end - 1 - w,
        };
        self.sites.clear();
        self.sites
            .extend(self.pad.pairs.iter().map(|&(p, w)| (p, to_template(w))));
        // `End3` guarantees that the last pair holds the primer's 3' base.
        let three_prime = self.sites.last().map_or(0, |&(_, t)| t);
        let position = match strand {
            SeedStrand::Given => three_prime,
            SeedStrand::Complement => (three_prime + 1).saturating_sub(self.k),
        };
        self.best = Some((found, SeedHit { position, strand }));
        Ok(())
    }
}

/// Writes the strand the primer anneals to, 5'→3', into `window`.
fn load(window: &mut Vec<Base>, region: &[Base], strand: SeedStrand) {
    window.clear();
    match strand {
        SeedStrand::Given => window.extend_from_slice(region),
        SeedStrand::Complement => window.extend(region.iter().rev().map(|b| b.complement())),
    }
}
