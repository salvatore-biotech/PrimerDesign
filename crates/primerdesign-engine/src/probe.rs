//! Hydrolysis (qPCR) probes inside the amplicon.

use primerdesign_core::{Base, Chemistry, PrimerError, ProbeConfig, Result};
use primerdesign_thermo::primer_tm_c;
use rayon::prelude::*;

use crate::candidate::{Context, longest_run};

/// The probe chosen for a pair.
#[derive(Debug, Clone, PartialEq)]
pub struct Probe {
    /// Leftmost template position (0-based) it covers.
    pub start: usize,
    /// Length in nt.
    pub len: usize,
    /// `true` if it is the reverse strand of the template.
    pub reverse: bool,
    /// The probe, 5'→3'.
    pub sequence: String,
    /// Melting temperature in °C.
    pub tm_c: f64,
    /// GC %.
    pub gc_percent: f64,
    /// Distance from the optimal Tm and length; lower is better.
    pub penalty: f64,
}

/// A window that passed the cheap filters.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Window {
    pub(crate) start: u32,
    pub(crate) len: u8,
    pub(crate) reverse: bool,
    pub(crate) tm_c: f32,
    pub(crate) gc_percent: f32,
    pub(crate) penalty: f32,
}

/// Every possible probe of a template, by position.
pub(crate) struct Probes {
    pub(crate) windows: Vec<Window>,
    /// Smallest end among the windows from each index onwards.
    smallest_end: Vec<usize>,
}

impl Probes {
    pub(crate) fn scan(
        context: &Context<'_>,
        config: &ProbeConfig,
        chemistry: &Chemistry,
        cancelled: impl Fn() -> Result<()> + Sync,
    ) -> Result<Self> {
        let parts: Vec<Vec<Window>> = context
            .target
            .included
            .clone()
            .into_par_iter()
            .with_min_len(64)
            .map(|start| {
                cancelled()?;
                at(context, config, chemistry, start)
            })
            .collect::<Result<_>>()?;
        let windows: Vec<Window> = parts.into_iter().flatten().collect();
        let mut smallest_end: Vec<usize> = windows
            .iter()
            .map(|w| w.start as usize + w.len as usize)
            .collect();
        for i in (1..smallest_end.len()).rev() {
            smallest_end[i - 1] = smallest_end[i - 1].min(smallest_end[i]);
        }
        Ok(Self {
            windows,
            smallest_end,
        })
    }

    fn first_from(&self, position: usize) -> usize {
        self.windows
            .partition_point(|w| (w.start as usize) < position)
    }

    /// Whether some window lies within `from..to`.
    pub(crate) fn any_within(&self, from: usize, to: usize) -> bool {
        self.smallest_end
            .get(self.first_from(from))
            .is_some_and(|&end| end <= to)
    }

    /// Windows within `from..to`, best first.
    pub(crate) fn within(&self, from: usize, to: usize) -> Vec<usize> {
        let mut found: Vec<usize> = (self.first_from(from)..self.windows.len())
            .take_while(|&i| (self.windows[i].start as usize) < to)
            .filter(|&i| {
                let w = self.windows[i];
                w.start as usize + w.len as usize <= to
            })
            .collect();
        found.sort_by(|&a, &b| {
            self.windows[a]
                .penalty
                .total_cmp(&self.windows[b].penalty)
                .then(a.cmp(&b))
        });
        found
    }
}

/// Probes starting at `start`.
fn at(
    context: &Context<'_>,
    config: &ProbeConfig,
    chemistry: &Chemistry,
    start: usize,
) -> Result<Vec<Window>> {
    let mut found = Vec::new();
    let mut forward = Vec::new();
    for len in config.len.min..=config.len.max.min(u8::MAX as usize) {
        let range = start..start + len;
        if range.end > context.target.included.end {
            break;
        }
        if context.blocked(&range) || context.snps.is_some_and(|s| s.overlaps(range.clone())) {
            continue;
        }
        forward.clear();
        forward.extend_from_slice(context.template.get(range).unwrap_or_default());
        if forward.contains(&Base::N) || longest_run(&forward) > config.max_poly_x {
            continue;
        }
        let count = |base| forward.iter().filter(|&&b| b == base).count();
        let (g, c) = (count(Base::G), count(Base::C));
        let gc_percent = 100.0 * (g + c) as f64 / len as f64;
        if !(config.min_gc_percent..=config.max_gc_percent).contains(&gc_percent) {
            continue;
        }
        // Each strand has its own 5' base and its own count of C and G.
        let strand = |first: Option<Base>, c: usize, g: usize| {
            !(config.no_five_prime_g && first == Some(Base::G) || config.more_c_than_g && c < g)
        };
        let plus = strand(forward.first().copied(), c, g);
        let minus = strand(forward.last().map(|b| b.complement()), g, c);
        if !plus && !minus {
            continue;
        }
        // A duplex and its reverse complement are the same duplex: one Tm.
        let tm = match primer_tm_c(&forward, chemistry, context.config.tm_model) {
            Ok(tm) => tm,
            Err(PrimerError::NonFinite { .. }) => continue,
            Err(other) => return Err(other),
        };
        if !(config.tm_c.min..=config.tm_c.max).contains(&tm) {
            continue;
        }
        let penalty = (tm - config.tm_c.opt).abs()
            + context.settings.length_weight * len.abs_diff(config.len.opt) as f64;
        // Both strands when allowed: one may clash with a primer.
        for reverse in [false, true] {
            let wanted = if reverse { minus } else { plus };
            if wanted {
                found.push(Window {
                    start: start as u32,
                    len: len as u8,
                    reverse,
                    tm_c: tm as f32,
                    gc_percent: gc_percent as f32,
                    penalty: penalty as f32,
                });
            }
        }
    }
    Ok(found)
}
