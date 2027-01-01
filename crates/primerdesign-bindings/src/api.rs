//! What both bindings offer, in plain Rust.

use std::cell::RefCell;
use std::sync::atomic::AtomicBool;

use primerdesign_core::{
    Base, Chemistry, DesignConfig, DnaSequence, ProbeConfig, Result, SeqTarget,
};
use primerdesign_dp::{AlignMode, DimerScoringMode, EnergyModel, Structure, ThalScratchpad};
use primerdesign_engine::{Designer, EngineSettings, Sites};
use primerdesign_thermo::DuplexThermo;
use serde::Serialize;

thread_local! {
    // Scratch memory only: it carries nothing from one call to the next.
    static SCRATCH: RefCell<ThalScratchpad> = RefCell::new(ThalScratchpad::new());
}

fn bases(sequence: &str) -> Result<Vec<Base>> {
    // One pass and one allocation for the usual case; the second path only
    // words the error.
    sequence
        .bytes()
        .map(|byte| Base::from_ascii(byte).filter(|&base| base != Base::N))
        .collect::<Option<Vec<_>>>()
        .map_or_else(|| DnaSequence::parse(sequence)?.concrete(), Ok)
}

/// Validated, immutable conditions.
#[derive(Debug, Clone)]
pub struct Session {
    chemistry: Chemistry,
}

/// Primer constraints a caller may change; `None` keeps the default.
#[derive(Debug, Clone, Copy, Default)]
pub struct Limits {
    /// Preferred GC %.
    pub opt_gc: Option<f64>,
    /// G/C bases required at the 3' end, 0 to disable.
    pub gc_clamp: Option<usize>,
    /// Longest run of one base.
    pub max_poly_x: Option<usize>,
}

/// Outcome of a design run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Design {
    /// Chosen pairs, best first.
    pub pairs: Vec<Pair>,
    /// Non-fatal findings about the template.
    pub warnings: Vec<String>,
    /// `false` if a better set of pairs may exist.
    pub selection_optimal: bool,
}

impl Session {
    /// Checks the chemistry.
    pub fn new(chemistry: Chemistry) -> Result<Self> {
        chemistry.validate()?;
        Ok(Self { chemistry })
    }

    /// Melting temperature in °C.
    pub fn calc_tm(&self, sequence: &str) -> Result<f64> {
        Ok(DuplexThermo::new(&bases(sequence)?, &self.chemistry)?.tm_c())
    }

    /// Structures are scored at 37 °C in 1 M Na+, which ignores the chemistry,
    /// unless a reaction temperature in °C is given.
    fn model(&self, reaction_temp: Option<f64>) -> Result<EnergyModel> {
        let mode = reaction_temp.map_or(DimerScoringMode::ConditionIndependent37C, |temp_c| {
            DimerScoringMode::ReactionConditions { temp_c }
        });
        EnergyModel::new(&self.chemistry, mode)
    }

    /// The most stable hairpin, if any.
    pub fn hairpin(&self, sequence: &str, reaction_temp: Option<f64>) -> Result<Option<Structure>> {
        let (model, sequence) = (self.model(reaction_temp)?, bases(sequence)?);
        SCRATCH.with_borrow_mut(|pad| pad.fold(&model, &sequence))
    }

    /// The most stable duplex of two strands, if any.
    pub fn dimer(&self, a: &str, b: &str, reaction_temp: Option<f64>) -> Result<Option<Structure>> {
        let (model, a, b) = (self.model(reaction_temp)?, bases(a)?, bases(b)?);
        SCRATCH.with_borrow_mut(|pad| pad.dimer(&model, &a, &b, AlignMode::Any))
    }

    /// Primer pairs for one template. Setting `cancel` stops the run.
    ///
    /// Each call has its own threads: no pool is shared, so a process forked
    /// after a run can still design.
    pub fn design(
        &self,
        sequence: &str,
        product_size: (usize, usize),
        num_return: usize,
        probe: bool,
        limits: Limits,
        cancel: Option<&AtomicBool>,
    ) -> Result<Design> {
        let base = DesignConfig::default();
        let config = DesignConfig {
            opt_gc_percent: limits.opt_gc.unwrap_or(base.opt_gc_percent),
            gc_clamp: limits.gc_clamp.unwrap_or(base.gc_clamp),
            max_poly_x: limits.max_poly_x.unwrap_or(base.max_poly_x),
            probe: probe.then(ProbeConfig::default),
            product_size_ranges: std::iter::once(product_size.0..=product_size.1).collect(),
            ..base
        };
        let settings = EngineSettings {
            num_return,
            ..EngineSettings::default()
        };
        let target = SeqTarget {
            sequence: sequence.to_owned(),
            ..SeqTarget::default()
        };
        let designer = Designer::new(&config, &self.chemistry, &settings)?;
        let result = own_threads(|| designer.design(&target, Sites::default(), cancel))??;
        Ok(Design {
            warnings: result.warnings.iter().map(|w| format!("{w:?}")).collect(),
            selection_optimal: result.selection_optimal,
            pairs: result
                .pairs
                .into_iter()
                .map(|p| Pair {
                    left_start: p.left.range().start,
                    right_start: p.right.range().start,
                    left_tm: f64::from(p.left.tm_c),
                    right_tm: f64::from(p.right.tm_c),
                    left: p.left_sequence,
                    right: p.right_sequence,
                    product_size: p.product_size,
                    ta_c: p.ta_c,
                    penalty: p.penalty,
                    probe: p.probe.map(|q| Probe {
                        sequence: q.sequence,
                        start: q.start,
                        reverse: q.reverse,
                        tm: q.tm_c,
                    }),
                })
                .collect(),
        })
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn own_threads<T: Send>(work: impl FnOnce() -> T + Send) -> Result<T> {
    let pool = rayon::ThreadPoolBuilder::new().build().map_err(|e| {
        primerdesign_core::PrimerError::InvalidParameter {
            name: "threads",
            reason: e.to_string(),
        }
    })?;
    Ok(pool.install(work))
}

/// WebAssembly has no threads: rayon runs on the caller.
#[cfg(target_arch = "wasm32")]
fn own_threads<T>(work: impl FnOnce() -> T) -> Result<T> {
    Ok(work())
}

/// A qPCR probe inside the amplicon.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Probe {
    /// The probe, 5'→3'.
    pub sequence: String,
    /// Leftmost template position.
    pub start: usize,
    /// `true` if it is the reverse strand of the template.
    pub reverse: bool,
    /// Tm in °C.
    pub tm: f64,
}

/// A designed pair; starts are 0-based leftmost positions.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Pair {
    /// Forward primer, 5'→3'.
    pub left: String,
    /// Reverse primer, 5'→3'.
    pub right: String,
    /// Leftmost position of the forward primer.
    pub left_start: usize,
    /// Leftmost position of the reverse primer.
    pub right_start: usize,
    /// Tm of the forward primer in °C.
    pub left_tm: f64,
    /// Tm of the reverse primer in °C.
    pub right_tm: f64,
    /// Amplicon length.
    pub product_size: usize,
    /// Annealing temperature in °C.
    pub ta_c: f64,
    /// Total penalty.
    pub penalty: f64,
    /// Probe, if one was asked for.
    pub probe: Option<Probe>,
}
