//! Lookup of mismatch, dangling-end and loop parameters for the DP crate.

use primerdesign_core::Base;

use crate::param::{GAS_CONSTANT, NnParam, T37_KELVIN};
use crate::tables::{
    BULGE_LOOP_DG37, DANGLING_3P, DANGLING_5P, HAIRPIN_LOOP_DG37, INTERNAL_LOOP_DG37,
    INTERNAL_MISMATCH, TERMINAL_MISMATCH, TETRALOOPS, TRILOOPS,
};

fn stack_index(bases: [Base; 4]) -> Option<usize> {
    bases.iter().try_fold(0, |acc, &b| {
        (b != Base::N).then_some((acc << 2) | b as usize)
    })
}

/// Single internal mismatch stack `5'-ab-3' / 3'-cd-5'`. `None` if the table
/// has no such stack (Watson-Crick, `N`, and most double mismatches; the
/// published set includes a few tandem G/T stacks such as `GG/TT`).
#[must_use]
pub fn internal_mismatch(a: Base, b: Base, c: Base, d: Base) -> Option<NnParam> {
    stack_index([a, b, c, d]).and_then(|i| INTERNAL_MISMATCH[i])
}

/// Terminal mismatch stack, same orientation as [`internal_mismatch`].
#[must_use]
pub fn terminal_mismatch(a: Base, b: Base, c: Base, d: Base) -> Option<NnParam> {
    stack_index([a, b, c, d]).and_then(|i| TERMINAL_MISMATCH[i])
}

fn dangling(table: &[NnParam; 16], paired: Base, unpaired: Base) -> Option<NnParam> {
    (paired != Base::N && unpaired != Base::N)
        .then(|| table[((paired as usize) << 2) | unpaired as usize])
}

/// Unpaired base immediately 5' of a paired base, on the same strand.
#[must_use]
pub fn dangling_end_5p(paired: Base, unpaired: Base) -> Option<NnParam> {
    dangling(&DANGLING_5P, paired, unpaired)
}

/// Unpaired base immediately 3' of a paired base, on the same strand.
#[must_use]
pub fn dangling_end_3p(paired: Base, unpaired: Base) -> Option<NnParam> {
    dangling(&DANGLING_3P, paired, unpaired)
}

/// Loop families with a length-dependent initiation term.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LoopKind {
    /// Internal loop (`length` counts both sides).
    Internal,
    /// Bulge.
    Bulge,
    /// Hairpin.
    Hairpin,
}

/// Loop ΔG°37 by length. Untabulated lengths use the Jacobson-Stockmayer
/// extrapolation of the paper, `ΔG(x) + 2.44 R T ln(n/x)`, from the nearest
/// shorter tabulated length `x`. `None` below the shortest tabulated length.
#[must_use]
pub fn loop_dg37(kind: LoopKind, length: usize) -> Option<f64> {
    let table = match kind {
        LoopKind::Internal => INTERNAL_LOOP_DG37,
        LoopKind::Bulge => BULGE_LOOP_DG37,
        LoopKind::Hairpin => HAIRPIN_LOOP_DG37,
    };
    let &(x, dg) = table
        .iter()
        .rev()
        .find(|&&(x, _)| usize::from(x) <= length)?;
    let ratio = length as f64 / f64::from(x);
    Some(dg + 2.44 * GAS_CONSTANT / 1000.0 * T37_KELVIN * ratio.ln())
}

/// Bonus of a special tri- or tetraloop (Table S1 of SantaLucia & Hicks 2004);
/// `loop_with_closing_pair` is the 5 or 6 nt from the 5' to the 3' base of the
/// closing pair. Use [`hairpin_loop`] to assemble a whole loop term.
#[must_use]
pub fn special_hairpin(loop_with_closing_pair: &[Base]) -> Option<NnParam> {
    fn find<const N: usize>(table: &[([u8; N], NnParam)], seq: &[Base]) -> Option<NnParam> {
        let mut key = [0u8; N];
        for (k, &b) in key.iter_mut().zip(seq) {
            *k = b"ACGTN"[b as usize];
        }
        table
            .binary_search_by(|(entry, _)| entry.cmp(&key))
            .ok()
            .map(|i| table[i].1)
    }
    match loop_with_closing_pair.len() {
        5 => find(TRILOOPS, loop_with_closing_pair),
        6 => find(TETRALOOPS, loop_with_closing_pair),
        _ => None,
    }
}

/// ΔG°37 penalty of an A·T pair closing a triloop (eq. 8).
const TRILOOP_AT_CLOSURE_DG37: f64 = 0.5;

/// ΔG°37 penalty of an A·T pair closing a special tetraloop. Not in the paper
/// (eq. 9 has no such term): calibrated on measured hairpin Tm (Ke et al. 2025,
/// github.com/GreenleafLab/nnn_paper). Without it A·T-closed GNRA loops melt
/// 18 °C too high on average against Array Melt, with it 8 °C; on 24 optical
/// melts the mean signed error goes from +4.1 to +0.7 °C (+1.4 once
/// `TETRALOOP_GC_ENDS_DG37`, which some of them also get, is added).
const TETRALOOP_AT_CLOSURE_DG37: f64 = 1.0;

/// ΔG°37 of a loop of four whose first and last bases are G·C or C·G. No
/// published mismatch value exists for complementary ends: calibrated on
/// measured hairpin Tm (Ke et al. 2025). Over all such hairpins the Array Melt
/// mean signed error goes from about −9 to 0 °C and the mean absolute error
/// from 9.1 to 3.9 (the same on the half not used to choose the value); on 4
/// optical melts the error goes from −13 to −5 °C. A·T ends are left at zero
/// because the two optical melts available disagree with Array Melt.
const TETRALOOP_GC_ENDS_DG37: f64 = -1.0;

/// Loop term of a hairpin at 1 M NaCl, without the stem, after equations 8-10
/// of SantaLucia & Hicks (2004). The argument runs from the 5' to the 3' base
/// of the closing pair.
///
/// - 3 nt: length term + special bonus + 0.5 kcal/mol if closed by A·T.
/// - 4 nt: length term + special bonus + terminal mismatch. Two terms are not
///   in the paper but calibrated on measured Tm: one for a loop with a special
///   bonus closed by A·T (`TETRALOOP_AT_CLOSURE_DG37`; other A·T tetraloops
///   have none) and one, in place of the mismatch, for first and last loop
///   bases G·C or C·G (`TETRALOOP_GC_ENDS_DG37`).
/// - longer: length term + terminal mismatch.
///
/// Length, A·T and G·C-ends terms are purely entropic (the paper sets loop ΔH°
/// to zero; taking the other two as entropic too is our assumption).
///
/// When the first and last loop bases are complementary there is no published
/// terminal mismatch: the term is taken as **zero** (our assumption), except
/// for the G·C ends of a loop of four (above).
///
/// An `N` inside the loop adds no mismatch term. `None` for loops under 3 nt
/// or a closing pair that is not Watson-Crick (`N` included). The last rule leaves out the G·T-closed entries of Table S1:
/// the parameter set has no terminal mismatch over a G·T pair.
#[must_use]
pub fn hairpin_loop(with_closing_pair: &[Base]) -> Option<NnParam> {
    let [five, inner @ .., three] = with_closing_pair else {
        return None;
    };
    let length = inner.len();
    if length < 3 || *five == Base::N || three.complement() != *five {
        return None;
    }
    let entropic = |dg37: f64| NnParam::new(0.0, -dg37 * 1000.0 / T37_KELVIN);
    let mut total = entropic(loop_dg37(LoopKind::Hairpin, length)?);
    // `special_hairpin` only knows 5 and 6 nt keys, so longer loops get none.
    let bonus = special_hairpin(with_closing_pair);
    if let Some(bonus) = bonus {
        total = total + bonus;
    }
    let at_closed = matches!(five, Base::A | Base::T);
    if length == 4 && at_closed && bonus.is_some() {
        total = total + entropic(TETRALOOP_AT_CLOSURE_DG37);
    }
    if length == 3 {
        if at_closed {
            total = total + entropic(TRILOOP_AT_CLOSURE_DG37);
        }
    } else {
        let (first, last) = (*inner.first()?, *inner.last()?);
        // An `N` next to the stem counts as a zero mismatch, like elsewhere.
        if first != Base::N && last != Base::N {
            if first.complement() != last {
                total = total + terminal_mismatch(*five, first, *three, last)?;
            } else if length == 4 && matches!(first, Base::G | Base::C) {
                total = total + entropic(TETRALOOP_GC_ENDS_DG37);
            }
        }
    }
    Some(total)
}
