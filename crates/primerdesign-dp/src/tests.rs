//! The recursions against references that do not share their shortcuts:
//! exhaustive enumeration of structures, and a plain quadratic-loop DP without
//! the Lyngsø reduction.

use primerdesign_core::{Base, Chemistry, DnaSequence};
use primerdesign_thermo::{HELIX_INITIATION, NnParam, T37_KELVIN, hairpin_loop};
use proptest::prelude::*;

use crate::model::{EnergyModel, complementary};
use crate::{AlignMode, DimerScoringMode, MAX_LOOP, ThalScratchpad};

fn bases(s: &str) -> Vec<Base> {
    DnaSequence::parse(s).unwrap().concrete().unwrap()
}

fn model() -> EnergyModel {
    EnergyModel::new(
        &Chemistry::default(),
        DimerScoringMode::ConditionIndependent37C,
    )
    .unwrap()
}

fn allowed_loop(i: usize, j: usize, k: usize, l: usize) -> bool {
    let (n1, n2) = (k - i - 1, j - l - 1);
    if n1 == 0 || n2 == 0 {
        n1.max(n2) <= MAX_LOOP
    } else {
        n1 + n2 <= MAX_LOOP
    }
}

/// Condition-independent, and hot with a cosolvent, where salted terms and
/// the enthalpy-dependent shift change which structure wins.
fn models() -> [EnergyModel; 2] {
    let chemistry = Chemistry {
        dmso_pct: 10.0,
        ..Chemistry::default()
    };
    let hot = DimerScoringMode::ReactionConditions { temp_c: 60.0 };
    [model(), EnergyModel::new(&chemistry, hot).unwrap()]
}

fn left_end(m: &EnergyModel, a: &[Base], b: &[Base], i: usize, j: usize) -> NnParam {
    let above = i.checked_sub(1).map(|x| a[x]);
    EnergyModel::end_penalty(b[j]) + m.end_neighbors(b[j], b.get(j + 1).copied(), a[i], above)
}

fn right_end(m: &EnergyModel, a: &[Base], b: &[Base], i: usize, j: usize) -> NnParam {
    let below = j.checked_sub(1).map(|x| b[x]);
    EnergyModel::end_penalty(a[i]) + m.end_neighbors(a[i], a.get(i + 1).copied(), b[j], below)
}

/// O(n^2 m^2) duplex recursion: every inner pair is tried directly.
fn reference_dimer(m: &EnergyModel, a: &[Base], b: &[Base], end3: bool) -> Option<f64> {
    let (n, w) = (a.len(), b.len());
    let mut ext = vec![f64::INFINITY; n * w];
    let mut best = f64::INFINITY;
    for i in (0..n).rev() {
        for j in 0..w {
            if !complementary(a[i], b[j]) {
                continue;
            }
            let mut more = f64::INFINITY;
            for k in i + 1..n {
                for l in 0..j {
                    if complementary(a[k], b[l]) && allowed_loop(i, j, k, l) {
                        if let Some((term, _)) = m.between(a, b, (i, j), (k, l)) {
                            more = more.min(m.score(term) + ext[k * w + l]);
                        }
                    }
                }
            }
            let stop = if end3 && i + 1 != n {
                f64::INFINITY
            } else {
                m.score(right_end(m, a, b, i, j))
            };
            ext[i * w + j] = stop.min(more);
            best = best.min(m.score(HELIX_INITIATION + left_end(m, a, b, i, j)) + more);
        }
    }
    best.is_finite().then_some(best)
}

fn self_symmetry(m: &EnergyModel, a: &[Base], b: &[Base]) -> f64 {
    let palindrome = a == b
        && a.iter()
            .zip(a.iter().rev())
            .all(|(&x, &y)| complementary(x, y));
    if palindrome {
        m.score(NnParam::new(0.0, -1.4))
    } else {
        0.0
    }
}

/// Every non-crossing set of Watson-Crick pairs with hairpins of at least 3.
fn structures(s: &[Base], i: usize, j: usize) -> Vec<Vec<(usize, usize)>> {
    if i >= j {
        return vec![Vec::new()];
    }
    let mut out = structures(s, i + 1, j);
    for k in i + 4..j {
        if complementary(s[i], s[k]) {
            for inside in structures(s, i + 1, k) {
                for after in structures(s, k + 1, j) {
                    let mut v = vec![(i, k)];
                    v.extend(&inside);
                    v.extend(&after);
                    out.push(v);
                }
            }
        }
    }
    out
}

/// Energy of one structure by loop decomposition.
fn evaluate(m: &EnergyModel, s: &[Base], pairs: &[(usize, usize)]) -> Option<f64> {
    let children = |lo: usize, hi: usize| {
        let mut out = Vec::new();
        let mut from = lo;
        for &(i, j) in pairs {
            if i >= from && j < hi {
                out.push((i, j));
                from = j + 1;
            }
        }
        out
    };
    let outer = |i: usize, j: usize| {
        let before = i.checked_sub(1).map(|x| s[x]);
        EnergyModel::end_penalty(s[j]) + m.end_neighbors(s[j], s.get(j + 1).copied(), s[i], before)
    };
    let mut total = 0.0;
    for (i, j) in children(0, s.len()) {
        total += m.score(outer(i, j));
    }
    for &(i, j) in pairs {
        let inside = children(i + 1, j);
        match inside.as_slice() {
            [] => total += m.score(hairpin_loop(&s[i..=j])?),
            &[(k, l)] => {
                if !allowed_loop(i, j, k, l) {
                    return None;
                }
                total += m.score(m.between(s, s, (i, j), (k, l))?.0);
            }
            branches => {
                let covered: usize = branches.iter().map(|&(k, l)| l - k + 1).sum();
                let unpaired = j - i - 1 - covered;
                total += m.score(EnergyModel::multiloop_closing())
                    + m.score(EnergyModel::multiloop_helix())
                    + m.score(EnergyModel::end_penalty(s[i]))
                    + m.score(m.end_neighbors(s[i], Some(s[i + 1]), s[j], Some(s[j - 1])))
                    + unpaired as f64 * m.score(EnergyModel::multiloop_unpaired());
                for &(k, l) in branches {
                    total += m.score(EnergyModel::multiloop_helix()) + m.score(outer(k, l));
                }
            }
        }
    }
    Some(total)
}

fn exhaustive_fold(m: &EnergyModel, s: &[Base]) -> Option<f64> {
    structures(s, 0, s.len())
        .into_iter()
        .filter(|p| !p.is_empty())
        .filter_map(|mut p| {
            p.sort_unstable();
            evaluate(m, s, &p)
        })
        .reduce(f64::min)
}

fn check_fold(s: &[Base]) {
    for m in models() {
        for force_lyngso in [false, true] {
            check_fold_with(&m, s, force_lyngso);
        }
    }
}

fn check_fold_with(m: &EnergyModel, s: &[Base], force_lyngso: bool) {
    let mut pad = ThalScratchpad::new();
    pad.force_lyngso = force_lyngso;
    let got = pad.fold(m, s).unwrap();
    match (got, exhaustive_fold(m, s)) {
        (Some(f), Some(expected)) => {
            assert!(
                (f.dg - expected).abs() < 1e-9,
                "{s:?}: {} != {expected}",
                f.dg
            );
            let traced = evaluate(m, s, pad.pairs()).unwrap();
            assert!((traced - expected).abs() < 1e-9, "traceback {s:?}");
        }
        (None, None) => {}
        other => panic!("{s:?}: {other:?}"),
    }
}

/// Multiloops of up to three branches, small enough to enumerate.
#[test]
fn folds_with_competing_multiloops_match_enumeration() {
    for s in [
        "GGGCGAAAGCGCGAAAGCCC",
        "GCGGGAAACCGGGAAACCGC",
        "CGCGCAAAGCGGCAAAGCCG",
        "GCAGCAAAGCAGCAAAGCGC",
    ] {
        check_fold(&bases(s));
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(600))]

    #[test]
    fn fold_matches_enumeration(s in "[GC]{2}[ACGT]{4,12}[GC]{2}") {
        check_fold(&bases(&s));
    }

    #[test]
    fn dimer_matches_reference(a in "[ACGT]{1,14}", b in "[ACGT]{1,14}", end3 in any::<bool>()) {
        compare_dimer(&bases(&a), &bases(&b), end3);
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(60))]

    // Folds too long to enumerate: the two solvers must agree.
    #[test]
    fn direct_and_lyngso_folds_agree(s in "[ACGT]{30,64}") {
        let (s, m) = (bases(&s), model());
        let mut pad = ThalScratchpad::new();
        let direct = pad.fold(&m, &s).unwrap().map(|f| f.dg);
        pad.force_lyngso = true;
        let lyngso = pad.fold(&m, &s).unwrap().map(|f| f.dg);
        prop_assert_eq!(direct.is_some(), lyngso.is_some());
        if let (Some(x), Some(y)) = (direct, lyngso) {
            prop_assert!((x - y).abs() < 1e-9, "{} {}", x, y);
        }
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(300))]

    // Long strands reach the long loops that only the Lyngsø table covers.
    #[test]
    fn long_loops_match_reference(a in "[ACGT]{30,48}", b in "[ACGT]{30,48}", end3 in any::<bool>()) {
        compare_dimer(&bases(&a), &bases(&b), end3);
    }

    #[test]
    fn raw_recursion_is_strand_symmetric(a in "[ACGT]{2,30}", b in "[ACGT]{2,30}") {
        let (a, b) = (bases(&a), bases(&b));
        let m = model();
        let mut pad = ThalScratchpad::new();
        let ab = pad.dimer_ordered(&m, &a, &b, AlignMode::Any).unwrap();
        let ba = pad.dimer_ordered(&m, &b, &a, AlignMode::Any).unwrap();
        prop_assert_eq!(ab.is_some(), ba.is_some());
        if let (Some(x), Some(y)) = (ab, ba) {
            prop_assert!((x.dg - y.dg).abs() < 1e-9, "{} {}", x.dg, y.dg);
        }
    }
}

fn compare_dimer(a: &[Base], b: &[Base], end3: bool) {
    for m in models() {
        compare_dimer_in(&m, a, b, end3);
    }
}

fn compare_dimer_in(m: &EnergyModel, a: &[Base], b: &[Base], end3: bool) {
    let mode = if end3 {
        AlignMode::End3
    } else {
        AlignMode::Any
    };
    let reference = reference_dimer(m, a, b, end3);
    let mut pad = ThalScratchpad::new();
    for force_lyngso in [false, true] {
        pad.force_lyngso = force_lyngso;
        let got = pad.dimer_ordered(m, a, b, mode).unwrap();
        match (got, reference) {
            (Some(d), Some(expected)) => {
                let expected = expected + self_symmetry(m, a, b);
                assert!(
                    (d.dg - expected).abs() < 1e-9,
                    "lyngso={force_lyngso} {a:?} {b:?}: {} != {expected}",
                    d.dg
                );
            }
            (None, None) => {}
            other => panic!("{a:?} {b:?}: {other:?}"),
        }
    }
}

/// The worked bulge example of the paper (p. 430): +4.0 - 1.28 + 0.5 = +3.22.
#[test]
fn bulge_of_one_reproduces_the_paper() {
    let m = model();
    let (top, bottom) = (bases("CAT"), bases("AG"));
    let (term, stacks) = m.between(&top, &bottom, (0, 1), (2, 0)).unwrap();
    assert_eq!(stacks, 1);
    assert!((term.delta_g(T37_KELVIN) - 3.22).abs() < 0.01);
}

#[test]
fn internal_loop_follows_equation_12() {
    let m = model();
    // C-G, then 2 x 3 unpaired, then G-C.
    let (top, bottom) = (bases("CAAG"), bases("CAAAG"));
    let (term, _) = m.between(&top, &bottom, (0, 4), (3, 0)).unwrap();
    let mismatch = |p, x, q, y| m.loop_mismatch(p, x, q, y).delta_g(T37_KELVIN);
    let expected = 4.0
        + 0.3
        + mismatch(Base::C, Base::A, Base::G, Base::A)
        + mismatch(Base::C, Base::A, Base::G, Base::A);
    assert!((term.delta_g(T37_KELVIN) - expected).abs() < 1e-9);
}

/// The engine skips the 3'-anchored alignment when the best one of all is mild:
/// that holds only if anchoring never gives a more stable duplex.
#[test]
fn anchoring_the_3_prime_end_never_gains_stability() {
    use crate::{AlignMode, DimerScoringMode, EnergyModel, ThalScratchpad};
    use primerdesign_core::{Base, Chemistry};
    let mut state = 17_u64;
    let mut random = |len: usize| -> Vec<Base> {
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                [Base::A, Base::C, Base::G, Base::T][(state >> 62) as usize]
            })
            .collect()
    };
    let chemistry = Chemistry {
        dmso_pct: 5.0,
        ..Chemistry::default()
    };
    let models = [
        DimerScoringMode::ConditionIndependent37C,
        DimerScoringMode::ReactionConditions { temp_c: 60.0 },
    ]
    .map(|mode| EnergyModel::new(&chemistry, mode).unwrap());
    let mut pad = ThalScratchpad::new();
    for round in 0..4000 {
        let a = random(8 + round % 28);
        let b = if round % 4 == 0 {
            a.clone()
        } else {
            random(8 + round % 21)
        };
        let model = &models[round % 2];
        let any = pad.dimer(model, &a, &b, AlignMode::Any).unwrap();
        for (x, y) in [(&a, &b), (&b, &a)] {
            if let Some(end) = pad.dimer(model, x, y, AlignMode::End3).unwrap() {
                let any = any.expect("an anchored duplex is a duplex");
                assert!(any.dg <= end.dg + 1e-9, "{any:?} {end:?} {a:?} {b:?}");
            }
        }
    }
}
