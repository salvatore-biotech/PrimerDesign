//! SADDLE against its formula, and work bounds on adversarial inputs.

use std::sync::atomic::AtomicBool;
use std::time::Instant;

use primerdesign_core::{Base, PrimerError};
use primerdesign_engine::{Conflict, SaddleSettings, badness, optimize_multiplex, select_pairs};
use proptest::prelude::*;

/// The formula as written: every pair of positions and every stem length.
fn naive(a: &[Base], b: &[Base]) -> f64 {
    let mut total = 0.0;
    for len in 4..=8 {
        if len > a.len() || len > b.len() {
            continue;
        }
        for i in 0..=a.len() - len {
            for j in 0..=b.len() - len {
                if (0..len).any(|k| a[i + k].complement() != b[j + len - 1 - k]) {
                    continue;
                }
                let gc = a[i..i + len]
                    .iter()
                    .filter(|b| matches!(b, Base::G | Base::C))
                    .count();
                let distances = ((a.len() - i - len + 1) * (b.len() - j - len + 1)) as f64;
                total += f64::from(1u32 << (len + gc)) / distances;
            }
        }
    }
    total
}

fn primer() -> impl Strategy<Value = Vec<Base>> {
    // Two letters only, so that long complementary stretches are common.
    prop::collection::vec(prop_oneof![Just(Base::A), Just(Base::T)], 0..30)
}

proptest! {
    #[test]
    fn badness_matches_the_formula(a in primer(), b in primer()) {
        let (got, want) = (badness(&a, &b), naive(&a, &b));
        prop_assert!((got - want).abs() <= 1e-9 * want.max(1.0), "{got} {want}");
    }
}

#[test]
fn the_multiplex_loss_is_the_sum_over_primer_pairs() {
    let word = |seed: usize| -> Vec<Base> {
        (0..20)
            .map(|i| [Base::A, Base::C, Base::G, Base::T][(seed * 7 + i * i * 3 + i) % 4])
            .collect()
    };
    let targets: Vec<Vec<[Vec<Base>; 2]>> = (0..6)
        .map(|t| {
            (0..4)
                .map(|c| [word(11 * t + c), word(13 * t + 5 * c + 1)])
                .collect()
        })
        .collect();
    let got = optimize_multiplex(&targets, SaddleSettings::default(), None).unwrap();
    let set: Vec<&Vec<Base>> = got
        .choice
        .iter()
        .enumerate()
        .flat_map(|(t, &c)| targets[t][c].iter())
        .collect();
    let mut want = 0.0;
    for i in 0..set.len() {
        for j in i..set.len() {
            want += badness(set[i], set[j]);
        }
    }
    assert!((got.loss - want).abs() < 1e-6 * want.max(1.0));

    let cancelled = AtomicBool::new(true);
    assert!(matches!(
        optimize_multiplex(&targets, SaddleSettings::default(), Some(&cancelled)),
        Err(PrimerError::Cancelled)
    ));
}

#[test]
fn selection_stops_on_a_hard_conflict_graph() {
    let items: Vec<Conflict> = (0..10_000usize)
        .map(|i| Conflict {
            left: (i * 7919) % 400,
            right: (i * 104_729) % 400,
            penalty: (i % 97) as f64,
        })
        .collect();
    let start = Instant::now();
    let got = select_pairs(&items, 200, 5);
    assert!(start.elapsed().as_secs() < 30, "{:?}", start.elapsed());
    assert!(!got.optimal && !got.chosen.is_empty());
    for (i, &a) in got.chosen.iter().enumerate() {
        for &b in &got.chosen[..i] {
            assert!(items[a].left.abs_diff(items[b].left) >= 5);
            assert!(items[a].right.abs_diff(items[b].right) >= 5);
        }
    }
}
