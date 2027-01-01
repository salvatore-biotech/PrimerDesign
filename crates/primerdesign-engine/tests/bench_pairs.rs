//! The structure checks against primer pairs tried at the bench.

use primerdesign_core::{Base, Chemistry, DesignConfig, DnaSequence};
use primerdesign_dp::{AlignMode, DimerScoringMode, EnergyModel, ThalScratchpad};

struct Pair {
    set: &'static str,
    primers: [Vec<Base>; 2],
    outcome: &'static str,
    efficiency: Option<f64>,
}

fn pairs() -> Vec<Pair> {
    let data = include_str!("data/bench_validated_pairs.tsv");
    let bases = |s: &str| DnaSequence::parse(s).unwrap().concrete().unwrap();
    let rows = data.lines().filter(|l| !l.starts_with('#')).skip(1);
    rows.map(|line| {
        let f: Vec<&str> = line.split('\t').collect();
        Pair {
            set: f[0],
            primers: [bases(f[1]), bases(f[2])],
            outcome: f[3],
            efficiency: f.get(4).and_then(|e| e.parse().ok()),
        }
    })
    .collect()
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
}

// Measured efficiencies and outcomes justify the default hairpin limit.
#[test]
fn hairpins_still_formed_at_annealing_are_rare_and_costly() {
    let config = DesignConfig::default();
    let ta = config
        .polymerase
        .annealing_temperature_c(config.tm_c.opt, config.primer_len.opt)
        .unwrap();
    let chemistry = config.polymerase.apply(&Chemistry::default()).unwrap();
    let model = |temp_c| {
        let mode = DimerScoringMode::ReactionConditions { temp_c };
        EnergyModel::new(&chemistry, mode).unwrap()
    };
    let (cold, warm) = (model(47.0), model(ta));
    let mut scratch = ThalScratchpad::new();
    let pairs = pairs();
    let mut formed = |pair: &Pair, model: &EnergyModel| {
        pair.primers.iter().any(|p| {
            let found = scratch.fold(model, p).unwrap();
            found.is_some_and(|f| f.dg < 0.0)
        })
    };
    // Efficiencies of rice pairs: free at 47 °C, melted by Ta, folded at Ta.
    let mut efficiencies: [Vec<f64>; 3] = Default::default();
    for (set, most) in [("rice", 0.13), ("medicago", 0.05)] {
        let (mut total, mut at_47, mut at_ta) = (0, 0, 0);
        for pair in pairs.iter().filter(|p| p.set == set && p.outcome == "ok") {
            let (low, high) = (formed(pair, &cold), formed(pair, &warm));
            total += 1;
            at_47 += usize::from(low);
            at_ta += usize::from(high);
            if let (true, Some(e)) = (set == "rice", pair.efficiency) {
                efficiencies[if high { 2 } else { usize::from(low) }].push(e);
            }
        }
        let share = |n: usize| n as f64 / f64::from(total);
        println!(
            "{set}: {total} pairs, folded at {ta} °C {:.4}, at 47 °C {:.4}",
            share(at_ta),
            share(at_47)
        );
        assert!(share(at_ta) <= most, "{set}: {}", share(at_ta));
        assert!(share(at_47) > 2.0 * share(at_ta), "{set}");
    }
    let [free, melted, folded] = efficiencies.map(|e| (e.len(), mean(&e)));
    println!(
        "rice efficiency (n, mean): free {free:.4?}, melted {melted:.4?}, folded {folded:.4?}"
    );
    assert!(melted.1 >= free.1 - 0.015, "{melted:?} {free:?}");
    assert!(folded.1 <= free.1 - 0.02, "{folded:?} {free:?}");
}

#[test]
fn end_duplexes_tell_dimers_apart() {
    let mode = DimerScoringMode::ConditionIndependent37C;
    let model = EnergyModel::new(&Chemistry::default(), mode).unwrap();
    let mut scratch = ThalScratchpad::new();
    let (mut dimers, mut free) = (Vec::new(), Vec::new());
    for pair in pairs().iter().filter(|p| p.set.starts_with("fusion")) {
        let mut strongest = 0.0_f64;
        for (a, b) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
            let (a, b) = (&pair.primers[a], &pair.primers[b]);
            let found = scratch.dimer(&model, a, b, AlignMode::End3).unwrap();
            strongest = strongest.min(found.map_or(0.0, |d| d.dg));
        }
        match pair.outcome {
            "dimer" => dimers.push(strongest),
            "dimer_free" => free.push(strongest),
            other => panic!("unexpected outcome {other}"),
        }
    }
    // Area under the ROC curve: a dimer is the more stable of a random couple.
    let wins: Vec<f64> = dimers
        .iter()
        .flat_map(|&d| {
            free.iter().map(move |&f| {
                if d < f {
                    1.0
                } else if d > f {
                    0.0
                } else {
                    0.5
                }
            })
        })
        .collect();
    let auc = mean(&wins);
    println!("{} dimers, {} free, AUC {auc:.4}", dimers.len(), free.len());
    assert!(auc >= 0.80, "{auc}");
}
