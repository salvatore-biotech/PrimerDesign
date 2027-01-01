//! Hairpin Tm against measured melts of the two kinds of loops of four that
//! carry a calibrated term.

use primerdesign_core::{Base, Chemistry, DnaSequence};
use primerdesign_dp::{DimerScoringMode, EnergyModel, ThalScratchpad};

/// Highest temperature at which the hairpin is still formed, to 0.1 °C.
fn hairpin_tm(scratch: &mut ThalScratchpad, sequence: &[Base], na_mm: f64) -> f64 {
    let chemistry = Chemistry {
        k_mm: na_mm,
        na_mm: 0.0,
        mg_mm: 0.0,
        dntp_mm: 0.0,
        ..Chemistry::default()
    };
    let mut formed = |temp_c| {
        let mode = DimerScoringMode::ReactionConditions { temp_c };
        let model = EnergyModel::new(&chemistry, mode).unwrap();
        let found = scratch.fold(&model, sequence).unwrap();
        found.is_some_and(|f| f.dg < 0.0)
    };
    let (mut low, mut high) = (-20.0, 140.0);
    assert!(formed(low) && !formed(high));
    while high - low > 0.1 {
        let middle = 0.5 * (low + high);
        if formed(middle) {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

/// Number of hairpins, mean error and mean absolute error in °C, of the
/// optical melts and of Array Melt.
fn errors(data: &str) -> [(f64, f64, f64); 2] {
    let mut scratch = ThalScratchpad::new();
    let mut sums = [(0.0_f64, 0.0_f64, 0.0_f64); 2];
    let rows = data.lines().filter(|l| !l.starts_with('#')).skip(1);
    for line in rows {
        let f: Vec<&str> = line.split('\t').collect();
        let sequence = DnaSequence::parse(f[1]).unwrap().concrete().unwrap();
        let tm = hairpin_tm(&mut scratch, &sequence, f[2].parse().unwrap());
        let error = tm - f[3].parse::<f64>().unwrap();
        let sum = &mut sums[match f[0] {
            "uv" => 0,
            "array" => 1,
            other => panic!("unknown source {other}"),
        }];
        *sum = (sum.0 + 1.0, sum.1 + error, sum.2 + error.abs());
    }
    let stats = sums.map(|(n, signed, size)| (n, signed / n, size / n));
    println!("(n, mean error, mean |error|) uv, array: {stats:.2?}");
    stats
}

#[test]
fn at_closed_special_tetraloops_match_the_measured_melts() {
    let [uv, array] = errors(include_str!("data/at_tetraloop_hairpins.tsv"));
    assert_eq!((uv.0, array.0), (24.0, 113.0));
    // Without the A·T term: +4.9 and 6.8 (uv), +19.1 and 19.1 (array).
    assert!(uv.1.abs() < 2.0 && uv.2 < 6.6, "uv {uv:.2?}");
    assert!(array.1.abs() < 11.0 && array.2 < 11.0, "array {array:.2?}");
}

#[test]
fn gc_ended_tetraloops_match_the_measured_melts() {
    let [uv, array] = errors(include_str!("data/gc_ended_tetraloop_hairpins.tsv"));
    assert_eq!((uv.0, array.0), (4.0, 106.0));
    // Without the G·C-ends term: -13.2 and 13.2 (uv), -8.6 and 8.8 (array).
    assert!(uv.1.abs() < 7.0 && uv.2 < 10.0, "uv {uv:.2?}");
    assert!(array.1.abs() < 1.5 && array.2 < 4.5, "array {array:.2?}");
}
