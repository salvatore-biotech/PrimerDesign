//! The salt correction against the measurements of Owczarzy et al. (2008),
//! Biochemistry 47:5336 (PMID 18422348), Tables 1 and 4.
//!
//! The reference in 1 M Na+ is measured, not predicted: for each of the twelve
//! duplexes of Table 4, its own value at 1.005 M K+ and Tris+ without Mg2+.
//! So only the salt correction is under test. Experimental data cannot be met
//! to hundredths of a degree: the article reports mean |ΔTm| of 0.5 °C (its
//! Table 3) and 0.8 °C (Table 5) for these equations.

use primerdesign_thermo::{SaltRegime, owczarzy_correction};

const DATA: &str = include_str!("data/owczarzy2008.tsv");
const KELVIN: f64 = 273.15;

struct Point {
    table: u8,
    sequence: &'static str,
    mon_mm: f64,
    mg_mm: f64,
    tm_c: f64,
}

fn points() -> Vec<Point> {
    DATA.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Point {
                table: f[0].parse().unwrap(),
                sequence: f[1],
                mon_mm: f[2].parse().unwrap(),
                mg_mm: f[3].parse().unwrap(),
                tm_c: f[4].parse().unwrap(),
            }
        })
        .collect()
}

fn predict(sequence: &str, mon_mm: f64, mg_mm: f64, reference_c: f64) -> (f64, SaltRegime) {
    let gc = sequence
        .bytes()
        .filter(|b| matches!(b, b'G' | b'C'))
        .count();
    let f_gc = gc as f64 / sequence.len() as f64;
    let got = owczarzy_correction(f_gc, sequence.len(), mon_mm * 1e-3, mg_mm * 1e-3).unwrap();
    let tm = 1.0 / (1.0 / (reference_c + KELVIN) + got.inverse_kelvin) - KELVIN;
    (tm, got.regime)
}

/// Mean and largest |predicted - measured| over the points that `keep` takes.
fn errors(keep: impl Fn(&Point) -> bool) -> (usize, f64, f64) {
    let all = points();
    let mut errors = Vec::new();
    // The reference points are excluded: they are met by construction.
    for p in all
        .iter()
        .filter(|p| keep(p) && !(p.mon_mm == 1005.0 && p.mg_mm == 0.0 && p.table == 4))
    {
        // The twelve duplexes with a measured reference.
        let Some(reference) = all
            .iter()
            .find(|r| r.sequence == p.sequence && r.mon_mm == 1005.0 && r.mg_mm == 0.0)
        else {
            continue;
        };
        let (tm, _) = predict(p.sequence, p.mon_mm, p.mg_mm, reference.tm_c);
        errors.push((tm - p.tm_c).abs());
    }
    let n = errors.len();
    let mean = errors.iter().sum::<f64>() / n as f64;
    (n, mean, errors.into_iter().fold(0.0, f64::max))
}

// Section "Example of Calculations": 20 bp, 12 G·C, 1.5 mM Mg2+, 10 mM
// Tris (5 mM cations), reference 76.3 °C; the article obtains 341.0 K.
#[test]
fn worked_example_of_the_article() {
    let (tm, regime) = predict("AAGGCGAGTCAGGCTCAGTG", 5.0, 1.5, 76.3);
    assert_eq!(regime, SaltRegime::Divalent);
    assert!((tm - 67.9).abs() <= 0.05, "{tm}");
}

#[test]
fn table_4_is_predicted_as_accurately_as_in_the_article() {
    let (n, mean, max) = errors(|p| p.table == 4 && p.mg_mm > 0.0);
    println!("Table 4 with Mg2+: n {n}, mean {mean:.3}, max {max:.3}");
    assert_eq!(n, 456);
    assert!(mean < 0.85, "{mean}");
    let (n, mean, max) = errors(|p| p.table == 4 && p.mg_mm == 0.0);
    println!("Table 4 without Mg2+: n {n}, mean {mean:.3}, max {max:.3}");
    assert_eq!(n, 48);
    assert!(mean < 0.85, "{mean}");
}

#[test]
fn table_1_is_predicted_within_the_reported_accuracy() {
    let (n, mean, max) = errors(|p| p.table == 1);
    println!("Table 1: n {n}, mean {mean:.3}, max {max:.3}");
    assert_eq!(n, 108);
    assert!(mean < 0.65, "{mean}");
    assert_eq!(points().iter().filter(|p| p.table == 1).count(), 162);
}
