//! Agreement with an independent implementation (Biopython), and with the
//! ΔG°37 tables printed in SantaLucia & Hicks (2004).

use primerdesign_core::{Base, Chemistry, DnaSequence, MonovalentSalt};
use primerdesign_thermo::{
    DuplexThermo, T37_KELVIN, dangling_end_3p, dangling_end_5p, internal_mismatch,
    nearest_neighbor, owczarzy_correction, tables,
};

fn bases(s: &str) -> Vec<Base> {
    DnaSequence::parse(s).unwrap().concrete().unwrap()
}

#[test]
fn matches_biopython_within_0_05_c() {
    let data = include_str!("data/biopython_reference.csv");
    let mut regimes = [0usize; 3];
    let mut worst: f64 = 0.0;
    for line in data.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        let num = |i: usize| f[i].parse::<f64>().unwrap();
        let chemistry = Chemistry {
            na_mm: num(1),
            k_mm: num(2),
            mg_mm: num(3),
            dntp_mm: num(4),
            dna_nm: num(5),
            monovalent_salt: MonovalentSalt::Owczarzy,
            ..Chemistry::default()
        };
        let seq = bases(f[0]);
        let got = DuplexThermo::new(&seq, &chemistry).unwrap().tm_c();
        worst = worst.max((got - num(6)).abs());
        assert!((got - num(6)).abs() <= 0.05, "{line}: got {got}");
        let salt = owczarzy_correction(
            0.5,
            seq.len(),
            chemistry.monovalent_molar(),
            chemistry.free_mg_molar(),
        )
        .unwrap();
        regimes[salt.regime as usize] += 1;
    }
    assert!(regimes.iter().all(|&n| n > 0), "{regimes:?}");
    println!("worst difference {worst} °C, regimes {regimes:?}");
}

/// Table 1: ΔG°37 of the ten stacks, in the order AA AT TA CA GT CT GA CG GC GG.
#[test]
fn watson_crick_stacks_reproduce_table_1() {
    for (dimer, dg) in [
        ("AA", -1.00),
        ("AT", -0.88),
        ("TA", -0.58),
        ("CA", -1.45),
        ("GT", -1.44),
        ("CT", -1.28),
        ("GA", -1.30),
        ("CG", -2.17),
        ("GC", -2.24),
        ("GG", -1.84),
    ] {
        let b = bases(dimer);
        let p = tables::WATSON_CRICK[((b[0] as usize) << 2) | b[1] as usize];
        assert!((p.delta_g(T37_KELVIN) - dg).abs() < 0.03, "{dimer}");
        // Reading the other strand gives the same stack.
        let (x, y) = (b[1].complement(), b[0].complement());
        assert_eq!(p, tables::WATSON_CRICK[((x as usize) << 2) | y as usize]);
    }
    assert!((nearest_neighbor(&bases("GC")).unwrap().dh - -9.6).abs() < 1e-12);
}

/// Table 2: every internal single mismatch, within the rounding of the paper.
#[test]
fn internal_mismatches_reproduce_table_2() {
    // (5' base, 3' base of the top stack; X on top; values for Y = A, C, G, T)
    const NONE: f64 = f64::NAN;
    let blocks: [(char, char, [[f64; 4]; 4]); 4] = [
        (
            'G',
            'C',
            [
                [0.17, 0.81, -0.25, NONE],
                [0.47, 0.79, NONE, 0.62],
                [-0.52, NONE, -1.11, 0.08],
                [NONE, 0.98, -0.59, 0.45],
            ],
        ),
        (
            'C',
            'G',
            [
                [0.43, 0.75, 0.03, NONE],
                [0.79, 0.70, NONE, 0.62],
                [0.11, NONE, -0.11, -0.47],
                [NONE, 0.40, -0.32, -0.12],
            ],
        ),
        (
            'A',
            'T',
            [
                [0.61, 0.88, 0.14, NONE],
                [0.77, 1.33, NONE, 0.64],
                [0.02, NONE, -0.13, 0.71],
                [NONE, 0.73, 0.07, 0.69],
            ],
        ),
        (
            'T',
            'A',
            [
                [0.69, 0.92, 0.42, NONE],
                [1.33, 1.05, NONE, 0.97],
                [0.74, NONE, 0.44, 0.43],
                [NONE, 0.75, 0.34, 0.68],
            ],
        ),
    ];
    let acgt = [Base::A, Base::C, Base::G, Base::T];
    let mut checked = 0;
    for (top, bottom, rows) in blocks {
        let (top, bottom) = (bases(&top.to_string())[0], bases(&bottom.to_string())[0]);
        for (x, row) in acgt.into_iter().zip(rows) {
            for (y, dg) in acgt.into_iter().zip(row) {
                if dg.is_nan() {
                    continue;
                }
                let p = internal_mismatch(top, x, bottom, y).unwrap();
                assert!(
                    (p.delta_g(T37_KELVIN) - dg).abs() < 0.1,
                    "{top:?}{x:?}/{bottom:?}{y:?}"
                );
                // The same stack read from the other strand (defect F07).
                assert_eq!(internal_mismatch(y, bottom, x, top), Some(p));
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 48);
}

/// Table 3: dangling ends.
#[test]
fn dangling_ends_reproduce_table_3() {
    let acgt = [Base::A, Base::C, Base::G, Base::T];
    // Rows: 5' dangling X on a base whose partner is T, G, C, A.
    let five = [
        (Base::A, [-0.51, -0.42, -0.62, -0.71]),
        (Base::C, [-0.96, -0.52, -0.72, -0.58]),
        (Base::G, [-0.58, -0.34, -0.56, -0.61]),
        (Base::T, [-0.50, -0.02, 0.48, -0.10]),
    ];
    let three = [
        (Base::A, [-0.12, 0.28, -0.01, 0.13]),
        (Base::C, [-0.82, -0.31, -0.01, -0.52]),
        (Base::G, [-0.92, -0.23, -0.44, -0.35]),
        (Base::T, [-0.48, -0.19, -0.50, -0.29]),
    ];
    for (paired, row) in five {
        for (x, dg) in acgt.into_iter().zip(row) {
            let p = dangling_end_5p(paired, x).unwrap();
            assert!(
                (p.delta_g(T37_KELVIN) - dg).abs() < 0.1,
                "5' {x:?}{paired:?}"
            );
        }
    }
    for (paired, row) in three {
        for (x, dg) in acgt.into_iter().zip(row) {
            let p = dangling_end_3p(paired, x).unwrap();
            assert!(
                (p.delta_g(T37_KELVIN) - dg).abs() < 0.1,
                "3' {paired:?}{x:?}"
            );
        }
    }
}
