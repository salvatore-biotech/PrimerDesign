// criterion_group! expands to an undocumented function.
#![allow(missing_docs)]
//! Criterion benchmarks of the hot paths.

use criterion::{Criterion, black_box, criterion_group, criterion_main};
use primerdesign_core::{Chemistry, DnaSequence};
use primerdesign_dp::{AlignMode, DimerScoringMode, EnergyModel, ThalScratchpad};

fn bench(c: &mut Criterion) {
    let bases = |s| DnaSequence::parse(s).unwrap().concrete().unwrap();
    let model = EnergyModel::new(
        &Chemistry::default(),
        DimerScoringMode::ConditionIndependent37C,
    )
    .unwrap();
    let mut pad = ThalScratchpad::new();
    for (name, s) in [
        ("hairpin_20nt", "GCGTACCTGAAGTCAGGTAC"),
        ("hairpin_25nt", "GCGTACCTGAAGTCAGGTACGCATG"),
        ("hairpin_36nt", "GCGTACCTGAAGTCAGGTACGCATGCTTGACGGATC"),
    ] {
        let seq = bases(s);
        c.bench_function(name, |b| {
            b.iter(|| pad.fold(&model, black_box(&seq)).unwrap());
        });
    }
    let (a, b_) = (bases("GCGTACCTGAAGTCAGGTAC"), bases("TTGACCGATCGGATCCAGTA"));
    c.bench_function("dimer_20x20", |b| {
        b.iter(|| {
            pad.dimer(&model, black_box(&a), black_box(&b_), AlignMode::Any)
                .unwrap()
        });
    });
}

criterion_group!(benches, bench);
criterion_main!(benches);
