//! Tm of one oligo and whole design runs.
#![allow(missing_docs)] // the criterion macros generate undocumented items

use std::hint::black_box;

use criterion::{Criterion, criterion_group, criterion_main};
use primerdesign_core::{Base, Chemistry, DesignConfig, SeqTarget};
use primerdesign_engine::{Designer, EngineSettings, Sites};
use primerdesign_thermo::DuplexThermo;

fn dna(len: usize, seed: u64) -> String {
    let mut state = seed;
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect()
}

fn benches(c: &mut Criterion) {
    let chemistry = Chemistry::default();
    let oligo: Vec<Base> = dna(20, 1).bytes().filter_map(Base::from_ascii).collect();
    c.bench_function("tm_20nt", |b| {
        b.iter(|| DuplexThermo::new(black_box(&oligo), &chemistry).map(|t| t.tm_c()));
    });
    let designer = Designer::new(
        &DesignConfig::default(),
        &chemistry,
        &EngineSettings::default(),
    );
    let Ok(designer) = designer else {
        return;
    };
    let mut group = c.benchmark_group("design");
    group.sample_size(10);
    for len in [1_000, 10_000] {
        let target = SeqTarget {
            sequence: dna(len, 2),
            ..SeqTarget::default()
        };
        group.bench_function(format!("{len}nt"), |b| {
            b.iter(|| designer.design(black_box(&target), Sites::default(), None));
        });
    }
    group.finish();
}

criterion_group!(all, benches);
criterion_main!(all);
