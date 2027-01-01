//! The hot loop must not allocate once the scratchpads are warm.

use primerdesign_core::{Base, Chemistry, DnaSequence};
use primerdesign_dp::{
    AlignMode, DimerScoringMode, DpalMode, DpalScores, DpalScratchpad, EnergyModel, ThalScratchpad,
};

#[global_allocator]
static ALLOCATOR: dhat::Alloc = dhat::Alloc;

#[test]
fn warm_scratchpads_do_not_allocate() {
    let _profiler = dhat::Profiler::builder().testing().build();
    let bases = |s: &str| -> Vec<Base> { DnaSequence::parse(s).unwrap().concrete().unwrap() };
    let a = bases("GCGTACCTGAAGTCAGGTACGCATG");
    let b = bases("CATGCGTACCTGACTTCAGGT");
    let template = bases(&"GATTACAGGTCCATGCGTACCTGACTTCAGGTACGCAAGT".repeat(12));
    let reaction = DimerScoringMode::ReactionConditions { temp_c: 60.0 };
    let model = EnergyModel::new(&Chemistry::default(), reaction).unwrap();
    let mut thal = ThalScratchpad::new();
    let mut dpal = DpalScratchpad::new();
    let mut run = || {
        for (x, y) in [(&a, &b), (&b, &a)] {
            thal.dimer(&model, x, y, AlignMode::Any).unwrap();
            thal.dimer(&model, x, y, AlignMode::End3).unwrap();
            thal.fold(&model, x).unwrap();
            dpal.score(DpalScores::default(), x, y, DpalMode::Local)
                .unwrap();
            dpal.align(DpalScores::default(), x, y, DpalMode::End3)
                .unwrap();
        }
        thal.fold_window(&model, &template, 200..220, 150).unwrap();
        thal.mispriming(&model, &a, &template, 5).unwrap();
    };
    run();
    let before = dhat::HeapStats::get().total_blocks;
    for _ in 0..3 {
        run();
    }
    let after = dhat::HeapStats::get().total_blocks;
    dhat::assert_eq!(before, after);
}
