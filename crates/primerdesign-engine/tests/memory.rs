//! Milestone 4 gate: a 50 kb template stays below 300 MB of peak memory. Alone
//! in its binary, so that the peak of the process is that of this run.

use primerdesign_core::{Chemistry, DesignConfig, SeqTarget};
use primerdesign_engine::{Designer, EngineSettings, Sites};

#[cfg(target_os = "linux")]
#[test]
fn a_50_kb_template_stays_below_300_mb() {
    let mut state = 42u64;
    let sequence = (0..50_000)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect();
    #[allow(clippy::single_range_in_vec_init)] // a list that holds one range
    let config = DesignConfig {
        product_size_ranges: vec![100..=1000],
        ..DesignConfig::default()
    };
    let designer =
        Designer::new(&config, &Chemistry::default(), &EngineSettings::default()).unwrap();
    let target = SeqTarget {
        sequence,
        ..SeqTarget::default()
    };
    let result = designer.design(&target, Sites::default(), None).unwrap();
    assert_eq!(result.pairs.len(), 5);
    let status = std::fs::read_to_string("/proc/self/status").unwrap();
    let peak_kb: usize = status
        .lines()
        .find_map(|l| l.strip_prefix("VmHWM:"))
        .and_then(|v| v.split_whitespace().next())
        .unwrap()
        .parse()
        .unwrap();
    println!(
        "peak {peak_kb} kB, lefts {}, pairs considered {}",
        result.left_stats.ok, result.pair_stats.considered
    );
    assert!(peak_kb < 300 * 1024, "{peak_kb} kB");
}
