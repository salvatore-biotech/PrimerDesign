//! `cargo +nightly fuzz run boulder`
#![no_main]

use libfuzzer_sys::fuzz_target;
use primerdesign_cli::boulder;
use primerdesign_core::{Chemistry, DesignConfig};

fuzz_target!(|data: &[u8]| {
    let Ok(records) = boulder::parse(data) else {
        return;
    };
    let (config, chemistry) = (DesignConfig::default(), Chemistry::default());
    for record in records {
        if let Ok(request) = record.request(&config, &chemistry) {
            let _ = request.target.normalize(&request.config);
        }
    }
});
