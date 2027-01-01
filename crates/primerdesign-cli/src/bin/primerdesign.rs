//! Entry point: signals, argument parsing, exit code.
#![forbid(unsafe_code)]

use std::io::Write;
use std::process::ExitCode;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use clap::Parser;
use primerdesign_cli::{Cli, commands, exit, exit_code};

fn main() -> ExitCode {
    let cli = Cli::parse();
    let cancel = Arc::new(AtomicBool::new(false));
    let flag = Arc::clone(&cancel);
    // The handler runs on its own thread, not in signal context. A second
    // signal stops at once, for work that has no checkpoint.
    let installed = ctrlc::set_handler(move || {
        if flag.swap(true, Ordering::SeqCst) {
            std::process::exit(i32::from(exit::INTERRUPTED));
        }
    });
    if let Err(error) = installed {
        let _ = writeln!(std::io::stderr(), "warning: no signal handler: {error}");
    }
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let result = commands::run(&cli, &cancel, &mut out).and_then(|code| {
        out.flush().map_err(commands::write_error)?;
        Ok(code)
    });
    match result {
        Ok(code) => ExitCode::from(code),
        Err(error) => {
            let _ = writeln!(std::io::stderr(), "error: {error}");
            ExitCode::from(exit_code(&error))
        }
    }
}
