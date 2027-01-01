//! Input formats and commands of the `primerdesign` tool. Nothing here
//! terminates the process: the binary turns results into exit codes.
#![forbid(unsafe_code)]

pub mod boulder;
pub mod commands;
pub mod fasta;
mod options;

pub use options::Cli;

use primerdesign_core::PrimerError;

/// Exit codes of the tool.
pub mod exit {
    /// Everything was done.
    pub const OK: u8 = 0;
    /// Every input was processed, but some template has no primer pair.
    pub const NO_PAIRS: u8 = 1;
    /// Wrong command line (the code `clap` itself uses).
    pub const USAGE: u8 = 2;
    /// Invalid input data.
    pub const INPUT: u8 = 3;
    /// A file could not be read or written.
    pub const IO: u8 = 4;
    /// A computation failed.
    pub const INTERNAL: u8 = 5;
    /// Stopped by SIGINT or SIGTERM.
    pub const INTERRUPTED: u8 = 6;
}

/// The exit code for an error.
#[must_use]
pub fn exit_code(error: &PrimerError) -> u8 {
    match error {
        PrimerError::Cancelled => exit::INTERRUPTED,
        PrimerError::Io { .. } => exit::IO,
        PrimerError::NonFinite { .. } => exit::INTERNAL,
        _ => exit::INPUT,
    }
}
