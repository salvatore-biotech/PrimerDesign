//! Python (`--features python`) and WebAssembly (`--features wasm`) bindings.
//! Both are thin layers over [`api`]. There is no global state: every call gets
//! its conditions as an argument.
//!
//! The workspace forbids `unsafe`; this crate can only deny it, because the
//! binding macros generate it. None is written by hand.
#![deny(unsafe_code)]

pub mod api;
#[cfg(feature = "python")]
mod python;
#[cfg(feature = "wasm")]
mod wasm;
