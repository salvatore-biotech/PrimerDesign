//! The window and its commands. Computations run on blocking threads, never on
//! the thread that draws.

// No console window behind the application on Windows.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use primerdesign_gui::{Conditions, DesignRequest, DesignResponse, Details, Pair};
use tauri_plugin_dialog::DialogExt;

/// The stop flag of the latest run.
#[derive(Default)]
struct Current(Mutex<Arc<AtomicBool>>);

impl Current {
    /// Stops the previous run and returns the flag of a new one.
    fn replace(&self) -> Arc<AtomicBool> {
        let fresh = Arc::new(AtomicBool::new(false));
        let mut slot = self
            .0
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        slot.store(true, Ordering::Relaxed);
        *slot = Arc::clone(&fresh);
        fresh
    }
}

async fn blocking<T: Send + 'static>(
    work: impl FnOnce() -> Result<T, String> + Send + 'static,
) -> Result<T, String> {
    tauri::async_runtime::spawn_blocking(work)
        .await
        .map_err(|e| e.to_string())?
}

#[tauri::command]
async fn design(
    current: tauri::State<'_, Current>,
    request: DesignRequest,
) -> Result<DesignResponse, String> {
    let cancel = current.replace();
    blocking(move || primerdesign_gui::design(&request, &cancel).map_err(|e| e.to_string())).await
}

#[tauri::command]
fn cancel(current: tauri::State<'_, Current>) {
    current.replace();
}

#[tauri::command]
async fn details(
    left: String,
    right: String,
    probe: Option<String>,
    amplicon: String,
    conditions: Conditions,
) -> Result<Details, String> {
    blocking(move || {
        primerdesign_gui::details(&left, &right, probe.as_deref(), &amplicon, &conditions)
            .map_err(|e| e.to_string())
    })
    .await
}

/// Writes an export where the user says. `false` if they give up.
#[tauri::command]
async fn export(
    app: tauri::AppHandle,
    kind: String,
    id: String,
    pairs: Vec<Pair>,
) -> Result<bool, String> {
    blocking(move || {
        let text = primerdesign_gui::export(&kind, &id, &pairs).map_err(|e| e.to_string())?;
        let chosen = app
            .dialog()
            .file()
            .set_file_name(format!("primer.{kind}"))
            .add_filter(kind.to_uppercase(), &[kind.as_str()])
            .blocking_save_file();
        let Some(chosen) = chosen else {
            return Ok(false);
        };
        let path = chosen.into_path().map_err(|e| e.to_string())?;
        std::fs::write(&path, text).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(true)
    })
    .await
}

/// Opens the system print dialog, from which the sheet is saved as PDF.
#[tauri::command]
fn print(window: tauri::WebviewWindow) -> Result<(), String> {
    window.print().map_err(|e| e.to_string())
}

fn main() {
    let run = tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        .manage(Current::default())
        .invoke_handler(tauri::generate_handler![
            design, cancel, details, export, print
        ])
        .run(tauri::generate_context!());
    if let Err(error) = run {
        eprintln!("PrimerDesign cannot start: {error}");
    }
}
