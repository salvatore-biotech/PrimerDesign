//! The window and its commands. Computations run on blocking threads, never on
//! the thread that draws.

// No console window behind the application on Windows.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::SystemTime;

use primerdesign_core::PrimerError;
use primerdesign_gui::exons::{self, Lookup};
use primerdesign_gui::genomes::{GenomeStatus, Store};
use primerdesign_gui::{Conditions, DesignRequest, DesignResponse, Details, Pair, Reference};
use primerdesign_masker::Genome;
use tauri::Manager;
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

/// The genome of the last run, with the path, length and modification time
/// of each file it was read from.
type Loaded = (Vec<Read>, Arc<Genome>);
type Read = (PathBuf, u64, Option<SystemTime>);

#[derive(Default)]
struct Cache(Arc<Mutex<Option<Loaded>>>);

/// The genome at `path`, with the transcripts at `transcripts` after it, read
/// again only if a file changed. Only one is kept, and none without a path.
fn load(
    slot: &Mutex<Option<Loaded>>,
    path: Option<&Path>,
    transcripts: Option<&Path>,
    cancel: &AtomicBool,
) -> Result<Option<Arc<Genome>>, PrimerError> {
    // Held while reading, so that two genomes are never loaded at once.
    let mut slot = slot.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    // A run already replaced must not undo what the newer one loaded.
    if cancel.load(Ordering::Relaxed) {
        return Err(PrimerError::Cancelled);
    }
    let Some(path) = path else {
        *slot = None;
        return Ok(None);
    };
    let files = std::iter::once(path)
        .chain(transcripts)
        .map(|path| {
            let file = std::fs::metadata(path).map_err(|source| PrimerError::Io {
                path: path.to_path_buf(),
                source,
            })?;
            Ok((path.to_path_buf(), file.len(), file.modified().ok()))
        })
        .collect::<Result<Vec<Read>, PrimerError>>()?;
    if let Some((read, genome)) = slot.as_ref() {
        if *read == files {
            return Ok(Some(Arc::clone(genome)));
        }
    }
    *slot = None; // before reading, to not hold both
    let mut genome = Genome::open(path, Some(cancel))?;
    if let Some(transcripts) = transcripts {
        // Told apart from a damaged genome by the name it is refused under.
        let rna = Genome::open_transcripts(transcripts, Some(cancel)).map_err(|e| match e {
            PrimerError::InvalidParameter { reason, .. } => PrimerError::InvalidParameter {
                name: "transcripts",
                reason,
            },
            other => other,
        })?;
        genome.append(rna);
    }
    let genome = Arc::new(genome);
    *slot = Some((files, Arc::clone(&genome)));
    Ok(Some(genome))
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
    cache: tauri::State<'_, Cache>,
    store: tauri::State<'_, Arc<Store>>,
    lookup: tauri::State<'_, Arc<Lookup>>,
    request: DesignRequest,
) -> Result<DesignResponse, String> {
    let cancel = current.replace();
    let slot = Arc::clone(&cache.0);
    let store = Arc::clone(&store);
    let lookup = Arc::clone(&lookup);
    blocking(move || {
        // Before the genome: quick to fail.
        let junctions = exons::resolve(&request, &lookup, &cancel).map_err(|e| e.to_string())?;
        let (path, builtin) = match &request.reference {
            None => (None, None),
            Some(Reference::File(path)) => (Some(path.clone()), None),
            Some(Reference::Builtin(id)) => (Some(store.path(id)?), Some(id)),
        };
        let (transcripts, unchecked) = match builtin.and_then(|id| store.transcripts(id)) {
            None => (None, None),
            Some(Ok(path)) => (Some(path), None),
            Some(Err(why)) => (None, Some(why)),
        };
        let genome = load(&slot, path.as_deref(), transcripts.as_deref(), &cancel).map_err(
            |error| match (builtin, error) {
                (
                    Some(id),
                    PrimerError::InvalidParameter {
                        name: "transcripts",
                        ..
                    },
                ) => {
                    store.discard_transcripts(id);
                    "The stored transcripts were damaged and are being downloaded again.".to_owned()
                }
                (Some(id), PrimerError::InvalidParameter { .. }) => {
                    store.discard(id);
                    "The stored genome was damaged and is being downloaded again.".to_owned()
                }
                (_, error) => error.to_string(),
            },
        )?;
        let mut response =
            primerdesign_gui::design(&request, &cancel, genome.as_deref(), &junctions)
                .map_err(|e| e.to_string())?;
        if let Some(why) = unchecked {
            response.warnings.insert(0, why);
        }
        Ok(response)
    })
    .await
}

/// Where the built-in genomes stand.
#[tauri::command]
fn genomes(store: tauri::State<'_, Arc<Store>>) -> Vec<GenomeStatus> {
    store.status()
}

#[tauri::command]
fn genome_stop(store: tauri::State<'_, Arc<Store>>, id: String) {
    store.stop(&id);
}

/// Downloads or resumes a stopped or failed genome.
#[tauri::command]
fn genome_start(store: tauri::State<'_, Arc<Store>>, id: String) {
    store.start(&id);
}

/// Asks for the reference genome. Only its path goes to the window: these
/// files are too large for it to read.
#[tauri::command]
async fn pick_reference(app: tauri::AppHandle) -> Result<Option<PathBuf>, String> {
    blocking(move || {
        app.dialog()
            .file()
            .add_filter("FASTA", &["fa", "fasta", "fna", "gz"])
            .blocking_pick_file()
            .map(|chosen| chosen.into_path().map_err(|e| e.to_string()))
            .transpose()
    })
    .await
}

/// Asks for an annotation file; only its path goes to the window.
#[tauri::command]
async fn pick_annotation(app: tauri::AppHandle) -> Result<Option<PathBuf>, String> {
    blocking(move || {
        app.dialog()
            .file()
            .add_filter(
                "GFF3, GenBank or feature table",
                &["gff", "gff3", "gb", "gbk", "gbff", "tbl", "txt", "gz"],
            )
            .blocking_pick_file()
            .map(|chosen| chosen.into_path().map_err(|e| e.to_string()))
            .transpose()
    })
    .await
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
        .manage(Cache::default())
        .manage(Arc::new(Lookup::default()))
        .setup(|app| {
            // The download runs on its own thread: the window does not wait.
            let dir = app.path().app_local_data_dir()?.join("genomes");
            app.manage(Arc::new(Store::new(dir)));
            Ok(())
        })
        .invoke_handler(tauri::generate_handler![
            design,
            cancel,
            details,
            export,
            print,
            pick_reference,
            pick_annotation,
            genomes,
            genome_stop,
            genome_start
        ])
        .run(tauri::generate_context!());
    if let Err(error) = run {
        eprintln!("PrimerDesign cannot start: {error}");
    }
}
