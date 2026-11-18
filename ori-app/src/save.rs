//! Saving a file the person asked for: an export, a library, a primer sheet.
//!
//! - **Web:** a download, as it always was.
//! - **Desktop:** a native Save dialog, then the same all-or-nothing write the
//!   library uses (`ori_core::store::write_export`). The dialog is modal to
//!   Ori's window and opens in the folder the last save went to.
//!
//! The answer distinguishes three things a caller has to treat differently:
//! saved (and where), cancelled, and failed. Cancelling must change nothing —
//! in particular "Save .gb" must not mark the edits as safe when no file was
//! written.

/// What is being saved.
pub enum Payload {
    Text(String),
    Bytes(Vec<u8>),
}

/// Where a save went.
#[derive(Debug, Clone, PartialEq)]
pub enum Saved {
    /// Handed to the browser as a download of this name.
    #[cfg_attr(feature = "desktop", allow(dead_code))]
    Downloaded(String),
    /// Written to this file.
    #[cfg_attr(not(feature = "desktop"), allow(dead_code))]
    Written(std::path::PathBuf),
}

impl Saved {
    /// The notice: "Downloaded x.gb" on the web, "Saved C:\…\x.gb" on the
    /// desktop — the full path, since the person just chose it and may want
    /// to check it went where they meant.
    pub fn describe(&self) -> String {
        match self {
            Saved::Downloaded(name) => format!("Downloaded {name}"),
            Saved::Written(path) => format!("Saved {}", path.display()),
        }
    }
}

/// The verb for buttons and tooltips: you download from a web page, and you
/// save from an application.
#[cfg(not(feature = "desktop"))]
pub const VERB: &str = "Download";
#[cfg(feature = "desktop")]
pub const VERB: &str = "Save";

/// Save `payload` under the suggested `name`. `Ok(None)` means the person
/// cancelled the dialog.
pub async fn save(name: String, payload: Payload) -> Result<Option<Saved>, String> {
    imp::save(name, payload).await
}

/// A file the person picked in the desktop Open dialog.
#[cfg(feature = "desktop")]
pub struct Opened {
    pub name: String,
    pub bytes: Vec<u8>,
    pub path: std::path::PathBuf,
}

/// Ask which file to open (desktop). `Ok(None)` means the person cancelled.
/// The folder it came from becomes where the next Save dialog opens.
#[cfg(feature = "desktop")]
pub async fn pick_file() -> Result<Option<Opened>, String> {
    imp::pick_file().await
}

/// Whether the map export should hand its bytes back rather than download
/// them itself.
pub const KEEP_BYTES: bool = cfg!(feature = "desktop");

#[cfg(not(feature = "desktop"))]
mod imp {
    use super::{Payload, Saved};
    use dioxus::prelude::*;

    pub async fn save(name: String, payload: Payload) -> Result<Option<Saved>, String> {
        // Data goes through the eval channel, so there is nothing to escape.
        // Binary crosses as a JSON array of numbers: bulky, fine at plasmid
        // sizes.
        let ev = document::eval(
            r#"
            const name = await dioxus.recv();
            const data = await dioxus.recv();
            const blob = typeof data === "string"
                ? new Blob([data], { type: "text/plain" })
                : new Blob([new Uint8Array(data)], { type: "application/octet-stream" });
            const url = URL.createObjectURL(blob);
            const a = Object.assign(document.createElement("a"), { href: url, download: name });
            document.body.appendChild(a); a.click(); a.remove();
            setTimeout(() => URL.revokeObjectURL(url), 1000);
            "#,
        );
        let _ = ev.send(name.clone());
        let _ = match payload {
            Payload::Text(t) => ev.send(t),
            Payload::Bytes(b) => ev.send(b),
        };
        Ok(Some(Saved::Downloaded(name)))
    }
}

#[cfg(feature = "desktop")]
mod imp {
    use super::{Payload, Saved};
    use ori_core::store;
    use std::path::{Path, PathBuf};
    use std::sync::Mutex;

    /// Where the last save went, so the next dialog opens there: saving a
    /// .gb, its .dna and its map one after another shouldn't mean finding the
    /// same folder three times.
    static LAST_DIR: Mutex<Option<PathBuf>> = Mutex::new(None);

    /// Remember `dir` as where the next Save dialog opens. Opening a file
    /// calls this too, so a construct opened from a folder is saved back
    /// beside it by default.
    pub fn remember_folder(dir: &Path) {
        *LAST_DIR.lock().unwrap_or_else(|e| e.into_inner()) = Some(dir.to_path_buf());
    }

    pub fn last_folder() -> Option<PathBuf> {
        LAST_DIR.lock().unwrap_or_else(|e| e.into_inner()).clone().filter(|d| d.is_dir())
    }

    pub async fn save(name: String, payload: Payload) -> Result<Option<Saved>, String> {
        let seam_dir = std::env::var(store::SAVE_DIR_VAR).ok().map(PathBuf::from).filter(|p| p.is_absolute());
        let answer = std::env::var(store::SAVE_ANSWER_VAR).ok();
        let path = match (seam_dir, answer.as_deref()) {
            // The browser checks' seams (see `ori_core::store`): straight
            // into a folder, or a scripted answer in place of the dialog.
            (Some(dir), _) => dir.join(&name),
            (None, Some("cancel")) => return Ok(None),
            (None, Some("suggested")) => {
                last_folder().ok_or("no folder to suggest: nothing has been opened or saved yet")?.join(&name)
            }
            _ => match ask(&name).await {
                Some(p) => p,
                None => return Ok(None),
            },
        };
        let bytes = match payload {
            Payload::Text(t) => t.into_bytes(),
            Payload::Bytes(b) => b,
        };
        store::write_export(&path, &bytes).map_err(|e| format!("{}: {e}", path.display()))?;
        if let Some(dir) = path.parent() {
            remember_folder(dir);
        }
        Ok(Some(Saved::Written(path)))
    }

    /// Every sequence format Ori reads, as the Open dialog's first filter.
    const READS: &[&str] = &["dna", "gb", "gbk", "genbank", "gbff", "ape", "fa", "fasta", "fna", "fas", "txt", "seq"];

    pub async fn pick_file() -> Result<Option<super::Opened>, String> {
        let path = match std::env::var(store::OPEN_ANSWER_VAR).ok() {
            // The browser checks' scripted answer (see `ori_core::store`).
            Some(a) if a == "cancel" => return Ok(None),
            Some(a) if Path::new(&a).is_absolute() => PathBuf::from(a),
            _ => {
                let mut dialog = rfd::AsyncFileDialog::new()
                    .add_filter("Sequence files", READS)
                    .add_filter("SnapGene", &["dna"])
                    .add_filter("GenBank", &["gb", "gbk", "genbank", "gbff"])
                    .add_filter("FASTA", &["fa", "fasta", "fna", "fas"])
                    .add_filter("All files", &["*"]);
                if let Some(dir) = last_folder() {
                    dialog = dialog.set_directory(dir);
                }
                let window = dioxus::desktop::window();
                dialog = dialog.set_parent(&*window.window);
                match dialog.pick_file().await {
                    Some(h) => h.path().to_path_buf(),
                    None => return Ok(None),
                }
            }
        };
        let bytes = std::fs::read(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        if let Some(dir) = path.parent() {
            remember_folder(dir);
        }
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        Ok(Some(super::Opened { name, bytes, path }))
    }

    async fn ask(name: &str) -> Option<PathBuf> {
        let mut dialog = rfd::AsyncFileDialog::new().set_file_name(name);
        if let Some((label, exts)) = store::file_type(name) {
            dialog = dialog.add_filter(label, exts);
        }
        if let Some(dir) = last_folder() {
            dialog = dialog.set_directory(dir);
        }
        // Modal to Ori's window, so it can't open behind it and leave the
        // app looking frozen.
        let window = dioxus::desktop::window();
        dialog = dialog.set_parent(&*window.window);
        dialog.save_file().await.map(|h| h.path().to_path_buf())
    }
}
