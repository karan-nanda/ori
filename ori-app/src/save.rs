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

    pub async fn save(name: String, payload: Payload) -> Result<Option<Saved>, String> {
        let path = match std::env::var(store::SAVE_DIR_VAR).ok().map(PathBuf::from).filter(|p| p.is_absolute()) {
            // The browser checks' seam: no dialog, straight into the folder.
            Some(dir) => dir.join(&name),
            None => match ask(&name).await {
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
            *LAST_DIR.lock().unwrap_or_else(|e| e.into_inner()) = Some(dir.to_path_buf());
        }
        Ok(Some(Saved::Written(path)))
    }

    async fn ask(name: &str) -> Option<PathBuf> {
        let mut dialog = rfd::AsyncFileDialog::new().set_file_name(name);
        if let Some((label, exts)) = store::file_type(name) {
            dialog = dialog.add_filter(label, exts);
        }
        let last = LAST_DIR.lock().unwrap_or_else(|e| e.into_inner()).clone();
        if let Some(dir) = last.filter(|d| Path::new(d).is_dir()) {
            dialog = dialog.set_directory(dir);
        }
        // Modal to Ori's window, so it can't open behind it and leave the
        // app looking frozen.
        let window = dioxus::desktop::window();
        dialog = dialog.set_parent(&*window.window);
        dialog.save_file().await.map(|h| h.path().to_path_buf())
    }
}
