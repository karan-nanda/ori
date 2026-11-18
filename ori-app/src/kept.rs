//! Where the library, the history and the author's name are kept between
//! sessions.
//!
//! - **Web:** the browser's own storage (`localStorage`). Private to that
//!   browser, wiped when its site data is cleared, and capped at a few MB.
//! - **Desktop:** ordinary files in a folder of Ori's own (`%APPDATA%\Ori` on
//!   Windows; see `ori_core::store::data_dir`), written so that a failed save
//!   never costs the previous one. They are the same GenBank text the library
//!   exports, so any tool opens them.
//!
//! Everything above this module asks the same two questions — what was kept,
//! and keep this — and gets the same two answers on both: `Ok("")` for
//! "nothing kept yet", and `Err` for "couldn't tell". Those must never be
//! confused, because only the first makes it safe to start writing.

/// What is kept. One slot, one file (or one storage key).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Slot {
    Library,
    History,
    Author,
}

/// Where things are kept, for messages: "couldn't be saved {WHERE}".
#[cfg(not(feature = "desktop"))]
pub const WHERE: &str = "in this browser";
#[cfg(feature = "desktop")]
pub const WHERE: &str = "on this computer";

/// Read what was kept. `Ok("")` means nothing has been kept yet.
pub async fn read(slot: Slot) -> Result<String, String> {
    imp::read(slot).await
}

/// Keep `text`, replacing what was kept before. An empty string is kept as
/// "nothing", not skipped: emptying the library is a change like any other.
pub async fn write(slot: Slot, text: String) -> Result<(), String> {
    imp::write(slot, text).await
}

/// The folder the desktop app keeps its files in, for showing to the person.
/// `None` on the web, where there is no folder to show.
pub fn folder() -> Option<std::path::PathBuf> {
    imp::folder()
}

/// Open the folder in the system's file manager, so a person can see that
/// their library is files they own. Creates it first if nothing has been
/// saved yet, so the button never opens onto an error.
#[cfg(feature = "desktop")]
pub fn reveal() {
    let Some(dir) = folder() else { return };
    let _ = std::fs::create_dir_all(&dir);
    let opener = match std::env::consts::OS {
        "windows" => "explorer",
        "macos" => "open",
        _ => "xdg-open",
    };
    let _ = std::process::Command::new(opener).arg(&dir).spawn();
}

/// No folder to open on the web.
#[cfg(not(feature = "desktop"))]
pub fn reveal() {}

#[cfg(not(feature = "desktop"))]
mod imp {
    use super::Slot;
    use dioxus::prelude::*;

    fn key(slot: Slot) -> &'static str {
        match slot {
            Slot::Library => "ori.library.v1",
            Slot::History => "ori.history.v1",
            Slot::Author => "ori.author.v1",
        }
    }

    pub async fn read(slot: Slot) -> Result<String, String> {
        // The answer comes back through the script's *return value*, which is
        // what `join` reads — a `dioxus.send` here is received by nobody and
        // arrives as an empty string, which is how the first version of this
        // silently reported "no stored library" every time.
        //
        // It is prefixed rather than bare so that "there is nothing stored"
        // and "the question couldn't be answered" don't look alike.
        let ev = document::eval(
            r#"
            const key = await dioxus.recv();
            try {
                const v = localStorage.getItem(key);
                return "ok:" + (v === null ? "" : v);
            } catch (e) {
                return "err:" + String(e && e.name ? e.name : e);
            }
            "#,
        );
        let _ = ev.send(key(slot).to_string());
        let answer = ev.join::<String>().await.unwrap_or_default();
        match answer.strip_prefix("ok:") {
            Some(text) => Ok(text.to_string()),
            None => Err(answer.strip_prefix("err:").unwrap_or("no answer from the browser").to_string()),
        }
    }

    pub async fn write(slot: Slot, text: String) -> Result<(), String> {
        let mut ev = document::eval(
            r#"
            const key = await dioxus.recv();
            const text = await dioxus.recv();
            try {
                if (text === "") localStorage.removeItem(key);
                else localStorage.setItem(key, text);
                dioxus.send("");
            } catch (e) {
                dioxus.send(String(e && e.name ? e.name : e));
            }
            "#,
        );
        let _ = ev.send(key(slot).to_string());
        let _ = ev.send(text);
        match ev.recv::<String>().await {
            Ok(err) if err.is_empty() => Ok(()),
            Ok(err) => Err(err),
            Err(e) => Err(format!("{e:?}")),
        }
    }

    pub fn folder() -> Option<std::path::PathBuf> {
        None
    }
}

#[cfg(feature = "desktop")]
mod imp {
    use super::Slot;
    use ori_core::store;
    use std::path::PathBuf;

    fn file(slot: Slot) -> &'static str {
        match slot {
            Slot::Library => store::LIBRARY_FILE,
            Slot::History => store::HISTORY_FILE,
            Slot::Author => store::AUTHOR_FILE,
        }
    }

    pub fn folder() -> Option<PathBuf> {
        store::data_dir(|k| std::env::var(k).ok(), std::env::consts::OS)
    }

    fn path(slot: Slot) -> Result<PathBuf, String> {
        folder()
            .map(|d| d.join(file(slot)))
            .ok_or_else(|| "no folder to keep files in: neither ORI_DATA_DIR nor the usual one is set".to_string())
    }

    // Plain synchronous file calls: a library is kilobytes to a few megabytes,
    // a save is done before the next frame, and one writer at a time means
    // two quick saves can't land out of order.
    pub async fn read(slot: Slot) -> Result<String, String> {
        let p = path(slot)?;
        store::read_text(&p).map_err(|e| format!("{}: {e}", p.display()))
    }

    pub async fn write(slot: Slot, text: String) -> Result<(), String> {
        let p = path(slot)?;
        store::write_atomic(&p, text.as_bytes()).map_err(|e| format!("{}: {e}", p.display()))
    }
}
