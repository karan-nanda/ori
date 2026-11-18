//! Where the desktop app keeps its files, and how it writes them.
//!
//! In a browser the library and history live in the browser's own storage. The
//! desktop app keeps them as ordinary files in a folder of their own — the same
//! GenBank text, so a person can open, copy, back up or email them like any
//! other document, and the folder is what their IT department already backs up.
//!
//! Two promises, and the tests below hold this module to both:
//!
//! - **A save never leaves you with less than you had.** The new text goes to a
//!   temporary file beside the real one and is renamed over it only once it is
//!   completely on disk, so a crash, a full disk or a pulled plug mid-save
//!   leaves the previous file whole. The previous version is also kept as
//!   `<name>.bak`, which is the copy to reach for after a save that worked but
//!   shouldn't have (everything deleted by mistake, say).
//! - **"Nothing there" and "couldn't read it" never look alike.** A missing file
//!   is an empty library; a file that exists but can't be read, or isn't text,
//!   is an error. The app only starts writing after a successful read, so the
//!   second case never ends with an empty library saved over the only copy.

use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};

/// The environment variable that overrides the data folder. Used by the
/// browser checks to give each run a clean folder, and by anybody who wants
/// the library on a particular drive.
pub const DATA_DIR_VAR: &str = "ORI_DATA_DIR";

/// The files in the data folder, one per thing kept.
pub const LIBRARY_FILE: &str = "library.gb";
pub const HISTORY_FILE: &str = "history.gb";
pub const AUTHOR_FILE: &str = "author.txt";

/// The folder the desktop app keeps its files in, worked out from the
/// environment the way each OS expects:
///
/// - `ORI_DATA_DIR`, if it is set to an absolute path, wins everywhere.
/// - Windows: `%APPDATA%\Ori` (roaming, so it follows the person between
///   machines on a domain).
/// - macOS: `~/Library/Application Support/Ori`.
/// - Elsewhere: `$XDG_DATA_HOME/ori`, or `~/.local/share/ori`.
///
/// `env` is passed in rather than read here so the rules can be tested without
/// touching the real environment. A relative or empty value is ignored rather
/// than resolved against whatever directory the app happened to start in.
pub fn data_dir(env: impl Fn(&str) -> Option<String>, os: &str) -> Option<PathBuf> {
    let abs = |k: &str| env(k).map(PathBuf::from).filter(|p| p.is_absolute());
    if let Some(p) = abs(DATA_DIR_VAR) {
        return Some(p);
    }
    match os {
        "windows" => abs("APPDATA").map(|p| p.join("Ori")),
        "macos" => abs("HOME").map(|p| p.join("Library").join("Application Support").join("Ori")),
        _ => abs("XDG_DATA_HOME")
            .map(|p| p.join("ori"))
            .or_else(|| abs("HOME").map(|p| p.join(".local").join("share").join("ori"))),
    }
}

/// Read a kept file as text. A file that isn't there yet reads as `""` — the
/// first run, an empty library. Anything else that goes wrong is an error,
/// including bytes that aren't UTF-8: GenBank is text, so a file that isn't
/// has been damaged or replaced, and treating it as empty would let the next
/// save destroy it.
pub fn read_text(path: &Path) -> io::Result<String> {
    match fs::read(path) {
        // The caller names the file; saying it here too reads it out twice.
        Ok(bytes) => String::from_utf8(bytes)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "not a text file")),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(String::new()),
        Err(e) => Err(e),
    }
}

/// The backup kept beside `path`: `library.gb` → `library.gb.bak`.
pub fn backup_path(path: &Path) -> PathBuf {
    let mut name = path.file_name().unwrap_or_default().to_os_string();
    name.push(".bak");
    path.with_file_name(name)
}

/// Write `bytes` to `path` so that the file is always either the old version
/// or the new one, never part of either. Creates the folder if needed, and
/// keeps the version being replaced as `<name>.bak`.
pub fn write_atomic(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let dir = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    fs::create_dir_all(dir)?;

    let mut tmp_name = path.file_name().unwrap_or_default().to_os_string();
    tmp_name.push(".tmp");
    let tmp = path.with_file_name(tmp_name);
    {
        let mut f = fs::File::create(&tmp)?;
        f.write_all(bytes)?;
        // On disk, not just handed to the OS: the rename below is what makes
        // the new text "the file", and it must not be able to land first.
        f.sync_all()?;
    }

    // The backup is taken only once the new text is safely written, and it is
    // a copy, so the real file is never absent — not even for an instant.
    if path.exists() {
        fs::copy(path, backup_path(path))?;
    }
    // Replaces an existing file on every platform std supports (on Windows
    // through MoveFileEx with MOVEFILE_REPLACE_EXISTING).
    fs::rename(&tmp, path)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// A fresh folder per test, under the system temp folder.
    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("ori-store-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    fn env(pairs: &[(&str, &str)]) -> impl Fn(&str) -> Option<String> {
        let m: HashMap<String, String> = pairs.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
        move |k| m.get(k).cloned()
    }

    #[test]
    fn each_os_keeps_its_files_where_its_users_look() {
        // Each OS's paths are only absolute on that OS, so each half runs where
        // its paths mean something.
        if cfg!(windows) {
            let win = data_dir(env(&[("APPDATA", r"C:\Users\a\AppData\Roaming")]), "windows").unwrap();
            assert_eq!(win, PathBuf::from(r"C:\Users\a\AppData\Roaming\Ori"));
        } else {
            let mac = data_dir(env(&[("HOME", "/Users/a")]), "macos").unwrap();
            assert_eq!(mac, PathBuf::from("/Users/a/Library/Application Support/Ori"));
            let xdg = data_dir(env(&[("HOME", "/home/a"), ("XDG_DATA_HOME", "/data")]), "linux").unwrap();
            assert_eq!(xdg, PathBuf::from("/data/ori"));
            let home = data_dir(env(&[("HOME", "/home/a")]), "linux").unwrap();
            assert_eq!(home, PathBuf::from("/home/a/.local/share/ori"));
        }
    }

    /// The override is what lets a test, or a person, choose the folder.
    #[test]
    fn the_override_wins_and_a_relative_one_is_ignored() {
        let here = std::env::temp_dir().join("chosen");
        let chosen = here.to_string_lossy().to_string();
        let got = data_dir(env(&[(DATA_DIR_VAR, &chosen), ("APPDATA", &chosen)]), "windows").unwrap();
        assert_eq!(got, here);

        // "ori-data" would land wherever the app was started from: a different
        // folder from a shortcut than from a terminal, and a library that seems
        // to vanish. Refused, so the OS default applies.
        let appdata = std::env::temp_dir().to_string_lossy().to_string();
        let got = data_dir(env(&[(DATA_DIR_VAR, "ori-data"), ("APPDATA", &appdata)]), "windows").unwrap();
        assert!(got.ends_with("Ori"));
        assert!(data_dir(env(&[]), "windows").is_none());
    }

    #[test]
    fn a_missing_file_is_an_empty_library_and_a_damaged_one_is_an_error() {
        let d = scratch("read");
        assert_eq!(read_text(&d.join(LIBRARY_FILE)).unwrap(), "");

        let bad = d.join("bad.gb");
        fs::write(&bad, [0xff, 0xfe, 0x00, 0x9f]).unwrap();
        assert!(read_text(&bad).is_err(), "bytes that aren't text must not read as an empty library");

        // A folder where the file should be is not "nothing there" either.
        let dir = d.join("dir.gb");
        fs::create_dir_all(&dir).unwrap();
        assert!(read_text(&dir).is_err());
    }

    #[test]
    fn a_save_replaces_the_file_and_keeps_the_last_version() {
        let d = scratch("write");
        let p = d.join("sub").join(LIBRARY_FILE); // the folder doesn't exist yet
        write_atomic(&p, b"first").unwrap();
        assert_eq!(read_text(&p).unwrap(), "first");
        assert!(!backup_path(&p).exists(), "nothing to back up on the first save");

        write_atomic(&p, b"second").unwrap();
        assert_eq!(read_text(&p).unwrap(), "second");
        assert_eq!(read_text(&backup_path(&p)).unwrap(), "first");

        // Saving an empty library is a real save — and the backup is exactly
        // what somebody who emptied it by mistake needs.
        write_atomic(&p, b"").unwrap();
        assert_eq!(read_text(&p).unwrap(), "");
        assert_eq!(read_text(&backup_path(&p)).unwrap(), "second");

        let left: Vec<_> = fs::read_dir(p.parent().unwrap()).unwrap().map(|e| e.unwrap().file_name()).collect();
        assert_eq!(left.len(), 2, "no temporary file left behind: {left:?}");
    }

    /// The promise that matters: a save that fails part-way leaves the old
    /// file exactly as it was. The temporary file's name is occupied by a
    /// folder, so the write fails before the real file is touched.
    #[test]
    fn a_failed_save_leaves_the_old_file_whole() {
        let d = scratch("fail");
        let p = d.join(LIBRARY_FILE);
        write_atomic(&p, b"the only copy").unwrap();
        fs::create_dir_all(d.join("library.gb.tmp")).unwrap();

        assert!(write_atomic(&p, b"half a libr").is_err());
        assert_eq!(read_text(&p).unwrap(), "the only copy");
    }
}
