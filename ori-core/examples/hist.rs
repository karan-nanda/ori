//! Write a history file so a reader that isn't Ori can be pointed at it.
//!
//!     cargo run -p ori-core --example hist -- <out.gb>
//!
//! The history travels as a multi-record GenBank file, and the claim that
//! every tool reads it is only worth anything if somebody checks. See
//! `tools/history_check.py`.

use std::env;
use std::fs;

use ori_core::history::{History, Verb};
use ori_core::plasmid::Plasmid;

fn main() {
    let out = env::args().nth(1).unwrap_or_else(|| "history.gb".to_string());

    let mut p = Plasmid::parse(&fs::read("samples/pBR322.gb").expect("fixture"), "pBR322").expect("parse");
    let mut h = History::new();
    h.record("kim", "2026-11-17T09:00:00Z", Verb::Added, &p);

    // An edit, made through the editor rather than by hand: deleting bases
    // moves the annotations with them. Truncating `seq` directly leaves
    // features pointing past the end of the molecule, which is not a state
    // the editor can produce and does not survive a save.
    let dropped = p.features.last().map(|f| f.label.clone());
    p.delete(100, 106).expect("delete");
    h.record("sam", "2026-11-17T10:30:00Z", Verb::Edited, &p);

    // And a removal, which is the revision somebody comes back for.
    h.record_removal("sam", "2026-11-17T11:00:00Z", &p);

    let text = h.to_genbank();
    fs::write(&out, &text).expect("write");
    println!("{out}: {} revisions, {} bytes", h.len(), text.len());
    for r in h.revisions() {
        println!("  {} {:<9} {:<6} {}", r.day(), r.verb.as_str(), r.who_or_unknown(), r.summary());
    }
    println!("last feature is {dropped:?}");

    // And it must come back the same.
    let back = History::from_file(text.as_bytes(), "history").expect("reread");
    println!("round trip: {}", if back == h { "identical" } else { "DIFFERENT" });
}
