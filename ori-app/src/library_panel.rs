//! The Library tab: the constructs this browser keeps, and the one file they
//! travel in.
//!
//! The library lives in `ori.library` rather than in a signal here, so it
//! survives switching tabs and opening files — see the panel-state gotcha in
//! NOTES.md. What *is* local is the search box, which is about looking rather
//! than about the library.
//!
//! Sharing is deliberately a file and not an account: "Export" writes the
//! whole library as one multi-record GenBank file for the team's own drive,
//! and "Add a file" reads one back. That keeps the sequences on the machine
//! they started on, which is the thing Ori can offer that a hosted editor
//! cannot.

use dioxus::prelude::*;
use ori_core::library::STRICT_LOCUS_NAME;

use crate::use_ori;

#[component]
pub fn LibraryPanel() -> Element {
    // Every hook first: this panel renders with no plasmid open, so an early
    // return above a hook would change the hook order (see NOTES.md).
    let ori = use_ori();
    let mut query = use_signal(String::new);

    let lib = ori.library.read();
    let q = query.read().clone();
    let shown: Vec<_> = lib.search(&q).into_iter().cloned().collect();
    let (total, bases) = (lib.len(), lib.bases());
    let long: Vec<String> = lib.over_long_names().into_iter().map(str::to_string).collect();
    drop(lib);

    let open_name = ori.plasmid.read().as_ref().map(|p| p.name.clone());
    let here = open_name.clone();

    rsx! {
        div { class: "library",
            if total == 0 {
                p { class: "lede",
                    "Nothing here yet. The library is this browser's own set of constructs — "
                    "add the one on screen, or read in a library file somebody else exported."
                }
            } else {
                div { class: "stats",
                    span { "{total} construct(s)" }
                    span { "{bases} bp in all" }
                }
            }

            div { class: "panel-controls",
                if here.is_some() {
                    button {
                        class: "primary",
                        onclick: move |_| ori.library_add(),
                        "Add the one on screen"
                    }
                }
                label { class: "button library-import",
                    "Add a file…"
                    input {
                        r#type: "file",
                        accept: ".dna,.gb,.gbk,.genbank,.gbff,.ape,.fa,.fasta,.fna,.fas,.txt,.seq",
                        multiple: true,
                        style: "display:none",
                        onchange: move |e| {
                            let files = e.files();
                            spawn(async move {
                                // Several at once: a library is often built
                                // out of a folder of single constructs, not
                                // only out of another library.
                                for f in files {
                                    match f.read_bytes().await {
                                        Ok(b) => ori.library_merge(&b, &f.name()),
                                        Err(err) => ori.error.clone().set(Some(format!("{err}"))),
                                    }
                                }
                            });
                        },
                    }
                }
                button {
                    class: "ghost",
                    disabled: total == 0,
                    title: "One GenBank file holding every construct — put it where the team keeps things",
                    onclick: move |_| ori.library_export(),
                    "Export library"
                }
                if total > 0 {
                    input {
                        class: "small library-search",
                        r#type: "search",
                        placeholder: "Search name or description",
                        value: "{q}",
                        oninput: move |e| query.set(e.value()),
                    }
                }
            }

            if !long.is_empty() {
                p { class: "warn small-text",
                    "Longer than {STRICT_LOCUS_NAME} characters, so some tools may read the rest of "
                    "that record's header wrongly (Ori won't): "
                    b { "{long.join(\", \")}" }
                }
            }

            if total > 0 && shown.is_empty() {
                p { class: "muted", "No construct matches “{q}”." }
            }

            if !shown.is_empty() {
                table { class: "list library-list",
                    thead {
                        tr {
                            th { "Construct" }
                            th { class: "num", "Length" }
                            th { "Shape" }
                            th { class: "num", "Features" }
                            th { class: "remove" }
                        }
                    }
                    tbody {
                        for p in shown {
                            {
                                let name = p.name.clone();
                                let (open_n, remove_n) = (name.clone(), name.clone());
                                let is_here = here.as_deref() == Some(name.as_str());
                                rsx! {
                                    // The row opens the construct, the way a row
                                    // acts in every other panel here. An "Open"
                                    // button as well pushed the table past the
                                    // 450px side pane, and that pane clips rather
                                    // than scrolls, so the leftmost column simply
                                    // vanished off the edge.
                                    tr {
                                        key: "{name}",
                                        class: if is_here { "active" } else { "" },
                                        title: if is_here { "This is the construct on screen" } else { "Open {name}" },
                                        onclick: move |_| ori.library_open(&open_n),
                                        td { class: "name", title: "{name}", "{name}" }
                                        td { class: "num", "{p.len()} bp" }
                                        td { class: "muted", {if p.circular { "circular" } else { "linear" }} }
                                        td { class: "num", "{p.features.len()}" }
                                        td { class: "remove",
                                            button {
                                                class: "ghost danger",
                                                title: "Take {name} out of the library (whatever is on screen is untouched)",
                                                onclick: move |e: Event<MouseData>| {
                                                    // Without this the row's own
                                                    // handler opens what was just
                                                    // removed.
                                                    e.stop_propagation();
                                                    ori.library_remove(&remove_n);
                                                },
                                                "✕"
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            p { class: "footnote",
                "The library is kept in this browser, on this machine — nothing is uploaded. "
                "Export it to share it, or to keep a copy somewhere that gets backed up."
            }
        }
    }
}
