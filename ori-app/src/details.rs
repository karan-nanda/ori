//! Details card for whatever is selected on the map or in a table.

use dioxus::prelude::*;
use ori_core::dna;
use ori_core::plasmid::{Feature, Strand};

use crate::{Sel, Tab, copy_to_clipboard, fmt_range, resolve, sel_key, strand_symbol, use_ori};

const MAX_SHOWN_BP: usize = 3000;

/// Lines of 60 bases split into blocks of 10, GenBank-style.
fn format_seq(seq: &[u8], first_pos: usize) -> Vec<(usize, String)> {
    seq.chunks(60)
        .enumerate()
        .map(|(i, line)| {
            let blocks: Vec<&str> = line.chunks(10).map(|b| std::str::from_utf8(b).unwrap_or("")).collect();
            (first_pos + i * 60, blocks.join(" "))
        })
        .collect()
}

#[component]
pub fn Details() -> Element {
    let mut ori = use_ori();
    let mut editing = use_signal(|| false);
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let Some(sel) = ori.selection.read().clone() else {
        return rsx! {
            div { class: "details empty",
                "Click a feature, cut site or ORF on the map, or drag along the DNA to select a region. Selections can be edited and annotated."
            }
        };
    };
    let Some(r) = resolve(&p, &sel) else { return rsx! {} };

    // Sequence as read on the feature's own strand.
    let top = p.subseq(r.start, r.end);
    let seq = if r.strand == Strand::Reverse { dna::revcomp(&top) } else { top };
    let len = seq.len();
    let gc = dna::gc_fraction(&seq) * 100.0;
    let protein = r.coding.then(|| dna::translate(&seq));
    let shown = format_seq(&seq[..len.min(MAX_SHOWN_BP)], 1);
    let truncated = len > MAX_SHOWN_BP;
    let seq_str = String::from_utf8_lossy(&seq).to_string();
    let range = fmt_range(r.start, r.end);
    let strand = match r.strand {
        Strand::Forward => "forward",
        Strand::Reverse => "reverse (shown 5'→3' on that strand)",
        Strand::None => "—",
    };
    let qualifiers = match sel {
        Sel::Feature(i) => p.features[i].qualifiers.clone(),
        _ => vec![],
    };
    let feature_index = match sel {
        Sel::Feature(i) => Some(i),
        _ => None,
    };
    let key = sel_key(&sel);
    let (rs, re) = (r.start, r.end);
    let (sym, label, kind) = (strand_symbol(r.strand), r.label.clone(), r.kind.clone());
    // Strand only means something for stranded items (features, ORFs).
    let summary = match r.strand {
        Strand::None => format!("{kind} · {range} · {len} bp · GC {gc:.1}%"),
        _ => format!("{kind} · {range} · {len} bp · {sym} {strand} · GC {gc:.1}%"),
    };

    rsx! {
        div { class: "details",
            div { class: "details-head",
                div {
                    h2 { "{label}" }
                    div { class: "muted", "{summary}" }
                }
                div { class: "details-actions",
                    button {
                        class: "ghost",
                        onclick: move |_| copy_to_clipboard(&seq_str),
                        "Copy DNA"
                    }
                    if let Some(prot) = protein.clone() {
                        button {
                            class: "ghost",
                            onclick: move |_| copy_to_clipboard(&prot),
                            "Copy protein"
                        }
                    }
                    button {
                        class: "ghost",
                        onclick: move |_| ori.tab.set(Tab::Primers),
                        "Design PCR primers →"
                    }
                    button {
                        class: if editing() { "ghost on" } else { "ghost" },
                        title: "Edit the sequence or annotations here",
                        onclick: move |_| editing.toggle(),
                        "✎ Edit"
                    }
                    button {
                        class: "ghost",
                        title: "Clear selection",
                        onclick: move |_| ori.selection.set(None),
                        "✕"
                    }
                }
            }
            if editing() {
                EditBox {
                    key: "{key}",
                    start: rs,
                    end: re,
                    len,
                    feature: feature_index,
                    label: label.clone(),
                }
            }
            if !qualifiers.is_empty() {
                dl { class: "qualifiers",
                    for (k , v) in qualifiers {
                        dt { "{k}" }
                        dd { "{v}" }
                    }
                }
            }
            if let Some(prot) = protein {
                h3 { "Translation ({prot.trim_end_matches('*').len()} aa)" }
                pre { class: "protein", "{prot}" }
            }
            h3 { "Sequence" }
            pre { class: "sequence",
                for (pos , line) in shown {
                    span { class: "pos", "{pos:>6} " }
                    "{line}\n"
                }
                if truncated {
                    span { class: "muted", "… {len - MAX_SHOWN_BP} more bp (use Copy DNA for the full sequence)" }
                }
            }
        }
    }
}

const KINDS: &[(&str, &str)] = &[
    ("misc_feature", "misc feature"),
    ("CDS", "CDS (coding)"),
    ("promoter", "promoter"),
    ("terminator", "terminator"),
    ("RBS", "RBS"),
    ("rep_origin", "origin"),
    ("primer_bind", "primer site"),
    ("protein_bind", "protein binding"),
    ("polyA_signal", "polyA signal"),
];

/// Sequence editing + annotation for the current selection.
#[component]
fn EditBox(start: usize, end: usize, len: usize, feature: Option<usize>, label: String) -> Element {
    let ori = use_ori();
    let mut bases = use_signal(String::new);
    let mut name = use_signal(|| if feature.is_some() { label.clone() } else { String::new() });
    let mut kind = use_signal(|| "misc_feature".to_string());
    let mut reverse = use_signal(|| false);

    let typed = dna::clean(bases.read().as_bytes());
    let n = typed.len();
    let bad: Vec<char> = typed.iter().filter(|b| !b"ACGTURYSWKMBDHVN".contains(b)).map(|&b| b as char).collect();
    let can_insert = n > 0 && bad.is_empty();
    let range = fmt_range(start, end);
    let edit = move |what: String, op: Op| {
        let b = dna::clean(bases.peek().as_bytes());
        ori.edit(&what, move |p| match op {
            Op::Before => p.insert(start, &b),
            Op::After => p.insert(if end == 0 { p.len() } else { end }, &b),
            Op::Replace => p.replace(start, end, &b),
            Op::Delete => p.delete(start, end),
            Op::Flip => {
                let rc = dna::revcomp(&p.subseq(start, end));
                p.replace(start, end, &rc)
            }
        });
    };

    rsx! {
        div { class: "editbox",
            div { class: "edit-row",
                textarea {
                    class: "bases",
                    rows: "2",
                    placeholder: "Bases to insert or replace with (top strand, 5'→3')",
                    spellcheck: "false",
                    value: "{bases}",
                    oninput: move |e| bases.set(e.value()),
                }
                div { class: "muted small-text",
                    if !bad.is_empty() {
                        span { class: "warn", "Not DNA: {bad.iter().collect::<String>()}" }
                    } else if n > 0 {
                        "{n} bp"
                    } else {
                        "Selection {range} · {len} bp"
                    }
                }
            }
            div { class: "edit-buttons",
                button {
                    disabled: !can_insert,
                    onclick: move |_| edit(format!("Inserted {n} bp before {}", start + 1), Op::Before),
                    "Insert before"
                }
                button {
                    disabled: !can_insert,
                    onclick: move |_| edit(format!("Inserted {n} bp after {}", if end == 0 { 0 } else { end }), Op::After),
                    "Insert after"
                }
                button {
                    disabled: !can_insert,
                    onclick: move |_| edit(format!("Replaced {} ({len} bp) with {n} bp", fmt_range(start, end)), Op::Replace),
                    "Replace selection"
                }
                button {
                    title: "Reverse-complement the selected bases in place",
                    onclick: move |_| edit(format!("Reverse-complemented {}", fmt_range(start, end)), Op::Flip),
                    "Flip ⇄"
                }
                button {
                    class: "danger",
                    onclick: move |_| edit(format!("Deleted {} ({len} bp)", fmt_range(start, end)), Op::Delete),
                    "Delete {len} bp"
                }
            }
            div { class: "edit-row annotate",
                input {
                    r#type: "text",
                    placeholder: "Feature name",
                    value: "{name}",
                    oninput: move |e| name.set(e.value()),
                }
                if let Some(i) = feature {
                    button {
                        disabled: name.read().trim().is_empty(),
                        onclick: move |_| {
                            let new = name.peek().trim().to_string();
                            ori.annotate(&format!("Renamed to {new}"), move |p| {
                                let f = &mut p.features[i];
                                f.label = new.clone();
                                match f.qualifiers.iter_mut().find(|(k, _)| k == "label") {
                                    Some(q) => q.1 = new,
                                    None => f.qualifiers.insert(0, ("label".into(), new)),
                                }
                                Some(Sel::Feature(i))
                            });
                        },
                        "Rename"
                    }
                    button {
                        class: "danger",
                        title: "Remove the annotation; the DNA stays",
                        onclick: move |_| {
                            ori.annotate("Removed annotation (sequence unchanged)", move |p| {
                                let f = p.features.remove(i);
                                Some(Sel::Region { start: f.start, end: f.end, label: f.label })
                            });
                        },
                        "Remove annotation"
                    }
                } else {
                    select {
                        value: "{kind}",
                        onchange: move |e| kind.set(e.value()),
                        for (k , text) in KINDS {
                            option { value: "{k}", "{text}" }
                        }
                    }
                    select {
                        value: if reverse() { "rev" } else { "fwd" },
                        onchange: move |e| reverse.set(e.value() == "rev"),
                        option { value: "fwd", "→ forward" }
                        option { value: "rev", "← reverse" }
                    }
                    button {
                        class: "primary",
                        disabled: name.read().trim().is_empty(),
                        onclick: move |_| {
                            let label = name.peek().trim().to_string();
                            let kind = kind.peek().clone();
                            let strand = if *reverse.peek() { Strand::Reverse } else { Strand::Forward };
                            ori.annotate(&format!("Added {kind} {label}"), move |p| {
                                let i = p.add_feature(Feature {
                                    kind,
                                    label: label.clone(),
                                    start,
                                    end,
                                    strand,
                                    qualifiers: vec![("label".into(), label)],
                                });
                                Some(Sel::Feature(i))
                            });
                        },
                        "Add feature"
                    }
                }
            }
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Op {
    Before,
    After,
    Replace,
    Delete,
    Flip,
}
