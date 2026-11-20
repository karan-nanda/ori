//! "Is this the same construct?" — two sequences land on a desk, and Ori
//! answers.
//!
//! Beside Verify rather than anywhere else, because it is the same question
//! asked of a different kind of evidence: Verify reads traces and weighs
//! their quality, this reads a sequence somebody already has. What they have
//! in common is the answer's shape — a verdict first, then what it rests on.
//!
//! The verdict that makes this worth building is the one a diff cannot give:
//! **the same molecule, written from a different start point**, or read on
//! the other strand. A circular plasmid has no first base, so a vendor,
//! a collaborator and a tool will each pick a different one; a tool that
//! calls that three thousand differences has answered a question nobody
//! asked.

use dioxus::prelude::*;
use ori_core::compare::{self, Candidate, Change, Comparison, Difference, Relation, Sense};
use ori_core::plasmid::Plasmid;
use ori_core::verify::Effect;

use crate::use_ori;

/// The other sequence, and where it came from. The name matters as much as
/// the bases: a verdict reads as "pCMV-GFP-seq is the same molecule as
/// pCMV-GFP", and "the file you added" would make it worthless in a
/// screenshot.
#[derive(Clone, PartialEq, Default)]
struct Other {
    name: String,
    seq: Vec<u8>,
    refused: Option<String>,
}

#[component]
pub fn CompareView() -> Element {
    let ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let mut other = use_signal(Other::default);
    // A different molecule on screen is a different question.
    use_effect(move || {
        ori.doc.read();
        other.set(Other::default());
    });

    let held = other.read().clone();
    let comparison = (!held.seq.is_empty()).then(|| compare::compare(&p, &held.seq));
    let lib = ori.library.read();
    let others: Vec<String> = lib
        .entries()
        .iter()
        .filter(|e| e.name != p.name)
        .map(|e| e.name.clone())
        .collect();
    drop(lib);

    rsx! {
        h3 { "Is this the same construct?" }
        p { class: "muted small-text",
            "Compare the molecule on screen with another sequence — a file back from a vendor, or another construct in your library. Ori reads it whichever way round it was written."
        }

        label { class: "button primary",
            "Add a sequence…"
            input {
                r#type: "file",
                accept: ".gb,.gbk,.genbank,.dna,.fasta,.fa,.seq,.txt",
                style: "display:none",
                onchange: move |e| {
                    let files = e.files();
                    spawn(async move {
                        let Some(f) = files.into_iter().next() else { return };
                        let name = f.name();
                        match f.read_bytes().await {
                            Err(err) => other.set(Other { refused: Some(err.to_string()), ..Default::default() }),
                            Ok(bytes) => other.set(read_one(&bytes, &name)),
                        }
                    });
                },
            }
        }
        if !others.is_empty() {
            select {
                class: "compare-pick",
                title: "Compare with another construct in this library",
                onchange: move |e| {
                    let name = e.value();
                    if name.is_empty() {
                        return;
                    }
                    let found = ori.library.peek().get(&name).cloned();
                    if let Some(q) = found {
                        other.set(Other { name: q.name.clone(), seq: q.seq.clone(), refused: None });
                    }
                },
                option { value: "", "…or one from the library" }
                for name in others.iter() {
                    option { value: "{name}", "{name}" }
                }
            }
        }

        if let Some(why) = held.refused.as_ref() {
            p { class: "warn small-text", "{why}" }
        }

        if let Some(c) = comparison {
            Answer { c: c.clone(), mine: p.name.clone(), theirs: held.name.clone() }
            SaveComparison { c: c.clone(), theirs: held.name.clone(), seq: held.seq.clone() }
            if !c.relation.is_same_molecule() {
                WhatIsIt { seq: held.seq.clone(), theirs: held.name.clone(), mine: p.name.clone() }
            }
        }
    }
}

/// "Then what *is* it?"
///
/// The question behind the question, and the least useful place to stop is
/// "it differs from your design". The commonest reason a construct is not
/// what its label says is that it is something else on the same bench — a
/// tube picked up in the wrong order, a plate column read off by one, a
/// glycerol stock labelled by somebody who left. Ori already has the whole
/// library in a file on their own drive, so it can name which one, and
/// "this is pACYC184, not pBR322" ends an afternoon that otherwise ends in
/// a repeat prep.
///
/// Only offered when the molecules are not the same, because the search is
/// the answer to a question nobody has when they already match.
#[component]
fn WhatIsIt(seq: Vec<u8>, theirs: String, mine: String) -> Element {
    let ori = use_ori();
    let mut searched = use_signal(|| false);
    let empty = ori.library.read().is_empty();
    if empty {
        return rsx! {
            p { class: "muted small-text",
                "Add your constructs to the Library and Ori can also tell you which one this really is."
            }
        };
    }
    if !searched() {
        return rsx! {
            div { class: "record-save",
                button {
                    class: "ghost",
                    title: "Compare this sequence with every construct in the library",
                    onclick: move |_| searched.set(true),
                    "Then what is it? Search the library"
                }
            }
        };
    }
    let found: Vec<Candidate> = {
        let lib = ori.library.read();
        compare::identify(lib.entries(), &seq)
    };
    rsx! {
        h4 { "What it looks like in your library" }
        if found.is_empty() {
            p { class: "muted small-text",
                "Nothing in the library resembles {theirs}. Ori lists only constructs it would stand behind — "
                "a ranked list with a wrong answer at the top of it is worse than no list."
            }
        } else {
            table { class: "list",
                tbody {
                    for c in found.iter().take(5) {
                        tr {
                            td { class: "name", "{c.name}" }
                            td {
                                if c.comparison.relation.is_same_molecule() {
                                    span { class: "checkmark ok", "the same molecule" }
                                } else {
                                    "{c.comparison.differences.len()} difference(s) · {(c.score() * 100.0).round() as i64}% placed"
                                }
                            }
                        }
                    }
                }
            }
            if found[0].comparison.relation.is_same_molecule() && found[0].name != mine {
                p { class: "warn",
                    "{theirs} is {found[0].name}, not {mine}."
                }
            }
        }
    }
}

/// The comparison as a file to keep.
///
/// Beside the sequencing record and for the same reason: a verdict on a
/// screen settles an argument today, and a team that has to show somebody
/// needs it in something they can attach. This one has a trap of its own,
/// though. A comparison's verdict is usually the *good* news — "the same
/// molecule" — and good news is what gets filed, forwarded and relied on.
/// So the record fingerprints both sequences rather than trusting their
/// names, and says in as many words that two files agreeing is not a
/// statement about what is in the tube.
#[component]
fn SaveComparison(c: Comparison, theirs: String, seq: Vec<u8>) -> Element {
    let ori = use_ori();
    rsx! {
        div { class: "record-save",
            button {
                class: "ghost",
                title: "A plain-text record of this comparison: both sequences by fingerprint, how they were lined up, and what differs",
                onclick: move |_| {
                    let (c, theirs, seq) = (c.clone(), theirs.clone(), seq.clone());
                    spawn(async move {
                        let Some(p) = ori.plasmid.peek().clone() else { return };
                        let when = document::eval(
                                "return new Date().toISOString().replace('T', ' ').slice(0, 16)",
                            )
                            .join::<String>()
                            .await
                            .unwrap_or_default();
                        let who = ori.author.peek().clone();
                        let text = ori_core::record::comparison(&p, &theirs, &seq, &c, &when, &who);
                        let name = ori_core::record::comparison_file_name(&p, &theirs);
                        ori.offer(name, crate::save::Payload::Text(text), String::new(), |_| {});
                    });
                },
                "{crate::save::VERB} this comparison…"
            }
            span { class: "muted small-text",
                "Plain text: both sequences by fingerprint, how they were lined up, and what differs."
            }
        }
    }
}

/// One file to one sequence.
///
/// A real map is read as a map — a GenBank or `.dna` file has a topology, and
/// whether the other sequence is a circle decides nothing here but its name
/// is worth having. Anything else is read as bases, which is what a vendor's
/// `.seq` or a pasted FASTA record is.
fn read_one(bytes: &[u8], name: &str) -> Other {
    if let Ok(q) = Plasmid::parse(bytes, name)
        && !q.seq.is_empty()
    {
        return Other { name: q.name.clone(), seq: q.seq.clone(), refused: None };
    }
    let text = String::from_utf8_lossy(bytes);
    let label = text
        .lines()
        .find(|l| l.starts_with('>'))
        .map(|l| l.trim_start_matches('>').trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| name.to_string());
    let body: String = text.lines().filter(|l| !l.starts_with('>')).collect::<Vec<_>>().join("");
    let seq = ori_core::dna::clean(body.as_bytes());
    if seq.len() < 20 {
        return Other {
            refused: Some(format!("{name}: no sequence Ori can read in this file")),
            ..Default::default()
        };
    }
    Other { name: label, seq, refused: None }
}

/// The verdict, then what it rests on.
#[component]
fn Answer(c: Comparison, mine: String, theirs: String) -> Element {
    let mine = if mine.trim().is_empty() { "the one on screen".to_string() } else { mine };
    let theirs = if theirs.trim().is_empty() { "the sequence you added".to_string() } else { theirs };
    let class = match &c.relation {
        Relation::Identical | Relation::SameRotated { .. } | Relation::SameFlipped { .. } => "ok",
        Relation::Differs if c.breaking().is_empty() => "unsure",
        Relation::Differs => "bad",
        Relation::Related | Relation::Unrelated => "unsure",
    };
    let headline = match &c.relation {
        Relation::Identical => "The same molecule",
        Relation::SameRotated { .. } => "The same molecule, written differently",
        Relation::SameFlipped { .. } => "The same molecule, the other way round",
        Relation::Differs if c.breaking().is_empty() => "A version of it",
        Relation::Differs => "A version of it, with a protein changed",
        Relation::Related => "Related, but not a version of it",
        Relation::Unrelated => "Not comparable",
    };
    rsx! {
        div { class: "verdict {class}", "{headline}" }
        p { "{c.summary(&mine, &theirs)}" }
        p { class: "muted small-text",
            "{c.len} bases on screen · {c.other_len} in {theirs}"
            if c.sense == Sense::Flipped {
                " · read on the other strand"
            }
        }

        if c.relation == Relation::Related {
            p { class: "muted small-text",
                "Below {(compare::A_VERSION * 100.0) as i64}% of the shorter sequence placed, Ori will not call one a version "
                "of the other. pUC19 and pBR322 share a resistance gene and an origin, and "
                "\"a version of, with a protein changed\" is the sentence somebody is hoping to read."
            }
        }
        if c.relation == Relation::Unrelated {
            p { class: "muted small-text",
                "Below a quarter of the molecule placed, Ori will not guess. "
                "A list of differences here would read as though it had understood something."
            }
        }

        if !c.differences.is_empty() {
            h4 { "What differs" }
            table { class: "list",
                thead {
                    tr {
                        th { "At" }
                        th { "Change" }
                        th { "Effect" }
                    }
                }
                tbody {
                    for d in c.differences.iter() {
                        DiffRow { d: d.clone() }
                    }
                }
            }
            p { class: "muted small-text",
                "Positions are on the molecule on screen. A stretch longer than "
                "{compare::MAX_SPELL} bases is reported as one block: a kilobase swapped for a "
                "different kilobase is one event, and spelling it out would hide it."
            }
        }
    }
}

/// One difference. The position is clickable: a difference nobody can go and
/// look at is a number on a screen.
#[component]
fn DiffRow(d: Difference) -> Element {
    let ori = use_ori();
    let (at, len) = (d.at, spans(&d.change));
    let what = match &d.change {
        Change::Substitution { expected, found } => {
            format!("{} \u{2192} {}", *expected as char, *found as char)
        }
        Change::Missing { bases } => format!("{} missing", pretty(bases)),
        Change::Extra { bases } => format!("{} extra", pretty(bases)),
        Change::Replaced { lost, gained } => format!("{lost} bases \u{2192} {gained}"),
    };
    let breaks = d.effect.breaks_protein();
    rsx! {
        tr {
            td {
                button {
                    class: "linklike",
                    title: "Show this on the map",
                    onclick: move |_| {
                        let end = (at + len.max(1)).min(ori.plasmid.peek().as_ref().map_or(at + 1, |p| p.len()));
                        ori.selection.clone().set(Some(crate::Sel::Region { start: at, end, label: "difference".into() }));
                    },
                    "{at + 1}"
                }
            }
            td { "{what}" }
            td { class: if breaks { "warn" } else { "" }, "{effect_words(&d.effect)}" }
        }
    }
}

fn spans(c: &Change) -> usize {
    match c {
        Change::Substitution { .. } => 1,
        Change::Missing { bases } => bases.len(),
        Change::Extra { .. } => 1,
        Change::Replaced { lost, .. } => *lost,
    }
}

fn pretty(bases: &[u8]) -> String {
    let s = String::from_utf8_lossy(bases);
    if s.len() <= 10 { s.to_string() } else { format!("{} bases", s.len()) }
}

/// The same words the saved record uses, so a screenshot and a record of the
/// same comparison never read differently.
fn effect_words(e: &Effect) -> String {
    match e {
        Effect::Bare => "outside every feature".into(),
        Effect::InFeature { label, kind } => format!("in {label} ({kind})"),
        Effect::Silent { gene, residue } => format!("silent · {gene} codon {residue}"),
        Effect::Missense { gene, residue, from, to } => format!("{gene} {from}{residue}{to}"),
        Effect::Nonsense { gene, residue, from } => format!("{gene} {from}{residue}* · stops early"),
        Effect::Frameshift { gene, residue, shift } => {
            format!("frameshift · {gene} codon {residue} ({shift:+})")
        }
        Effect::InFrameIndel { gene, residue, codons } => format!(
            "{} codon(s) {} · {gene} at {residue}",
            codons.abs(),
            if *codons < 0 { "lost" } else { "gained" }
        ),
    }
}
