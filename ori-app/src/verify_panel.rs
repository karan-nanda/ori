//! "Is my construct right?" — the traces come back, and Ori answers.
//!
//! This sits inside the Primers tab rather than a tab of its own, which is
//! where it belongs anyway: plan the walk, send the plate, read the traces
//! back. (The tab bar also only just fits seven, which is why the Library
//! holds two views behind a switch rather than taking an eighth.)
//!
//! The shape of the screen follows the shape of the claim. The verdict is
//! one line, large, and never hedged. Under it is what the verdict rests on
//! — the reads, the coverage, the differences — because a verdict a reviewer
//! cannot check is an opinion.

use dioxus::prelude::*;
use ori_core::ab1;
use ori_core::plasmid::Strand;
use ori_core::record;
use ori_core::verify::{self, Difference, Effect, Outcome, Read, Verdict};

use crate::{Sel, use_ori};

/// Reads the user has handed over this session, with where each came from.
#[derive(Clone, PartialEq, Default)]
pub struct Reads {
    pub reads: Vec<Read>,
    /// Files that could not be read at all, and why.
    pub refused: Vec<(String, String)>,
}

#[component]
pub fn VerifyView() -> Element {
    let ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let mut reads = use_signal(Reads::default);
    // A different molecule is a different question, so the traces go with it
    // rather than being silently checked against the wrong construct.
    use_effect(move || {
        ori.doc.read();
        reads.set(Reads::default());
    });

    let held = reads.read().clone();
    let verdict = (!held.reads.is_empty()).then(|| verify::verify(&p, &held.reads));

    rsx! {
        h3 { "Check it against its sequencing" }
        p { class: "muted small-text",
            "Add the .ab1 traces from this construct. Ori places each read, trims it by its own quality scores, and says whether the molecule is the one on screen — and where it is not."
        }

        label { class: "button primary",
            "Add traces…"
            input {
                r#type: "file",
                accept: ".ab1,.abi,.fasta,.fa,.seq,.txt",
                multiple: true,
                style: "display:none",
                onchange: move |e| {
                    let files = e.files();
                    spawn(async move {
                        let mut got = reads.peek().clone();
                        for f in files.into_iter() {
                            let name = f.name();
                            match f.read_bytes().await {
                                Err(err) => got.refused.push((name, err.to_string())),
                                Ok(bytes) => match read_one(&bytes, &name) {
                                    Ok(r) => {
                                        got.reads.retain(|old| old.name != r.name);
                                        got.reads.push(r);
                                    }
                                    Err(why) => got.refused.push((name, why)),
                                },
                            }
                        }
                        reads.set(got);
                    });
                },
            }
        }
        if !held.reads.is_empty() {
            button {
                class: "ghost",
                onclick: move |_| reads.set(Reads::default()),
                "Clear"
            }
        }

        for (name , why) in held.refused.iter() {
            p { class: "warn small-text", "{name}: {why}" }
        }

        if let Some(v) = verdict {
            VerdictBlock { verdict: v.clone(), name: p.name.clone(), len: p.len() }
            SaveRecord { verdict: v, reads: held.reads.clone() }
        }
    }
}

/// One file to one read. A trace brings its quality scores; a FASTA or a
/// pasted read does not, and must not be treated as though it did.
fn read_one(bytes: &[u8], name: &str) -> Result<Read, String> {
    if bytes.starts_with(b"ABIF") || name.to_ascii_lowercase().ends_with(".ab1") {
        return ab1::parse(bytes, name).map(|t| Read::from_trace(&t)).map_err(|e| e.to_string());
    }
    // A FASTA record, or just bases.
    let text = String::from_utf8_lossy(bytes);
    let body: String = text.lines().filter(|l| !l.starts_with('>')).collect::<Vec<_>>().join("");
    let label = text
        .lines()
        .find(|l| l.starts_with('>'))
        .map(|l| l.trim_start_matches('>').trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| name.to_string());
    let read = Read::plain(&label, body.as_bytes());
    if read.bases.len() < 20 {
        return Err("no sequence in this file".into());
    }
    Ok(read)
}

/// The verdict as a file to keep.
///
/// A verdict on a screen settles an argument today; a team that has to show
/// an auditor needs it in something they can attach to a batch record. The
/// date is read from the browser's clock at the moment it is written rather
/// than when the traces were loaded, and the name is the one already used
/// for the version history: a record saying who checked it is worth having
/// even though — and the record says this itself — nobody verifies it.
#[component]
fn SaveRecord(verdict: Verdict, reads: Vec<Read>) -> Element {
    let ori = use_ori();
    rsx! {
        div { class: "record-save",
            button {
                class: "ghost",
                title: "A plain-text record of this check: what was read, what differed, and the standard it was judged by",
                onclick: move |_| {
                    let (verdict, reads) = (verdict.clone(), reads.clone());
                    spawn(async move {
                        let Some(p) = ori.plasmid.peek().clone() else { return };
                        let when = document::eval("return new Date().toISOString().replace('T', ' ').slice(0, 16)")
                            .join::<String>()
                            .await
                            .unwrap_or_default();
                        let who = ori.author.peek().clone();
                        let text = record::report(&p, &reads, &verdict, &when, &who);
                        let name = record::file_name(&p);
                        ori.offer(name, crate::save::Payload::Text(text), String::new(), |_| {});
                    });
                },
                "{crate::save::VERB} the record…"
            }
            span { class: "muted small-text",
                "Plain text: what was read, what differed, and the standard it was judged by."
            }
        }
    }
}

#[component]
fn VerdictBlock(verdict: Verdict, name: String, len: usize) -> Element {
    let ori = use_ori();
    let v = verdict;
    // The verdict's own word, which is the first thing anybody reads.
    let (word, class) = match v.outcome {
        Outcome::Confirmed => ("Confirmed", "verdict ok"),
        Outcome::Differs => ("Differs from its design", "verdict bad"),
        Outcome::Incomplete => ("Not fully read", "verdict unsure"),
        Outcome::NothingPlaced => ("No read matches", "verdict unsure"),
    };
    let covered = v.covered();
    let both = v.confirmed_both_ways();
    let pct = |x: usize| (x as f64 * 100.0 / len.max(1) as f64).round() as usize;
    let confident: Vec<&Difference> = v.confident().collect();
    let doubtful = v.differences.len() - confident.len();

    rsx! {
        div { class: "{class}",
            strong { "{word}" }
            div { class: "small-text", "{v.summary(&name, len)}" }
        }

        h3 { "Coverage" }
        table { class: "list",
            tbody {
                tr {
                    td { "Read at all" }
                    td { class: "num", "{covered} / {len} bp" }
                    td { class: if covered == len { "num unique" } else { "num warn" }, "{pct(covered)}%" }
                }
                tr {
                    td {
                        title: "Read in both directions, so two traces had to agree — the standard a reviewer asks for",
                        "Read both ways"
                    }
                    td { class: "num", "{both} / {len} bp" }
                    td { class: "num muted", "{pct(both)}%" }
                }
            }
        }
        if !v.unread.is_empty() {
            p { class: "muted small-text",
                "Nobody read {v.unread.len()} stretch(es). Nothing disagreeing there is not the same as agreement."
            }
            div { class: "chips",
                for (a , b) in v.unread.iter().take(12).cloned() {
                    button {
                        class: "chip",
                        title: "Select this unread stretch",
                        onclick: move |_| {
                            ori.select(Sel::Region { start: a, end: b, label: "Unread".into() });
                        },
                        "{a + 1}..{b} ({b - a} bp)"
                    }
                }
            }
        }

        h3 { "Reads" }
        table { class: "list",
            tbody {
                for r in v.reads.iter().cloned() {
                    {
                        let placed = r.placed.clone();
                        let (where_, ident) = match &placed {
                            Some(pl) => (
                                format!(
                                    "{}..{} {}",
                                    pl.start + 1,
                                    pl.end,
                                    if pl.strand == Strand::Reverse { "←" } else { "→" },
                                ),
                                format!("{:.1}%", pl.identity * 100.0),
                            ),
                            None => ("not on this molecule".to_string(), "—".to_string()),
                        };
                        let note = match (&placed, r.unscored) {
                            (Some(_), true) => "no quality scores in the file".to_string(),
                            (Some(pl), false) => format!(
                                "mean Q{:.0} · {} bp trimmed",
                                pl.mean_quality.unwrap_or(0.0),
                                r.trimmed.0 + r.trimmed.1
                            ),
                            (None, _) => "a trace from another tube reads like this".to_string(),
                        };
                        let jump = placed.as_ref().map(|pl| (pl.start, pl.end));
                        rsx! {
                            tr {
                                class: if placed.is_none() { "muted" } else { "" },
                                title: "{note}",
                                onclick: move |_| {
                                    if let Some((a, b)) = jump {
                                        ori.select(Sel::Region { start: a, end: b, label: "Read".into() });
                                    }
                                },
                                td { class: "name", "{r.name}" }
                                td { class: "num muted", "{where_}" }
                                td { class: "num", "{ident}" }
                            }
                        }
                    }
                }
            }
        }

        if !v.differences.is_empty() {
            h3 { "Differences" }
            p { class: "muted small-text",
                "Confirmed by two reads, or by one at Q{verify::CONFIDENT_Q} or better. "
                if doubtful > 0 {
                    "{doubtful} more are shown but not counted: a single poor base disagreeing is a miscall more often than a mutation."
                }
            }
            table { class: "list",
                tbody {
                    for d in v.differences.iter().cloned() {
                        {
                            let at = d.at;
                            let span = (at, (at + d.len().max(1)) % len.max(1));
                            let sure = d.confident();
                            let breaks = d.effect.breaks_protein();
                            let what = describe(&d);
                            let effect = effect_words(&d.effect);
                            let seen = format!(
                                "{} read(s){}{}",
                                d.reads.len(),
                                d.best_quality.map(|q| format!(" · Q{q}")).unwrap_or_default(),
                                if d.both_strands { " · both strands" } else { "" },
                            );
                            rsx! {
                                tr {
                                    class: if !sure { "muted" } else { "" },
                                    title: "{d.reads.join(\", \")}",
                                    onclick: move |_| {
                                        ori.select(Sel::Region {
                                            start: span.0,
                                            end: span.1,
                                            label: "Difference".into(),
                                        });
                                    },
                                    td { class: "num", "{at + 1}" }
                                    td { class: "mono small-text", "{what}" }
                                    td {
                                        class: if breaks && sure { "warn" } else { "muted" },
                                        "{effect}"
                                    }
                                    td { class: "num muted small-text", "{seen}" }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// The change itself, in the shortest honest form.
fn describe(d: &Difference) -> String {
    use ori_core::verify::Change;
    match &d.change {
        Change::Substitution { expected, found } => {
            format!("{}→{}", *expected as char, *found as char)
        }
        Change::Missing { bases } => format!("−{}", String::from_utf8_lossy(bases)),
        Change::Extra { bases } => format!("+{}", String::from_utf8_lossy(bases)),
    }
}

/// What it does, said the way somebody would say it.
fn effect_words(e: &Effect) -> String {
    match e {
        Effect::Bare => "outside every feature".into(),
        Effect::InFeature { label, kind } => format!("in {label} ({kind})"),
        Effect::Silent { gene, residue } => format!("silent in {gene} (codon {residue})"),
        Effect::Missense { gene, residue, from, to } => format!("{gene} {from}{residue}{to}"),
        Effect::Nonsense { gene, residue, from } => format!("{gene} {from}{residue}* — stops early"),
        Effect::Frameshift { gene, residue, shift } => {
            format!("frameshift in {gene} at codon {residue} ({shift:+})")
        }
        Effect::InFrameIndel { gene, residue, codons } => {
            format!("{} codon(s) {} in {gene} at {residue}", codons.abs(), if *codons < 0 { "lost" } else { "gained" })
        }
    }
}
